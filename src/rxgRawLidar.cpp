#include "rxgRawLidar.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <unordered_set>

#include <gdal_alg.h>
#include <gdalwarper.h>

namespace rxgaming {
    namespace {
        namespace fs = std::filesystem;
        using lapis::Alignment;
        using lapis::cell_t;
        using lapis::CoordRef;
        using lapis::Extent;
        using lapis::LinearUnit;
        using lapis::Raster;
        using namespace lapis::linearUnitPresets;

        constexpr double terrainRadius = 5;
        constexpr double minimumCanopyHeight = 2;
        constexpr double maxGridCells = 10'000'000;
        constexpr size_t batchSize = 65'536;
        constexpr int backgroundBasin = 1;

        std::string lowercase(std::string value) {
            std::transform(value.begin(), value.end(), value.begin(), [](unsigned char character) {
                return static_cast<char>(std::tolower(character));
            });
            return value;
        }

        bool is_las_file(const fs::path& path) {
            const auto extension = lowercase(path.extension().string());
            return extension == ".las" || extension == ".laz";
        }

        void report(const ProgressCallback& progress, const std::string& stage, const std::string& message,
            int unitIndex = -1, const std::string& unitName = "", int completed = -1, int total = -1) {
            if (progress) {
                progress(ProgressEvent{stage, message, unitIndex, unitName, completed, total});
            }
        }

        std::optional<LinearUnit> named_unit(const std::string& name) {
            const auto unit = lowercase(name);
            if (unit == "m" || unit == "meter" || unit == "meters" || unit == "metre" || unit == "metres") {
                return meter;
            }
            if (unit == "ft" || unit == "foot" || unit == "feet" || unit == "international foot" || unit == "international feet") {
                return internationalFoot;
            }
            if (unit == "us-ft" || unit == "ftus" || unit == "us survey foot" || unit == "us survey feet") {
                return usSurveyFoot;
            }
            return std::nullopt;
        }

        struct VerticalMetadata {
            std::optional<LinearUnit> unit;
            lapis::SharedPJ datum;
        };

        VerticalMetadata vertical_metadata(const CoordRef& crs) {
            if (crs.isEmpty()) {
                return {};
            }
            const bool compound = crs.hasVertDatum();
            auto vertical = compound ? lapis::getSubCrs(crs.getSharedPtr(), 1) : crs.getSharedPtr();
            if (!vertical) {
                return {};
            }
            auto* context = lapis::ProjContextByThread::get();
            auto coordinateSystem = lapis::makeSharedPJ(proj_crs_get_coordinate_system(context, vertical.get()));
            const int axis = compound ? 0 : 2;
            if (!coordinateSystem || proj_cs_get_axis_count(context, coordinateSystem.get()) <= axis) {
                return {};
            }
            const char* unit = nullptr;
            double toMetres = 0;
            if (!proj_cs_get_axis_info(context, coordinateSystem.get(), axis, nullptr, nullptr, nullptr,
                &toMetres, &unit, nullptr, nullptr) || !unit || !std::isfinite(toMetres) || toMetres <= 0) {
                return {};
            }
            return {LinearUnit(unit, toMetres), lapis::makeSharedPJ(proj_crs_get_datum_forced(context, vertical.get()))};
        }

        VerticalMetadata las_vertical_metadata(const lapis::LasIO& las, const CoordRef& crs) {
            auto metadata = vertical_metadata(crs);
            if (metadata.unit || !las.vlrs.wkt.empty()) {
                return metadata;
            }
            // Legacy LAS may specify an EPSG vertical unit without defining a vertical CRS.
            const auto& keys = las.vlrs.gtifKeys;
            for (size_t i = 1; i < keys.size(); ++i) {
                const auto& entry = keys[i].entry;
                if (entry.keyID == 4099 && entry.tiffTagLocation == 0 && entry.count == 1) {
                    const auto code = std::to_string(entry.value_offset);
                    const char* unit = nullptr;
                    const char* category = nullptr;
                    double toMetres = 0;
                    if (proj_uom_get_info_from_database(lapis::ProjContextByThread::get(), "EPSG", code.c_str(),
                        &unit, &toMetres, &category) && unit && category && std::string_view(category) == "linear"
                        && std::isfinite(toMetres) && toMetres > 0) {
                        metadata.unit = LinearUnit(unit, toMetres);
                    }
                    break;
                }
            }
            return metadata;
        }

        void require_matching_datums(const lapis::SharedPJ& first, const lapis::SharedPJ& second) {
            if (first && second && !proj_is_equivalent_to(first.get(), second.get(), PJ_COMP_EQUIVALENT)) {
                throw std::runtime_error("The elevation data uses conflicting vertical datums.");
            }
        }

        void require_projected_lidar_crs(const CoordRef& crs) {
            const auto xyUnits = crs.getXYLinearUnits();
            if (crs.isEmpty() || !crs.isProjected() || !xyUnits || xyUnits->isUnknown()) {
                throw std::runtime_error("LAS/LAZ data must have a defined projected horizontal CRS.");
            }
        }

        template<typename Read>
        auto with_input_context(const std::string& path, Read read) {
            try {
                return read();
            }
            catch (const std::exception& error) {
                throw std::runtime_error(path + ": " + error.what());
            }
        }

        Alignment import_alignment(const std::vector<RawLidarTile>& tiles, const Extent& units, double cellSize) {
            double xmin = tiles.front().extent.xmin();
            double xmax = tiles.front().extent.xmax();
            double ymin = tiles.front().extent.ymin();
            double ymax = tiles.front().extent.ymax();
            for (const auto& tile : tiles) {
                xmin = std::min(xmin, tile.extent.xmin());
                xmax = std::max(xmax, tile.extent.xmax());
                ymin = std::min(ymin, tile.extent.ymin());
                ymax = std::max(ymax, tile.extent.ymax());
            }
            const double buffer = terrainRadius * cellSize;
            xmin = std::max(xmin, units.xmin() - buffer);
            xmax = std::min(xmax, units.xmax() + buffer);
            ymin = std::max(ymin, units.ymin() - buffer);
            ymax = std::min(ymax, units.ymax() + buffer);
            if (!(xmin <= xmax && ymin <= ymax)) {
                throw std::runtime_error("The point clouds and treatment units do not overlap.");
            }
            const double west = std::floor(xmin / cellSize);
            const double south = std::floor(ymin / cellSize);
            const double columns = std::max(1.0, std::ceil(xmax / cellSize) - west);
            const double rows = std::max(1.0, std::ceil(ymax / cellSize) - south);
            if (!std::isfinite(rows * columns) || rows * columns > maxGridCells) {
                throw std::runtime_error("The 1 m lidar grid exceeds 10 million cells. Split the project into smaller areas.");
            }
            return Alignment(west * cellSize, south * cellSize, static_cast<lapis::rowcol_t>(rows),
                static_cast<lapis::rowcol_t>(columns), cellSize, cellSize, units.crs());
        }

        class CanopyReturns : public lapis::LasFilter {
        public:
            bool isFiltered(const lapis::CurrentLasPoint& point) override {
                const auto classification = point.classification();
                return classification != lapis::classification::ground
                    && (point.returnNumber() != 1 || classification > lapis::classification::highVegetation);
            }
        };

        template<typename Accept>
        void stream_points(const std::vector<RawLidarTile>& tiles, const Alignment& grid,
            const std::shared_ptr<lapis::LasFilter>& filter, Accept accept) {
            for (const auto& tile : tiles) {
                if (!tile.extent.touches(grid)) {
                    continue;
                }
                with_input_context(tile.path, [&] {
                    lapis::LasReader reader(tile.path);
                    reader.addFilter(std::make_shared<lapis::LasFilterWithheld>());
                    reader.addFilter(std::make_shared<lapis::LasFilterExtent>(grid));
                    reader.addFilter(filter);
                    while (reader.hasMorePoints()) {
                        for (const auto& point : reader.getPoints(batchSize)) {
                            const auto elevation = tile.elevationUnit.convertOneToSI(point.z);
                            if (std::isfinite(elevation) && grid.contains(point.x, point.y)) {
                                accept(grid.cellFromXY(point.x, point.y), elevation);
                            }
                        }
                    }
                });
            }
        }

        Raster<double> derive_dem(const std::vector<RawLidarTile>& tiles, const Alignment& grid) {
            Raster<double> dem(grid);
            std::vector<std::uint64_t> groundCounts(static_cast<size_t>(grid.ncell()), 0);
            const auto groundFilter = std::make_shared<lapis::LasFilterClassWhitelist>(
                std::unordered_set<std::uint8_t>{lapis::classification::ground});
            bool foundGround = false;
            stream_points(tiles, grid, groundFilter, [&](cell_t cell, double elevation) {
                auto count = ++groundCounts[cell];
                auto mean = dem[cell];
                if (count == 1) {
                    mean = elevation;
                }
                else {
                    mean.value() += (elevation - mean.value()) / static_cast<double>(count);
                }
                foundGround = true;
            });
            if (!foundGround) {
                throw std::runtime_error("No usable class-2 ground returns overlap the treatment area. Provide a ground DEM or ground-classified lidar.");
            }

            struct Neighbor { int dy; int dx; double weight; };
            std::vector<Neighbor> neighbors;
            const int radius = static_cast<int>(terrainRadius);
            for (int dy = -radius; dy <= radius; ++dy) {
                for (int dx = -radius; dx <= radius; ++dx) {
                    const int distanceSquared = dy * dy + dx * dx;
                    if (distanceSquared > 0 && distanceSquared <= radius * radius) {
                        neighbors.push_back({dy, dx, 1.0 / distanceSquared});
                    }
                }
            }
            for (cell_t cell = 0; cell < grid.ncell(); ++cell) {
                if (groundCounts[cell]) {
                    continue;
                }
                const auto row = grid.rowFromCellUnsafe(cell);
                const auto col = grid.colFromCellUnsafe(cell);
                double elevationSum = 0;
                double weights = 0;
                int count = 0;
                for (const auto& neighbor : neighbors) {
                    const auto y = row + neighbor.dy;
                    const auto x = col + neighbor.dx;
                    if (y < 0 || y >= grid.nrow() || x < 0 || x >= grid.ncol()) {
                        continue;
                    }
                    const auto nearby = grid.cellFromRowColUnsafe(y, x);
                    if (groundCounts[nearby]) {
                        elevationSum += dem[nearby].value() * neighbor.weight;
                        weights += neighbor.weight;
                        ++count;
                    }
                }
                if (count >= 3) {
                    dem[cell] = elevationSum / weights;
                }
            }
            return dem;
        }

        Raster<double> load_dem(const std::string& path, const std::vector<RawLidarTile>& tiles,
            const Alignment& grid, const ProgressCallback& progress) {
            return with_input_context(path, [&] {
                const auto source = lapis::rasterGDALWrapper(path);
                auto* band = source ? source->GetRasterBand(1) : nullptr;
                if (!band || !source->GetSpatialRef()) {
                    throw std::runtime_error("The ground DEM must be a readable georeferenced raster.");
                }
                const CoordRef sourceCrs(source->GetSpatialRef());
                if (sourceCrs.isEmpty()) {
                    throw std::runtime_error("The ground DEM has no usable coordinate reference system.");
                }
                auto metadata = vertical_metadata(sourceCrs);
                for (const auto& tile : tiles) {
                    require_matching_datums(metadata.datum, vertical_metadata(tile.extent.crs()).datum);
                }
                const char* bandUnits = band->GetUnitType();
                if (bandUnits && *bandUnits) {
                    const auto unit = named_unit(bandUnits);
                    if (unit) {
                        metadata.unit = unit;
                    }
                    else if (!metadata.unit || lowercase(metadata.unit->name()) != lowercase(bandUnits)) {
                        throw std::runtime_error("Unsupported ground DEM elevation unit: " + std::string(bandUnits));
                    }
                }
                if (!metadata.unit) {
                    const auto& common = tiles.front().elevationUnit;
                    for (const auto& tile : tiles) {
                        if (!common.isConsistent(tile.elevationUnit)) {
                            throw std::runtime_error("The ground DEM must declare its elevation units when LAS/LAZ tiles use different units.");
                        }
                    }
                    metadata.unit = common;
                    report(progress, "ground_dem_units", "The ground DEM has no elevation units. Using " + common.name() + ".");
                }

                const auto destination = lapis::gdalCreateWrapperRaster("MEM", "", grid.ncol(), grid.nrow(), GDT_Float64);
                std::array<double, 6> transform{grid.xmin(), grid.xres(), 0, grid.ymax(), 0, -grid.yres()};
                const CoordRef horizontalSource(lapis::getHorizontalCrs(sourceCrs.getSharedPtr()));
                const CoordRef horizontalGrid(lapis::getHorizontalCrs(grid.crs().getSharedPtr()));
                const auto sourceWkt = horizontalSource.getCompleteWKT();
                const auto targetWkt = horizontalGrid.getCompleteWKT();
                const double noData = std::numeric_limits<double>::quiet_NaN();
                if (!destination || destination->SetGeoTransform(transform.data()) != CE_None
                    || destination->SetProjection(targetWkt.c_str()) != CE_None
                    || destination->GetRasterBand(1)->SetNoDataValue(noData) != CE_None) {
                    throw std::runtime_error("Unable to create the resampled ground DEM grid.");
                }

                lapis::UniqueCslString transformerOptions(nullptr, CSLDestroy);
                char** gdalOptions = CSLSetNameValue(nullptr, "SRC_SRS", sourceWkt.c_str());
                gdalOptions = CSLSetNameValue(gdalOptions, "DST_SRS", targetWkt.c_str());
                transformerOptions.reset(gdalOptions);
                std::unique_ptr<void, decltype(&GDALDestroyGenImgProjTransformer)> transformer(
                    GDALCreateGenImgProjTransformer2(source.get(), destination.get(), transformerOptions.get()),
                    GDALDestroyGenImgProjTransformer);
                if (!transformer) {
                    throw std::runtime_error("Unable to project the ground DEM onto the lidar grid.");
                }

                std::unique_ptr<GDALWarpOptions, decltype(&GDALDestroyWarpOptions)> warpOptions(
                    GDALCreateWarpOptions(), GDALDestroyWarpOptions);
                warpOptions->hSrcDS = source.get();
                warpOptions->hDstDS = destination.get();
                // Nearest neighbor preserves source NoData boundaries and prevents filling terrain gaps.
                warpOptions->eResampleAlg = GRA_NearestNeighbour;
                warpOptions->pfnTransformer = GDALGenImgProjTransform;
                warpOptions->pTransformerArg = transformer.get();
                warpOptions->papszWarpOptions = CSLSetNameValue(warpOptions->papszWarpOptions, "INIT_DEST", "NO_DATA");
                GDALWarpInitDefaultBandMapping(warpOptions.get(), 1);
                GDALWarpInitDstNoDataReal(warpOptions.get(), noData);
                int hasNoData = 0;
                const auto sourceNoData = band->GetNoDataValue(&hasNoData);
                if (hasNoData) {
                    GDALWarpInitSrcNoDataReal(warpOptions.get(), sourceNoData);
                }
                GDALWarpOperation warp;
                if (warp.Initialize(warpOptions.get()) != CE_None
                    || warp.ChunkAndWarpImage(0, 0, grid.ncol(), grid.nrow()) != CE_None) {
                    throw std::runtime_error("Unable to resample the ground DEM onto the lidar grid.");
                }

                Raster<double> dem(grid);
                std::vector<double> values(static_cast<size_t>(grid.ncol()));
                const double scale = band->GetScale();
                const double offset = band->GetOffset();
                auto* destinationBand = destination->GetRasterBand(1);
                for (lapis::rowcol_t row = 0; row < grid.nrow(); ++row) {
                    if (destinationBand->RasterIO(GF_Read, 0, row, grid.ncol(), 1,
                        values.data(), grid.ncol(), 1, GDT_Float64, 0, 0) != CE_None) {
                        throw std::runtime_error("Unable to read the resampled ground DEM.");
                    }
                    for (lapis::rowcol_t col = 0; col < grid.ncol(); ++col) {
                        const auto elevation = metadata.unit->convertOneToSI(values[col] * scale + offset);
                        if (std::isfinite(elevation)) {
                            dem.atRCUnsafe(row, col) = elevation;
                        }
                    }
                }
                return dem;
            });
        }

        template<typename Visit>
        void visit_neighbors(const Alignment& grid, cell_t cell, Visit visit) {
            const auto row = grid.rowFromCellUnsafe(cell);
            const auto col = grid.colFromCellUnsafe(cell);
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dx = -1; dx <= 1; ++dx) {
                    const auto y = row + dy;
                    const auto x = col + dx;
                    if ((dy || dx) && y >= 0 && y < grid.nrow() && x >= 0 && x < grid.ncol()) {
                        visit(grid.cellFromRowColUnsafe(y, x));
                    }
                }
            }
        }

        std::vector<cell_t> find_treetops(const Raster<double>& canopy) {
            std::vector<std::uint8_t> visited(static_cast<size_t>(canopy.ncell()), 0);
            std::vector<cell_t> plateau;
            std::vector<cell_t> treetops;
            for (cell_t cell = 0; cell < canopy.ncell(); ++cell) {
                const auto height = canopy[cell];
                if (visited[cell] || !height.has_value() || height.value() < minimumCanopyHeight) {
                    continue;
                }
                bool isMaximum = true;
                plateau.clear();
                plateau.push_back(cell);
                visited[cell] = 1;
                for (size_t i = 0; i < plateau.size(); ++i) {
                    visit_neighbors(canopy, plateau[i], [&](cell_t neighbor) {
                        const auto nearby = canopy[neighbor];
                        if (!nearby.has_value()) {
                            return;
                        }
                        if (nearby.value() > height.value()) {
                            isMaximum = false;
                        }
                        if (nearby.value() == height.value() && !visited[neighbor]) {
                            visited[neighbor] = 1;
                            plateau.push_back(neighbor);
                        }
                    });
                }
                if (isMaximum) {
                    treetops.push_back(cell);
                }
            }
            return treetops;
        }

        struct WatershedCell {
            double level;
            int distance;
            int basin;
            cell_t cell;
        };

        struct WatershedOrder {
            bool operator()(const WatershedCell& first, const WatershedCell& second) const {
                if (first.level != second.level) {
                    return first.level < second.level;
                }
                return std::tie(first.distance, first.basin, first.cell) > std::tie(second.distance, second.basin, second.cell);
            }
        };

        std::optional<RxGamingRxUnit> make_raw_unit(const std::string& name, const lapis::MultiPolygon& geometry,
            Raster<double> canopy, const rxtools::allometry::DbhModel& dbhModel) {
            canopy.maskByMultiPolygon(geometry);
            const auto treetops = find_treetops(canopy);
            if (treetops.empty()) {
                return std::nullopt;
            }

            const auto& alignment = static_cast<const Alignment&>(canopy);
            Raster<cell_t> mask(alignment);
            Raster<int> basins(alignment);
            for (cell_t cell = 0; cell < canopy.ncell(); ++cell) {
                if (canopy[cell].has_value()) {
                    mask[cell] = 1;
                    basins[cell] = backgroundBasin;
                }
            }
            std::priority_queue<WatershedCell, std::vector<WatershedCell>, WatershedOrder> queue;
            std::vector<cell_t> crownSizes(treetops.size(), 1);
            for (size_t i = 0; i < treetops.size(); ++i) {
                const int basin = static_cast<int>(i) + backgroundBasin + 1;
                const auto seed = treetops[i];
                basins[seed] = basin;
                queue.push({canopy[seed].value(), 0, basin, seed});
            }
            while (!queue.empty()) {
                const auto current = queue.top();
                queue.pop();
                visit_neighbors(canopy, current.cell, [&](cell_t neighbor) {
                    const auto height = canopy[neighbor];
                    if (!height.has_value() || height.value() < minimumCanopyHeight || basins[neighbor].value() != backgroundBasin) {
                        return;
                    }
                    basins[neighbor] = current.basin;
                    ++crownSizes[current.basin - backgroundBasin - 1];
                    queue.push({std::min(current.level, height.value()), current.distance + 1, current.basin, neighbor});
                });
            }

            rxtools::TaoList trees(canopy.crs());
            const auto xyUnits = *canopy.crs().getXYLinearUnits();
            const double cellArea = xyUnits.convertOneToSI(canopy.xres()) * xyUnits.convertOneToSI(canopy.yres());
            double clumpBinSize = canopy.xres();
            for (size_t i = 0; i < treetops.size(); ++i) {
                const auto seed = treetops[i];
                const auto height = canopy[seed].value();
                const auto area = cellArea * static_cast<double>(crownSizes[i]);
                const auto radius = xyUnits.convertOneFromSI(std::sqrt(area / std::numbers::pi));
                clumpBinSize = std::max(clumpBinSize, 2 * radius);
                trees.addTao({canopy.xFromCellUnsafe(seed), canopy.yFromCellUnsafe(seed)}, height, radius, area,
                    dbhModel.predict(height, meter, centimeter));
            }
            RxGamingRxUnit unit(name, std::move(mask), std::move(canopy), std::move(basins), std::move(trees));
            // LICO compares adjacent bins. Use bins at least as wide as the largest crown diameter.
            const Alignment clumpAlignment(unit.unitMask, unit.unitMask.xmin(), unit.unitMask.ymin(), clumpBinSize, clumpBinSize);
            unit.currentStructure = rxtools::StructureSummary(unit.taos, clumpAlignment, unit.areaHa);
            unit.targetStructure = unit.currentStructure;
            unit.treatedStructure = unit.currentStructure;
            return unit;
        }
    }

    LidarSource resolve_lidar_source(const std::string& path) {
        std::error_code error;
        const auto status = fs::status(path, error);
        if (error && error != std::errc::no_such_file_or_directory && error != std::errc::not_a_directory) {
            throw fs::filesystem_error("Unable to inspect lidar source", path, error);
        }
        if (fs::is_regular_file(status) && is_las_file(path)) {
            return {nullptr, {path}};
        }
        if (!fs::is_directory(status)) {
            return {};
        }
        auto processed = processedfolder::readProcessedFolder(path);
        if (processed) {
            return {std::move(processed), {}};
        }
        LidarSource source;
        for (const auto& entry : fs::directory_iterator(path)) {
            if (is_las_file(entry.path()) && entry.is_regular_file()) {
                source.pointFiles.push_back(entry.path().string());
            }
        }
        std::sort(source.pointFiles.begin(), source.pointFiles.end());
        return source;
    }

    std::pair<std::string, std::string> inspect_lidar_source(const std::string& path, bool checkVerticalUnits) {
        const auto source = resolve_lidar_source(path);
        if (source.processed) {
            return {"processed", ""};
        }
        if (source.pointFiles.empty()) {
            return {};
        }
        if (checkVerticalUnits) {
            for (const auto& file : source.pointFiles) {
                const auto unit = with_input_context(file, [&] {
                    const lapis::LasIO las(file);
                    const CoordRef crs(las);
                    require_projected_lidar_crs(crs);
                    return las_vertical_metadata(las, crs).unit;
                });
                if (!unit) {
                    return {"raw", file};
                }
            }
        }
        return {"raw", ""};
    }

    std::vector<RawLidarTile> read_lidar_tiles(const std::vector<std::string>& paths, const std::string& fallbackUnit) {
        const auto units = named_unit(fallbackUnit);
        if (!fallbackUnit.empty() && !units) {
            throw std::runtime_error("Choose metres, international feet, or US survey feet for the lidar vertical units.");
        }
        std::vector<RawLidarTile> tiles;
        std::optional<CoordRef> horizontalCrs;
        lapis::SharedPJ datum;
        for (const auto& path : paths) {
            with_input_context(path, [&] {
                const lapis::LasIO las(path);
                const lapis::LasExtent bounds(las);
                const auto& crs = bounds.crs();
                require_projected_lidar_crs(crs);
                if (horizontalCrs && !horizontalCrs->isConsistentHoriz(crs)) {
                    throw std::runtime_error("All LAS/LAZ tiles must use the same horizontal CRS.");
                }
                if (!horizontalCrs) {
                    horizontalCrs = crs;
                }
                const auto metadata = las_vertical_metadata(las, crs);
                require_matching_datums(datum, metadata.datum);
                if (!datum) {
                    datum = metadata.datum;
                }
                const auto elevationUnit = metadata.unit ? metadata.unit : units;
                if (!elevationUnit) {
                    throw std::runtime_error("No embedded vertical units. Choose the lidar vertical units in Project Settings.");
                }
                if (!std::isfinite(bounds.xmin()) || !std::isfinite(bounds.xmax()) || !std::isfinite(bounds.ymin())
                    || !std::isfinite(bounds.ymax()) || bounds.xmin() > bounds.xmax() || bounds.ymin() > bounds.ymax()) {
                    throw std::runtime_error("The point cloud has invalid bounds.");
                }
                if (bounds.nPoints()) {
                    tiles.push_back({path, bounds, *elevationUnit});
                }
            });
        }
        if (tiles.empty()) {
            throw std::runtime_error("No points were found in the LAS/LAZ source.");
        }
        return tiles;
    }

    std::vector<RxGamingRxUnit> build_raw_lidar_units(const ProjectSettings& settings,
        const std::vector<RawLidarTile>& tiles, const lapis::VectorDataset<lapis::MultiPolygon>& units,
        const rxtools::allometry::DbhModel& dbhModel, const ProgressCallback& progress) {
        const auto grid = import_alignment(tiles, units.extent(), units.crs().getXYLinearUnits()->convertOneFromSI(1));
        Raster<double> canopy(grid);
        {
            report(progress, "ground_dem", settings.lidarDemPath.empty()
                ? "Deriving the ground DEM from class-2 returns" : "Loading the supplied ground DEM");
            const auto dem = settings.lidarDemPath.empty()
                ? derive_dem(tiles, grid) : load_dem(settings.lidarDemPath, tiles, grid, progress);
            report(progress, "canopy_height", "Calculating canopy heights above the ground DEM");
            const auto canopyFilter = std::make_shared<CanopyReturns>();
            bool foundTerrainOverlap = false;
            stream_points(tiles, grid, canopyFilter, [&](cell_t cell, double elevation) {
                if (dem[cell].has_value()) {
                    const double height = std::max(0.0, elevation - dem[cell].value());
                    auto current = canopy[cell];
                    if (!current.has_value() || height > current.value()) {
                        current = height;
                    }
                    foundTerrainOverlap = true;
                }
            });
            if (!foundTerrainOverlap) {
                throw std::runtime_error("No usable LAS/LAZ returns overlap the ground DEM in the treatment area.");
            }
        }

        const auto& fields = units.getAllFieldNames();
        const bool hasName = std::find(fields.begin(), fields.end(), settings.unitName) != fields.end();
        const int count = static_cast<int>(units.nFeature());
        std::vector<RxGamingRxUnit> result;
        for (int i = 0; i < count; ++i) {
            const auto feature = units.getFeature(i);
            const auto name = hasName ? feature.getStringField(settings.unitName) : "unit_" + std::to_string(i);
            const auto& geometry = feature.getGeometry();
            report(progress, "unit_start", "Segmenting crowns for " + name, i, name, i, count);
            auto unit = with_input_context(name, [&]() -> std::optional<RxGamingRxUnit> {
                if (!grid.overlapsUnsafe(geometry.boundingBox())) {
                    return std::nullopt;
                }
                return make_raw_unit(name, geometry,
                    lapis::cropRaster(canopy, geometry.boundingBox(), lapis::SnapType::out), dbhModel);
            });
            if (unit) {
                result.push_back(std::move(*unit));
                report(progress, "unit_complete", "Completed " + name, i, name, i + 1, count);
            }
            else {
                report(progress, "unit_skipped", "Skipped " + name + " because it has no usable canopy or treetops.", i, name, i + 1, count);
            }
        }
        if (result.empty()) {
            throw std::runtime_error("No playable treatment units were found in the LAS/LAZ data.");
        }
        return result;
    }
}
