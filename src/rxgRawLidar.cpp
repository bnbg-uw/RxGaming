#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

#include "rxgRawLidar.hpp"
#include "rxgLapisCanopy.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <new>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>

#include <gdal_alg.h>
#include <gdalwarper.h>

namespace rxgaming {
    namespace {
        namespace fs = std::filesystem;
        using lapis::Alignment;
        using lapis::cell_t;
        using lapis::CoordRef;
        using lapis::LinearUnit;
        using lapis::Raster;
        using namespace lapis::linearUnitPresets;

        namespace bg = boost::geometry;
        namespace bgi = boost::geometry::index;
        template<size_t Dimension>
        using IndexPoint = bg::model::point<double, Dimension, bg::cs::cartesian>;
        template<typename Value>
        using SpatialIndex = bgi::rtree<Value, bgi::rstar<16>>;

        constexpr double canopyResolution = 0.75;
        constexpr double maxGridCells = 10'000'000;
        // Keep point storage and GDAL's terrain triangulation bounded.
        constexpr size_t maxChunkPoints = 2'000'000;
        constexpr size_t maxTerrainPoints = 250'000;
        constexpr std::int64_t coreCells = 64;
        // A supported canopy raster can intersect at most two strips of
        // partially occupied buckets along either axis.
        constexpr size_t maxOccupiedBuckets = 2 * (static_cast<size_t>(maxGridCells) / coreCells + 1) + 4;
        constexpr std::int64_t defaultOverlap = 16;
        constexpr std::int64_t minOverlap = 2;
        constexpr std::int64_t maxOverlap = 64;
        constexpr size_t batchSize = 2048;
        constexpr std::uintmax_t scratchReserve = 10ULL * 1024 * 1024 * 1024;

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
            catch (const std::bad_alloc&) {
                throw std::runtime_error(path + ": Not enough memory to process the lidar data. Use smaller treatment units or a processed lidar folder.");
            }
            catch (const std::exception& error) {
                throw std::runtime_error(path + ": " + error.what());
            }
        }

        struct PointCoordinates {
            double x, y, z;
        };

        struct CloudPoint {
            PointCoordinates coordinates;
            std::uint8_t classification;
            bool withheld;
        };

        bool terrain_return(const CloudPoint& point) {
            return point.classification == lapis::classification::ground || point.classification == lapis::classification::water;
        }

        std::string path_text(const fs::path& path) {
            const auto utf8 = path.u8string();
            return {utf8.begin(), utf8.end()};
        }

        fs::path project_folder(const std::string& path) {
            if (path.empty()) {
                throw std::runtime_error("Choose an Auto-Save project folder for raw LAS/LAZ imports.");
            }
            auto folder = fs::absolute(fs::path(std::u8string(path.begin(), path.end()))).lexically_normal();
            if (folder.has_relative_path() && !folder.has_filename()) {
                folder = folder.parent_path();
            }
            if (lowercase(path_text(folder.extension())) == ".json") {
                throw std::runtime_error("Choose an Auto-Save project folder instead of a JSON file.");
            }
            const auto existing = fs::exists(folder) ? folder : folder.parent_path();
            if (!fs::is_directory(existing)) {
                throw std::runtime_error("Choose an Auto-Save folder or a new folder under an existing directory.");
            }
            const auto resolved = fs::canonical(existing);
#ifdef _WIN32
            const auto volume_id = [](const fs::path& location) {
                std::wstring mount(32768, L'\0');
                std::array<wchar_t, 128> id{};
                if (!GetVolumePathNameW(location.c_str(), mount.data(), static_cast<DWORD>(mount.size()))
                    || !GetVolumeNameForVolumeMountPointW(mount.c_str(), id.data(), static_cast<DWORD>(id.size()))) {
                    throw std::runtime_error("Choose an Auto-Save folder on a local drive whose volume can be verified.");
                }
                return std::wstring(id.data());
            };
            std::wstring windows(32768, L'\0');
            const auto length = GetSystemWindowsDirectoryW(windows.data(), static_cast<UINT>(windows.size()));
            if (!length || length >= windows.size()) {
                throw std::runtime_error("Unable to verify the Windows system volume for LiDAR scratch storage.");
            }
            windows.resize(length);
            const auto projectVolume = volume_id(resolved);
            const auto systemVolume = volume_id(fs::canonical(windows));
            if (CompareStringOrdinal(projectVolume.c_str(), -1, systemVolume.c_str(), -1, TRUE) == CSTR_EQUAL) {
                throw std::runtime_error("Choose an Auto-Save folder outside the Windows system volume for raw LAS/LAZ imports.");
            }
            const DWORD access = existing == folder ? FILE_ADD_SUBDIRECTORY | FILE_ADD_FILE : FILE_ADD_SUBDIRECTORY;
            const auto handle = CreateFileW(resolved.c_str(), access,
                FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr, OPEN_EXISTING, FILE_FLAG_BACKUP_SEMANTICS, nullptr);
            if (handle == INVALID_HANDLE_VALUE) {
                throw std::runtime_error("The Auto-Save folder or its parent is not writable: " + path_text(resolved));
            }
            CloseHandle(handle);
#endif
            return existing == folder ? resolved : resolved / folder.filename();
        }

        void check_scratch_space(const fs::path& folder, std::uintmax_t bytes) {
            const auto space = fs::space(folder);
            if (space.available < scratchReserve || bytes > space.available - scratchReserve) {
                throw std::runtime_error("Insufficient space for LiDAR scratch data in " + path_text(folder)
                    + ". Choose an Auto-Save drive with enough space for the import and a 10 GiB reserve.");
            }
        }

        class ScratchRun {
        public:
            explicit ScratchRun(const fs::path& folder) {
                static std::atomic_uint64_t sequence{0};
                const auto time = std::chrono::steady_clock::now().time_since_epoch().count();
                do {
                    path = folder / (".rxgaming-lidar-" + std::to_string(time) + "-" + std::to_string(sequence++));
                } while (!fs::create_directory(path));
            }

            ScratchRun(const ScratchRun&) = delete;
            ScratchRun& operator=(const ScratchRun&) = delete;

            ~ScratchRun() {
                if (!path.empty()) {
                    std::error_code error;
                    fs::remove_all(path, error);
                }
            }

            void finish() {
                fs::remove_all(path);
                path.clear();
            }

            fs::path path;
        };

        template<typename Record, typename Visit>
        bool read_scratch_records(const fs::path& path, const std::function<void()>& checkpoint, Visit visit) {
            std::ifstream stream(path, std::ios::binary);
            if (!stream) {
                throw std::runtime_error("Unable to open LiDAR scratch file " + path_text(path));
            }
            std::array<Record, batchSize> batch;
            while (stream.read(reinterpret_cast<char*>(batch.data()), sizeof(batch)) || stream.gcount() > 0) {
                if (checkpoint) {
                    checkpoint();
                }
                const auto bytes = static_cast<size_t>(stream.gcount());
                if (stream.bad() || bytes % sizeof(Record)) {
                    throw std::runtime_error("Unable to read LiDAR scratch file " + path_text(path));
                }
                for (size_t i = 0; i < bytes / sizeof(Record); ++i) {
                    if (!visit(batch[i])) {
                        return false;
                    }
                }
            }
            if (stream.bad() || !stream.eof()) {
                throw std::runtime_error("Unable to read LiDAR scratch file " + path_text(path));
            }
            return true;
        }

        struct CellWindow {
            std::int64_t west, south, east, north;

            bool contains(std::int64_t x, std::int64_t y) const {
                return x >= west && x < east && y >= south && y < north;
            }

            CellWindow buffered(std::int64_t cells) const {
                return {west - cells, south - cells, east + cells, north + cells};
            }
        };

        using BucketKey = std::pair<std::int64_t, std::int64_t>;

        std::int64_t bucket_index(std::int64_t cell) {
            return cell / coreCells - (cell % coreCells < 0 ? 1 : 0);
        }

        class PointBuckets {
        public:
            PointBuckets(const fs::path& directory, double cellSize) : directory(directory), cellSize(cellSize) {}

            std::int64_t cell_index(double value) const {
                const double index = std::floor(value / cellSize);
                // Leave room for buffering and window arithmetic.
                if (!std::isfinite(index) || std::abs(index) >= 1e15) {
                    throw std::runtime_error("LiDAR coordinates exceed the supported canopy grid range.");
                }
                return static_cast<std::int64_t>(index);
            }

            void append(const CloudPoint& point) {
                const BucketKey key{bucket_index(cell_index(point.coordinates.x)), bucket_index(cell_index(point.coordinates.y))};
                const auto slot = (std::hash<std::int64_t>{}(key.first) * 31U + std::hash<std::int64_t>{}(key.second)) % buffers.size();
                auto& buffer = buffers[slot];
                if (buffer.key != key || buffer.points.size() == batchSize) {
                    flush(buffer);
                    buffer.key = key;
                }
                buffer.points.push_back(point);
            }

            void flush() {
                for (auto& buffer : buffers) {
                    flush(buffer);
                }
            }

            const std::set<BucketKey>& keys() const { return written; }

            template<typename Visit>
            bool visit(const CellWindow& window, const std::function<void()>& checkpoint, Visit visitPoint) const {
                for (auto y = bucket_index(window.south); y <= bucket_index(window.north - 1); ++y) {
                    for (auto x = bucket_index(window.west); x <= bucket_index(window.east - 1); ++x) {
                        if (!written.contains({x, y})) {
                            continue;
                        }
                        if (!read_scratch_records<CloudPoint>(bucket_path({x, y}), checkpoint, [&](const CloudPoint& point) {
                            return !window.contains(cell_index(point.coordinates.x), cell_index(point.coordinates.y)) || visitPoint(point);
                        })) {
                            return false;
                        }
                    }
                }
                return true;
            }

        private:
            struct Buffer {
                BucketKey key{};
                std::vector<CloudPoint> points;
            };
            fs::path bucket_path(const BucketKey& key) const {
                return directory / (std::to_string(key.first) + "_" + std::to_string(key.second) + ".points");
            }
            void flush(Buffer& buffer) {
                if (buffer.points.empty()) {
                    return;
                }
                if (written.size() >= maxOccupiedBuckets && !written.contains(buffer.key)) {
                    throw std::runtime_error("LiDAR returns are spread across too many spatial buckets. Split the treatment unit into smaller areas.");
                }
                const auto bytes = buffer.points.size() * sizeof(CloudPoint);
                check_scratch_space(directory, bytes);
                const auto path = bucket_path(buffer.key);
                std::ofstream stream(path, std::ios::binary | std::ios::app);
                stream.write(reinterpret_cast<const char*>(buffer.points.data()), static_cast<std::streamsize>(bytes));
                stream.close();
                if (!stream) {
                    throw std::runtime_error("Unable to write LiDAR scratch file " + path_text(path));
                }
                written.insert(buffer.key);
                buffer.points.clear();
            }
            const fs::path& directory;
            double cellSize;
            std::array<Buffer, 32> buffers;
            std::set<BucketKey> written;
        };

        class PointReader : public lapis::CurrentLasPoint {
        public:
            using CurrentLasPoint::CurrentLasPoint;
            using CurrentLasPoint::advance;
        };

        template<typename Visit>
        void read_unit_points(const std::vector<RawLidarTile>& tiles, const lapis::Extent& bounds,
            const std::function<void()>& checkpoint, Visit visit) {
            for (const auto& tile : tiles) {
                if (!tile.extent.touches(bounds)) {
                    continue;
                }
                with_input_context(tile.path, [&] {
                    PointReader reader(tile.path);
                    while (reader.hasMorePoints()) {
                        if (checkpoint && reader.nPointsRemaining() % batchSize == 0) {
                            checkpoint();
                        }
                        reader.advance();
                        const double x = reader.x();
                        const double y = reader.y();
                        if (bounds.contains(x, y) && tile.extent.contains(x, y)) {
                            const double z = tile.elevationUnit.convertOneToSI(reader.z());
                            if (std::isfinite(z)) {
                                visit(CloudPoint{{x, y, z}, reader.classification(), reader.withheld()});
                            }
                        }
                    }
                });
            }
        }

        struct PointBounds {
            double xmin = std::numeric_limits<double>::infinity();
            double ymin = xmin;
            double xmax = -xmin;
            double ymax = -xmin;

            void include(const PointCoordinates& point) {
                xmin = std::min(xmin, point.x);
                ymin = std::min(ymin, point.y);
                xmax = std::max(xmax, point.x);
                ymax = std::max(ymax, point.y);
            }

            bool empty() const { return xmin > xmax; }
        };

        Alignment point_alignment(const PointBounds& bounds, const CoordRef& crs, double padding = 0) {
            const double cellSize = crs.getXYLinearUnits()->convertOneFromSI(canopyResolution);
            // Match lidR's zero-origin layout at extrema on cell edges.
            const auto gridLine = [cellSize](double value) {
                return std::nearbyint((value - 0.5 * cellSize) / cellSize);
            };
            const double west = gridLine(bounds.xmin - padding);
            const double south = gridLine(bounds.ymin - padding);
            const double columns = gridLine(bounds.xmax + padding) + 1 - west;
            const double rows = gridLine(bounds.ymax + padding) + 1 - south;
            if (!std::isfinite(rows * columns) || rows < 1 || columns < 1 || rows * columns > maxGridCells) {
                throw std::runtime_error("The 0.75 m canopy grid exceeds 10 million cells. Split the treatment unit into smaller areas.");
            }
            return Alignment(west * cellSize, south * cellSize, static_cast<lapis::rowcol_t>(rows),
                static_cast<lapis::rowcol_t>(columns), cellSize, cellSize, crs);
        }

        cell_t point_cell(const Alignment& grid, double x, double y) {
            const auto row = std::clamp(grid.rowFromYUnsafe(y), lapis::rowcol_t{0}, grid.nrow() - 1);
            const auto col = std::clamp(grid.colFromXUnsafe(x), lapis::rowcol_t{0}, grid.ncol() - 1);
            return grid.cellFromRowColUnsafe(row, col);
        }

        class GroundTin {
            using GroundSample = std::pair<IndexPoint<2>, double>;
        public:
            explicit GroundTin(const std::vector<CloudPoint>& points, const LinearUnit& xyUnits) : xyUnits(xyUnits) {
                for (const auto& point : points) {
                    if (terrain_return(point)) {
                        if (ground.size() == maxTerrainPoints) {
                            throw std::runtime_error("Terrain triangulation supports up to 250,000 ground and water returns per chunk in memory. "
                                "Supply a ground DEM, use smaller treatment units, or select a processed lidar folder.");
                        }
                        ground.push_back(point.coordinates);
                    }
                }
                if (ground.empty()) {
                    throw std::runtime_error("No class-2 ground or class-9 water returns were found. Provide a ground DEM or ground-classified lidar.");
                }
                std::sort(ground.begin(), ground.end(), [](const auto& a, const auto& b) {
                    return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z);
                });
                ground.erase(std::unique(ground.begin(), ground.end(), [](const auto& a, const auto& b) {
                    return a.x == b.x && a.y == b.y;
                }), ground.end());

                // Translate projected coordinates before triangulating to retain precision.
                origin = ground.front();
                for (auto& point : ground) {
                    point.x -= origin.x;
                    point.y -= origin.y;
                }
                const auto& end = ground.back();
                const bool hasArea = std::any_of(ground.begin(), ground.end(), [&end](const auto& point) {
                    return end.x * point.y != end.y * point.x;
                });
                if (!hasArea) {
                    return;
                }
                if (!GDALHasTriangulation()) {
                    throw std::runtime_error("This GDAL installation lacks Delaunay triangulation support. Provide a ground DEM.");
                }

                std::vector<double> x, y;
                x.reserve(ground.size());
                y.reserve(ground.size());
                for (const auto& point : ground) {
                    x.push_back(point.x);
                    y.push_back(point.y);
                }
                triangulation.reset(GDALTriangulationCreateDelaunay(static_cast<int>(ground.size()), x.data(), y.data()));
                if (!triangulation || !GDALTriangulationComputeBarycentricCoefficients(triangulation.get(), x.data(), y.data())) {
                    throw std::runtime_error("Unable to triangulate the ground returns. Check the point cloud or provide a ground DEM.");
                }
            }

            double elevation(double x, double y) {
                x -= origin.x;
                y -= origin.y;
                int facet = -1;
                if (triangulation && GDALTriangulationFindFacetDirected(triangulation.get(), lastFacet, x, y, &facet)) {
                    lastFacet = facet;
                    const auto& vertices = triangulation->pasFacets[facet].anVertexIdx;
                    const auto& a = ground[vertices[0]];
                    const auto& b = ground[vertices[1]];
                    const auto& c = ground[vertices[2]];
                    const double abx = xyUnits.convertOneToSI(b.x - a.x);
                    const double aby = xyUnits.convertOneToSI(b.y - a.y);
                    const double acx = xyUnits.convertOneToSI(c.x - a.x);
                    const double acy = xyUnits.convertOneToSI(c.y - a.y);
                    const double abz = b.z - a.z;
                    const double acz = c.z - a.z;
                    const double nx = aby * acz - abz * acy;
                    const double ny = abz * acx - abx * acz;
                    const double nz = abx * acy - aby * acx;
                    // lidR sends near-vertical triangles through the same extrapolation as hull gaps.
                    double wa, wb, wc;
                    if (std::abs(nz) > 0.03 * std::hypot(nx, ny, nz)
                        && GDALTriangulationComputeBarycentricCoordinates(triangulation.get(), facet, x, y, &wa, &wb, &wc)) {
                        return wa * a.z + wb * b.z + wc * c.z;
                    }
                }
                return extrapolate(x, y);
            }

        private:
            double extrapolate(double x, double y) {
                if (!groundIndex) {
                    std::vector<GroundSample> samples;
                    samples.reserve(ground.size());
                    for (const auto& point : ground) {
                        samples.emplace_back(IndexPoint<2>(point.x, point.y), point.z);
                    }
                    groundIndex.emplace(samples.begin(), samples.end());
                }
                const auto nearest = bgi::nearest(IndexPoint<2>(x, y), 3);
                double sum = 0;
                double weights = 0;
                double closest = 0;
                double minimumDistance = std::numeric_limits<double>::infinity();
                for (auto it = groundIndex->qbegin(nearest); it != groundIndex->qend(); ++it) {
                    const auto& [point, z] = *it;
                    const double distance = std::hypot(bg::get<0>(point) - x, bg::get<1>(point) - y);
                    if (distance == 0) {
                        return z;
                    }
                    if (distance < minimumDistance) {
                        minimumDistance = distance;
                        closest = z;
                    }
                    if (distance <= 50) {
                        const double weight = 1 / distance;
                        sum += z * weight;
                        weights += weight;
                    }
                }
                return weights > 0 ? sum / weights : closest;
            }

            LinearUnit xyUnits;
            std::vector<PointCoordinates> ground;
            PointCoordinates origin{};
            std::unique_ptr<GDALTriangulation, decltype(&GDALTriangulationFree)> triangulation{nullptr, GDALTriangulationFree};
            std::optional<SpatialIndex<GroundSample>> groundIndex;
            int lastFacet = 0;
        };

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

        bool canopy_return(const CloudPoint& point) {
            using namespace lapis::classification;
            const auto height = point.coordinates.z;
            return !point.withheld && point.classification != lowPointNoise && point.classification != water
                && point.classification != highNoise && height >= lapis_canopy::minimumReturnHeight
                && height <= lapis_canopy::maximumReturnHeight;
        }

        void normalize_returns(std::vector<CloudPoint>& points, const std::string& demPath,
            const std::vector<RawLidarTile>& tiles, const CoordRef& crs, const ProgressCallback& progress,
            const std::function<void()>& checkpoint) {
            const auto apply = [&](auto elevation) {
                for (size_t i = 0; i < points.size(); ++i) {
                    if (checkpoint && i % batchSize == 0) {
                        checkpoint();
                    }
                    auto& point = points[i].coordinates;
                    point.z -= elevation(point);
                }
            };
            if (demPath.empty()) {
                GroundTin terrain(points, *crs.getXYLinearUnits());
                apply([&](const PointCoordinates& point) { return terrain.elevation(point.x, point.y); });
            }
            else {
                PointBounds bounds;
                for (const auto& point : points) {
                    bounds.include(point.coordinates);
                }
                const auto grid = point_alignment(bounds, crs, crs.getXYLinearUnits()->convertOneFromSI(canopyResolution));
                const auto dem = load_dem(demPath, tiles, grid, progress);
                apply([&](const PointCoordinates& point) {
                    const auto ground = dem[point_cell(grid, point.x, point.y)];
                    return ground.has_value() ? ground.value() : std::numeric_limits<double>::quiet_NaN();
                });
            }
            std::erase_if(points, [](const CloudPoint& point) { return !std::isfinite(point.coordinates.z); });
        }

        template<typename Add>
        void process_core(const PointBuckets& buckets, const CellWindow& core, const std::string& demPath,
            const std::vector<RawLidarTile>& tiles, const CoordRef& crs, const ProgressCallback& progress,
            const std::function<void()>& checkpoint, std::int64_t preferredOverlap, bool& reducedOverlap, const Add& add) {
            if (buckets.visit(core, checkpoint, [](const CloudPoint&) { return false; })) {
                return;
            }
            const auto width = core.east - core.west;
            const auto height = core.north - core.south;
            const bool canSplit = width > 1 || height > 1;
            const bool deriveTerrain = demPath.empty();
            const auto owns = [&](const PointCoordinates& point) {
                return core.contains(buckets.cell_index(point.x), buckets.cell_index(point.y));
            };
            const double cellSize = crs.getXYLinearUnits()->convertOneFromSI(canopyResolution);
            const auto location = " near (" + std::to_string(static_cast<double>(core.west) * cellSize)
                + ", " + std::to_string(static_cast<double>(core.south) * cellSize) + ").";

            bool searchingGround = false;
            for (auto overlap = preferredOverlap; ; ) {
                std::vector<CloudPoint> points;
                size_t terrainCount = 0;
                const bool fits = buckets.visit(core.buffered(overlap), checkpoint, [&](const CloudPoint& point) {
                    if (deriveTerrain && terrain_return(point)) {
                        ++terrainCount;
                    }
                    if (points.size() == maxChunkPoints || terrainCount > maxTerrainPoints) {
                        return false;
                    }
                    points.push_back(point);
                    return true;
                });
                if (fits && (!deriveTerrain || terrainCount)) {
                    reducedOverlap = reducedOverlap || overlap < defaultOverlap;
                    normalize_returns(points, demPath, tiles, crs, progress, checkpoint);
                    for (size_t i = 0; i < points.size(); ++i) {
                        if (checkpoint && i % batchSize == 0) {
                            checkpoint();
                        }
                        if (owns(points[i].coordinates)) {
                            add(points[i]);
                        }
                    }
                    return;
                }
                if (fits) {
                    if (overlap == maxOverlap) {
                        throw std::runtime_error("No usable terrain returns were found within 48 m of a LiDAR chunk" + location
                            + " Supply a ground DEM.");
                    }
                    searchingGround = true;
                    overlap = std::min(maxOverlap, overlap * 2);
                    continue;
                }
                if (searchingGround) {
                    throw std::runtime_error("Unable to reach ground returns within the LiDAR chunk memory limits" + location
                        + " Supply a ground DEM.");
                }
                if (canSplit) {
                    break;
                }
                if (overlap == minOverlap) {
                    throw std::runtime_error("A LiDAR chunk exceeds the in-memory point limits even with 1.5 m overlap" + location);
                }
                overlap /= 2;
            }

            auto first = core;
            auto second = core;
            if (width >= height) {
                first.east = second.west = core.west + width / 2;
            }
            else {
                first.north = second.south = core.south + height / 2;
            }
            const auto process_child = [&](const CellWindow& child) {
                const auto longest = std::max(child.east - child.west, child.north - child.south);
                const auto overlap = std::clamp(longest / 4, minOverlap, preferredOverlap);
                process_core(buckets, child, demPath, tiles, crs, progress, checkpoint, overlap, reducedOverlap, add);
            };
            process_child(first);
            process_child(second);
        }

        Alignment canopy_alignment(const lapis::Extent& bounds) {
            const auto& crs = bounds.crs();
            const auto units = *crs.getXYLinearUnits();
            const double cellSize = units.convertOneFromSI(canopyResolution);
            const double padding = units.convertOneFromSI(lapis_canopy::footprintRadiusMetres);
            const double west = std::floor((bounds.xmin() - padding) / cellSize);
            const double south = std::floor((bounds.ymin() - padding) / cellSize);
            const double columns = std::floor((bounds.xmax() + padding) / cellSize) + 1 - west;
            const double rows = std::floor((bounds.ymax() + padding) / cellSize) + 1 - south;
            if (!std::isfinite(rows * columns) || rows < 1 || columns < 1 || rows * columns > maxGridCells) {
                throw std::runtime_error("The buffered 0.75 m canopy grid exceeds 10 million cells. Split the treatment unit into smaller areas.");
            }
            return Alignment(west * cellSize, south * cellSize, static_cast<lapis::rowcol_t>(rows),
                static_cast<lapis::rowcol_t>(columns), cellSize, cellSize, crs);
        }

        std::optional<Raster<double>> build_unit_canopy(const ProjectSettings& settings, const fs::path& folder,
            const std::vector<RawLidarTile>& tiles, const lapis::MultiPolygon& geometry, const ProgressCallback& progress,
            const std::function<void()>& checkpoint, int unitIndex, const std::string& name, int total) {
            const auto& unitBounds = geometry.boundingBox();
            const auto& crs = unitBounds.crs();
            const auto xyUnits = *crs.getXYLinearUnits();
            const double cellSize = xyUnits.convertOneFromSI(canopyResolution);
            const auto bounds = lapis::bufferExtent(unitBounds, xyUnits.convertOneFromSI(45));
            const auto update = [&](const std::string& stage, const std::string& message) {
                report(progress, stage, message, unitIndex, name, unitIndex, total);
            };
            const bool deriveTerrain = settings.lidarDemPath.empty();
            std::optional<ScratchRun> scratch;
            std::optional<PointBuckets> buckets;
            std::vector<CloudPoint> points;
            size_t terrainCount = 0;
            read_unit_points(tiles, bounds, checkpoint, [&](const CloudPoint& point) {
                if (!buckets) {
                    if (deriveTerrain && terrain_return(point)) {
                        ++terrainCount;
                    }
                    if (points.size() < maxChunkPoints && terrainCount <= maxTerrainPoints) {
                        points.push_back(point);
                        return;
                    }
                    std::uintmax_t estimate = 0;
                    for (const auto& tile : tiles) {
                        if (tile.extent.touches(bounds)) {
                            if (tile.extent.nPoints() > (std::numeric_limits<std::uintmax_t>::max() - estimate) / sizeof(CloudPoint)) {
                                throw std::runtime_error("LiDAR scratch space estimate exceeds the supported range.");
                            }
                            estimate += sizeof(CloudPoint) * tile.extent.nPoints();
                        }
                    }
                    const auto scratchParent = project_folder(path_text(folder));
                    check_scratch_space(scratchParent, estimate);
                    scratch.emplace(scratchParent);
                    update("lidar_scratch", "Processing " + name + " in overlapping chunks. Scratch folder is " + path_text(scratch->path));
                    buckets.emplace(scratch->path, cellSize);
                    for (size_t i = 0; i < points.size(); ++i) {
                        if (checkpoint && i % batchSize == 0) {
                            checkpoint();
                        }
                        buckets->append(points[i]);
                    }
                    std::vector<CloudPoint>().swap(points);
                }
                buckets->append(point);
            });

            if (!buckets && points.empty()) {
                return std::nullopt;
            }
            auto maxima = [&] {
                lapis_canopy::MaxPoint rasterizer(canopy_alignment(bounds));
                const auto add = [&](const CloudPoint& point) {
                    if (canopy_return(point)) {
                        const auto& [x, y, z] = point.coordinates;
                        rasterizer.add(x, y, z);
                    }
                };
                if (!buckets) {
                    update("ground_dem", "Normalizing LiDAR heights for " + name);
                    normalize_returns(points, settings.lidarDemPath, tiles, crs, progress, checkpoint);
                    update("canopy_height", "Rasterizing canopy heights for " + name);
                    for (size_t i = 0; i < points.size(); ++i) {
                        if (checkpoint && i % batchSize == 0) {
                            checkpoint();
                        }
                        add(points[i]);
                    }
                    std::vector<CloudPoint>().swap(points);
                }
                else {
                    buckets->flush();
                    bool reducedOverlap = false;
                    size_t completed = 0;
                    const auto count = buckets->keys().size();
                    for (const auto& [x, y] : buckets->keys()) {
                        if (completed % 16 == 0) {
                            update("lidar_chunks", "Normalizing and rasterizing " + name + " (" + std::to_string(completed)
                                + " of " + std::to_string(count) + " blocks complete)");
                        }
                        const CellWindow core{x * coreCells, y * coreCells, (x + 1) * coreCells, (y + 1) * coreCells};
                        process_core(*buckets, core, settings.lidarDemPath, tiles, crs, progress, checkpoint,
                            defaultOverlap, reducedOverlap, add);
                        ++completed;
                    }
                    if (reducedOverlap) {
                        update("lidar_overlap", "Reduced LiDAR overlap in dense areas of " + name + ".");
                    }
                    scratch->finish();
                }
                return lapis::trimRaster(rasterizer.maxima);
            }();
            if (maxima.ncell() == 0) {
                return std::nullopt;
            }
            update("canopy_height", "Smoothing and filling canopy heights for " + name);
            return lapis_canopy::smooth_and_fill(std::move(maxima), checkpoint);
        }

        std::optional<RxGamingRxUnit> make_raw_unit(const std::string& name, const lapis::MultiPolygon& geometry,
            Raster<double> canopy, const rxtools::allometry::DbhModel& dbhModel,
            const std::function<void()>& checkpoint) {
            const auto seeds = lapis_canopy::high_points(canopy, checkpoint);
            const auto& bufferedGrid = static_cast<const Alignment&>(canopy);
            std::vector<bool> retained(seeds.size());
            bool hasTree = false;
            for (size_t i = 0; i < seeds.size(); ++i) {
                if (checkpoint && i % batchSize == 0) {
                    checkpoint();
                }
                const auto seed = seeds[i];
                retained[i] = geometry.containsPoint(bufferedGrid.xFromCellUnsafe(seed), bufferedGrid.yFromCellUnsafe(seed));
                hasTree = hasTree || retained[i];
            }
            if (!hasTree) {
                return std::nullopt;
            }

            auto labels = lapis_canopy::watershed(canopy, seeds, checkpoint);
            // The flood used every seed. Project only the resulting crowns with an in-unit treetop.
            auto clippedCanopy = lapis::cropRaster(canopy, geometry.boundingBox(), lapis::SnapType::out);
            clippedCanopy.maskByMultiPolygon(geometry);
            clippedCanopy = lapis::trimRaster(clippedCanopy);
            const auto& alignment = static_cast<const Alignment&>(clippedCanopy);
            labels = lapis::cropRaster(labels, alignment, lapis::SnapType::near);

            Raster<cell_t> mask(alignment);
            Raster<int> basins(alignment);
            std::vector<cell_t> crownSizes(seeds.size());
            for (cell_t cell = 0; cell < clippedCanopy.ncell(); ++cell) {
                if (checkpoint && cell % batchSize == 0) {
                    checkpoint();
                }
                if (!clippedCanopy[cell].has_value()) {
                    continue;
                }
                mask[cell] = 1;
                basins[cell] = lapis_canopy::backgroundBasin;
                const auto label = labels[cell];
                if (label.has_value()) {
                    const auto index = label.value() - lapis_canopy::backgroundBasin - 1;
                    if (retained[index]) {
                        basins[cell] = label.value();
                        ++crownSizes[index];
                    }
                }
            }

            rxtools::TaoList trees(canopy.crs());
            const auto xyUnits = *canopy.crs().getXYLinearUnits();
            const double cellArea = xyUnits.convertOneToSI(canopy.xres()) * xyUnits.convertOneToSI(canopy.yres());
            for (size_t i = 0; i < seeds.size(); ++i) {
                if (checkpoint && i % batchSize == 0) {
                    checkpoint();
                }
                if (!retained[i]) {
                    continue;
                }
                const auto seed = seeds[i];
                const auto height = canopy[seed].value();
                const auto area = cellArea * static_cast<double>(crownSizes[i]);
                const auto radius = xyUnits.convertOneFromSI(std::sqrt(area / std::numbers::pi));
                trees.addTao({canopy.xFromCellUnsafe(seed), canopy.yFromCellUnsafe(seed)}, height, radius, area,
                    dbhModel.predict(height, meter, centimeter));
            }
            RxGamingRxUnit unit(name, std::move(mask), std::move(clippedCanopy), std::move(basins), std::move(trees));
            unit.currentStructure = rxtools::StructureSummary(unit.taos, unit.clump_alignment(), unit.areaHa);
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

    void validate_raw_lidar_project_folder(const std::string& path) {
        project_folder(path);
    }

    std::vector<RxGamingRxUnit> build_raw_lidar_units(const ProjectSettings& settings,
        const std::vector<RawLidarTile>& tiles, const lapis::VectorDataset<lapis::MultiPolygon>& units,
        const rxtools::allometry::DbhModel& dbhModel, const ProgressCallback& progress,
        const std::function<void()>& checkpoint) {
        const auto folder = project_folder(settings.savePath);
        fs::create_directory(folder);
        const auto& fields = units.getAllFieldNames();
        const bool hasName = std::find(fields.begin(), fields.end(), settings.unitName) != fields.end();
        const int count = static_cast<int>(units.nFeature());
        std::vector<RxGamingRxUnit> result;
        for (int i = 0; i < count; ++i) {
            if (checkpoint) {
                checkpoint();
            }
            const auto feature = units.getFeature(i);
            const auto name = hasName ? feature.getStringField(settings.unitName) : "unit_" + std::to_string(i);
            const auto& geometry = feature.getGeometry();
            report(progress, "unit_start", "Reading buffered lidar points for " + name, i, name, i, count);
            auto unit = with_input_context(name, [&]() -> std::optional<RxGamingRxUnit> {
                auto canopy = build_unit_canopy(settings, folder, tiles, geometry, progress, checkpoint, i, name, count);
                if (!canopy) {
                    return std::nullopt;
                }
                report(progress, "segment_crowns", "Segmenting crowns for " + name, i, name, i, count);
                return make_raw_unit(name, geometry, std::move(*canopy), dbhModel, checkpoint);
            });
            if (checkpoint) {
                checkpoint();
            }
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
