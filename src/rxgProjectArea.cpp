/*
Copyright(C) 2024  University of Washington
This program is free software : you can redistribute it and /or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with this program.If not, see https ://www.gnu.org/licenses/.

Bryce Bartl - Geller
University of Washington Forest Resilience Lab
2 / 22 / 2026

rxgprojectarea.cpp
*/

#include "rxgProjectArea.hpp"
#include "rxgRawLidar.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace rxgaming {
    RxGamingProjectArea::RxGamingProjectArea(std::vector<RxGamingRxUnit> units) : rxUnits(std::move(units)) {}

    namespace {
        std::string crs_to_string(const lapis::CoordRef& crs) {
            std::ostringstream stream;
            stream
                << "epsg=" << crs.getEPSG()
                << " shortName=" << crs.getShortName();
            const auto wkt = crs.getSingleLineWKT();
            if (!wkt.empty()) {
                stream << " wkt=" << wkt;
            }
            return stream.str();
        }

        std::string extent_to_string(const lapis::Extent& extent) {
            std::ostringstream stream;
            stream
                << "[xmin=" << extent.xmin()
                << ", xmax=" << extent.xmax()
                << ", ymin=" << extent.ymin()
                << ", ymax=" << extent.ymax()
                << "]";
            return stream.str();
        }

        void emit_progress(
            const ProgressCallback& progressCallback,
            const std::string& stage,
            const std::string& message,
            int unitIndex = -1,
            const std::string& unitName = std::string(),
            int completed = -1,
            int total = -1)
        {
            if (!progressCallback) {
                return;
            }
            progressCallback(ProgressEvent{stage, message, unitIndex, unitName, completed, total});
        }

        rxtools::allometry::DbhModel fit_dbh_model(const ProjectSettings& ps, const lapis::Extent& extent,
            const lapis::LinearUnit& units, const ProgressCallback& progress) {
            emit_progress(progress, "read_fia", "Reading FIA data from " + ps.fiaPath);
            auto reader = rxtools::allometry::FIAReader(ps.fiaPath);
            const auto distance = units.convertOneToThis(10000, lapis::linearUnitPresets::meter);
            const lapis::Extent buffered(extent.xmin() - distance, extent.xmax() + distance,
                extent.ymin() - distance, extent.ymax() + distance, extent.crs());
            if (!reader.limitByExtent(buffered)) {
                throw std::runtime_error("No FIA plots in buffered extent of project area.");
            }
            emit_progress(progress, "build_fia_map", "Building FIA plot tree map");
            reader.makePlotTreeMap(std::vector<std::string>{ "DIA" });
            const auto trees = reader.collapsePlotTreeMap();
            emit_progress(progress, "fit_dbh_model", "Fitting DBH model");
            return rxtools::allometry::DbhModel(trees.height, trees.get("DIA"),
                lapis::linearUnitPresets::internationalFoot, lapis::linearUnitPresets::internationalInch);
        }
    }

    RxGamingProjectArea::RxGamingProjectArea(const ProjectSettings& ps, const ProgressCallback& progressCallback) {
        emit_progress(progressCallback, "load_units", "Loading unit polygons from " + ps.unitPolyPath);
        auto unitPolygon = lapis::VectorDataset<lapis::MultiPolygon>(ps.unitPolyPath);
        emit_progress(progressCallback, "load_lidar", "Loading lidar dataset from " + ps.lidarPath);
        const auto source = resolve_lidar_source(ps.lidarPath);
        if (!source.pointFiles.empty()) {
            emit_progress(progressCallback, "validate_lidar", "Validating LAS/LAZ metadata");
            const auto tiles = read_lidar_tiles(source.pointFiles, ps.lidarVerticalUnits);
            auto crs = lapis::CoordRef(lapis::getHorizontalCrs(tiles.front().extent.crs().getSharedPtr()));
            crs.setZUnits(lapis::linearUnitPresets::meter);
            if (!unitPolygon.nFeature() || unitPolygon.crs().isEmpty()) {
                throw std::runtime_error("LAS/LAZ import requires treatment polygons with a defined coordinate reference system.");
            }
            emit_progress(progressCallback, "project_units", "Projecting units into lidar CRS");
            if (!unitPolygon.crs().isConsistentHoriz(crs)
                && !lapis::CoordTransformFactory::getTransform(unitPolygon.crs(), crs).getSharedPtr()) {
                throw std::runtime_error("Unable to project the treatment polygons into the LAS/LAZ coordinate reference system.");
            }
            unitPolygon.projectInPlace(crs);
            const auto& unitExtent = unitPolygon.extent();
            if (!std::isfinite(unitExtent.xmin()) || !std::isfinite(unitExtent.xmax())
                || !std::isfinite(unitExtent.ymin()) || !std::isfinite(unitExtent.ymax())) {
                throw std::runtime_error("Treatment polygons could not be projected into the LAS/LAZ coordinate reference system.");
            }
            if (std::none_of(tiles.begin(), tiles.end(), [&](const auto& tile) { return tile.extent.touches(unitExtent); })) {
                throw std::runtime_error("The point clouds and treatment units do not overlap.");
            }
            const auto dbhModel = fit_dbh_model(ps, unitExtent, crs.getXYLinearUnits().value(), progressCallback);
            rxUnits = build_raw_lidar_units(ps, tiles, unitPolygon, dbhModel, progressCallback);
            emit_progress(progressCallback, "finished", "Finished building project area with " + std::to_string(rxUnits.size()) + " units");
            return;
        }
        if (!source.processed) {
            throw std::runtime_error("No processed lidar dataset or LAS/LAZ tiles found at " + ps.lidarPath);
        }
        const auto& lidar = source.processed;

        emit_progress(progressCallback, "project_units", "Projecting units into lidar CRS");
        unitPolygon.projectInPlace(lidar->crs());
        const auto dbhModel = fit_dbh_model(ps, unitPolygon.extent(), lidar->units().value(), progressCallback);

        std::pair<lapis::coord_t, lapis::coord_t> expectedRes{};
        auto units = lidar->units();
        if (lidar->type() == processedfolder::RunType::fusion) {
            if(units->name() == "metre") {
                expectedRes.first = 0.75;
            }
            else {
                expectedRes.first = 2.4606;
            }
        }
        else {
            expectedRes.first = lidar->csmAlignment()->xres();
        }
        expectedRes.second = 0;

        emit_progress(progressCallback, "load_mask", "Loading shared mask raster");
        auto l = lapis::VectorDataset<lapis::MultiPolygon>(processedfolder::stringOrThrow(lidar->tileLayoutVector()));
        auto mask = lapis::Raster<lapis::cell_t>(processedfolder::stringOrThrow(lidar->maskRaster()));
        unitPolygon.projectInPlace(mask.crs());
        const int totalUnits = (int)unitPolygon.nFeature();
        emit_progress(
            progressCallback,
            "process_units",
            "Processing " + std::to_string(totalUnits) + " units across " + std::to_string(lidar->nTiles()) + " tiles",
            -1,
            std::string(),
            0,
            totalUnits);

        bool nameFieldExists = false;
        if(std::find(
            unitPolygon.getAllFieldNames().begin(),
            unitPolygon.getAllFieldNames().end(),
            ps.unitName) != unitPolygon.getAllFieldNames().end()) 
        {
            nameFieldExists = true;
        }

        std::atomic<int> completedUnits(0);
        #pragma omp parallel num_threads(ps.nThread)
        {
            std::vector<RxGamingRxUnit> localUnits;

            #pragma omp for nowait
            for(int i = 0; i < unitPolygon.nFeature(); ++i) {
                int thisThreadNum =  omp_get_thread_num();
                auto unit = unitPolygon.getFeature(i);
                std::string name;
                if(nameFieldExists) {
                    name = unit.getStringField(ps.unitName);
                } else {
                    std::ostringstream nameFallback;
                    nameFallback << "unit_" << i;
                    name = nameFallback.str();
                }
                
                emit_progress(
                    progressCallback,
                    "unit_start",
                    "[Thread " + std::to_string(thisThreadNum) + "] Starting unit " + std::to_string(i) + " (" + name + ")",
                    i,
                    name,
                    completedUnits.load(),
                    totalUnits);
                std::vector<lapis::Raster<double>> chm;
                std::vector<lapis::Raster<int>> basinMap;
                std::unordered_set<std::string> usedTiles;
                rxtools::TaoList taos(mask.crs());
                try {
                    if (mask.dataOverlapsMultiPolygon(unit.getGeometry())) {
                        auto thisMask = mask;
                        try {
                            thisMask = lapis::cropRaster(thisMask, unit.getGeometry().boundingBox(), lapis::SnapType::out);
                        }
                        catch (const lapis::CRSMismatchException& e) {
                            const auto& unitExtent = unit.getGeometry().boundingBox();
                            std::ostringstream message;
                            message
                                << "[Thread " << thisThreadNum << "] Unit " << i << " (" << name
                                << ") mask crop CRS mismatch"
                                << " unitExtent=" << extent_to_string(unitExtent)
                                << " maskExtent=" << extent_to_string(thisMask)
                                << " unitCrs={" << crs_to_string(unitExtent.crs()) << "}"
                                << " maskCrs={" << crs_to_string(thisMask.crs()) << "}"
                                << " lidar.crs={" << crs_to_string(lidar->crs()) << "}"
                                << ": " << e.what();
                            emit_progress(progressCallback, "unit_debug", message.str(), i, name, completedUnits.load(), totalUnits);
                            throw;
                        }
                        thisMask.maskByMultiPolygon(unit.getGeometry());
                        thisMask = lapis::trimRaster(thisMask);

                        for (int j = 0; j < lidar->nTiles(); j++) {
                            auto e = lidar->extentByTile(j);
                            if (e) {
                                if (unit.getGeometry().overlapsExtent(e.value())) {
                                    auto thisBasinMap = lapis::Raster<int>(processedfolder::stringOrThrow(lidar->watershedSegmentRaster(j))) + i * 10000;
                                    //thisBasinMap.repairResolution(expectedRes.first, expectedRes.first, expectedRes.second, expectedRes.second);

                                    basinMap.push_back(thisBasinMap);

                                    auto s = processedfolder::stringOrThrow(lidar->csmRaster(j));
                                    if (std::find(usedTiles.begin(), usedTiles.end(), s) == usedTiles.end()) {
                                        auto thisChm = lapis::Raster<double>(s);
                                        //thisChm.repairResolution(expectedRes.first, expectedRes.first, expectedRes.second, expectedRes.second);
                                        chm.push_back(thisChm);
                                        usedTiles.emplace(s);
                                    }

                                    std::unordered_map<int, int> basinIdToNcells;
                                    for (lapis::cell_t c = 0; c < thisBasinMap.ncell(); ++c) {
                                        if(thisBasinMap[c].has_value()) {
                                            auto val = thisBasinMap[c].value();
                                            if(basinIdToNcells.find(val) == basinIdToNcells.end()) {
                                                basinIdToNcells[val] = 1;
                                            }
                                            else {
                                                basinIdToNcells[val]++;
                                            }
                                        }
                                    }

                                    lapis::VectorDataset<lapis::Point> pts(lidar->highPoints(j)->string());
                                    for (int k = 0; k < pts.nFeature(); k++) {
                                        auto xy = lidar->coordGetterPoint()(pts.getFeature(k));
                                        if (thisMask.contains(xy.x, xy.y)) {
                                            bool pointInMask = false;
                                            try {
                                                pointInMask = thisMask.atXY(xy.x, xy.y).has_value();
                                            }
                                            catch (const std::exception& e) {
                                                std::ostringstream message;
                                                message
                                                    << "[Thread " << thisThreadNum << "] Unit " << i << " (" << name
                                                    << ") mask lookup failed for tile " << j
                                                    << " pointIndex=" << k
                                                    << " xy=(" << xy.x << ", " << xy.y << ")"
                                                    << " maskExtent=" << extent_to_string(thisMask)
                                                    << ": " << e.what();
                                                emit_progress(progressCallback, "unit_debug", message.str(), i, name, completedUnits.load(), totalUnits);
                                                throw;
                                            }

                                            if (pointInMask) {
                                                if (!thisBasinMap.contains(xy.x, xy.y)) {
                                                    continue;
                                                }
                                                xtl::xoptional<int> val;
                                                try {
                                                    val = thisBasinMap.atXY(xy.x, xy.y);
                                                }
                                                catch (const std::exception& e) {
                                                    std::ostringstream message;
                                                    message
                                                        << "[Thread " << thisThreadNum << "] Unit " << i << " (" << name
                                                        << ") basin lookup failed for tile " << j
                                                        << " pointIndex=" << k
                                                        << " xy=(" << xy.x << ", " << xy.y << ")"
                                                        << " basinExtent=" << extent_to_string(thisBasinMap)
                                                        << " maskExtent=" << extent_to_string(thisMask)
                                                        << ": " << e.what();
                                                    emit_progress(progressCallback, "unit_debug", message.str(), i, name, completedUnits.load(), totalUnits);
                                                    throw;
                                                }
                                                if (!val.has_value()) {
                                                    continue;
                                                }
                                                double a = (double)basinIdToNcells[val.value()] * thisBasinMap.xres() * thisBasinMap.yres();
                                                auto height = lidar->heightGetterPoint()(pts.getFeature(k));
                                                //at some point the vert unit for dbh should not be hard coded.
                                                taos.addTao(xy,
                                                    height,
                                                    3,
                                                    a,
                                                    dbhModel.predict(height, lapis::linearUnitPresets::meter, lapis::linearUnitPresets::centimeter)
                                                );
                                            }
                                        }
                                    }
                                }
                            }
                        } // for(int j = 0;...)

                        if (basinMap.empty() || chm.empty()) {
                            int completed = completedUnits.fetch_add(1) + 1;
                            emit_progress(
                                progressCallback,
                                "unit_skipped",
                                "[Thread " + std::to_string(thisThreadNum) + "] Skipped unit " + std::to_string(i) + " (" + name + ") because no overlapping lidar rasters were collected",
                                i,
                                name,
                                completed,
                                totalUnits);
                            continue;
                        }

                        auto mergeVectorInt = [](std::vector<lapis::Raster<int>>& v) {
                            std::vector<lapis::Raster<int>*> toMerge;
                            for (int i = 0; i < v.size(); i++) {
                                toMerge.push_back(&v[i]);
                            }
                            return lapis::mosaicInside(toMerge);
                        };
                        auto outBasin = mergeVectorInt(basinMap);

                        auto mergeVectorDouble = [](std::vector<lapis::Raster<double>>& v) {
                            std::vector<lapis::Raster<double>*> toMerge;
                            for (int i = 0; i < v.size(); i++) {
                                toMerge.push_back(&v[i]);
                            }
                            return lapis::mosaicInside(toMerge);
                        };
                        auto outChm = mergeVectorDouble(chm);
                        
                        auto tmp = outBasin;
                        for (lapis::cell_t cell = 0; cell < outBasin.ncell(); ++cell) {
                            auto x = outBasin.xFromCellUnsafe(cell);
                            auto y = outBasin.yFromCellUnsafe(cell);
                            if(((lapis::Extent)thisMask).contains(x,y)) {
                                if (!thisMask.atXY(outBasin.xFromCellUnsafe(cell),outBasin.yFromCellUnsafe(cell)).has_value()) {
                                    tmp.atCell(cell).has_value() = false;
                                }
                                else {
                                    tmp.atCell(cell).has_value() = true;
                                }
                            }
                            else {
                                tmp.atCell(cell).has_value() = false;
                            }
                        }
                        outChm.mask(tmp);
                        outBasin.mask(tmp);

                        outChm = lapis::trimRaster(outChm);
                        outBasin = lapis::trimRaster(outBasin);

                        outBasin = lapis::cropRaster(outBasin, outChm, lapis::SnapType::out);
                        outBasin = lapis::extendRaster(outBasin, outChm, lapis::SnapType::in);

                        localUnits.emplace_back(name, thisMask, outChm, outBasin, taos);
                        int completed = completedUnits.fetch_add(1) + 1;
                        emit_progress(
                            progressCallback,
                            "unit_complete",
                            "[Thread " + std::to_string(thisThreadNum) + "] Completed unit " + std::to_string(i) + " (" + name + ")",
                            i,
                            name,
                            completed,
                            totalUnits);
                    }
                    else {
                        int completed = completedUnits.fetch_add(1) + 1;
                        emit_progress(
                            progressCallback,
                            "unit_skipped",
                            "[Thread " + std::to_string(thisThreadNum) + "] Skipped unit " + std::to_string(i) + " (" + name + ") because the project mask does not overlap",
                            i,
                            name,
                            completed,
                            totalUnits);
                        continue;
                    }
                } // try:
                catch (const processedfolder::FileNotFoundException& e) {
                    int completed = completedUnits.fetch_add(1) + 1;
                    emit_progress(
                        progressCallback,
                        "unit_skipped",
                        "[Thread " + std::to_string(thisThreadNum) + "] Skipped unit " + std::to_string(i) + " (" + name + ") due to missing file: " + std::string(e.what()),
                        i,
                        name,
                        completed,
                        totalUnits);
                    continue;
                }
                catch (const std::exception& e) {
                    emit_progress(
                        progressCallback,
                        "unit_failed",
                        "[Thread " + std::to_string(thisThreadNum) + "] Unit " + std::to_string(i) + " (" + name + ") failed: " + std::string(e.what()),
                        i,
                        name,
                        completedUnits.load(),
                        totalUnits);
                    throw;
                }
                catch (...) {
                    emit_progress(
                        progressCallback,
                        "unit_failed",
                        "[Thread " + std::to_string(thisThreadNum) + "] Unit " + std::to_string(i) + " (" + name + ") failed with an unknown exception",
                        i,
                        name,
                        completedUnits.load(),
                        totalUnits);
                    throw;
                }
            } // for(lapis::ConstFeature<lapis::MultiPolygon> unit : unitPolygon)

            #pragma omp critical
            {
                rxUnits.insert(rxUnits.end(), localUnits.begin(), localUnits.end());
            }
        } // #pragma omp parallel
        emit_progress(
            progressCallback,
            "finished",
            "Finished building project area with " + std::to_string(rxUnits.size()) + " units",
            -1,
            std::string(),
            totalUnits,
            totalUnits);
    }
}
