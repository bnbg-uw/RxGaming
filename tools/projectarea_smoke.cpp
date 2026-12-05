#include "projectSettings.hpp"
#include "rxgProjectArea.hpp"
#include "rxgUtils.hpp"
#include "rxgTreatmentEngine.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <limits>
#include <mutex>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {
    using rxgaming::ProjectSettings;
    using rxgaming::RxGamingRxUnit;
    using rxgaming::TreatmentEngine;
    namespace fs = std::filesystem;

    constexpr double kBaFloor = 0.0;
    constexpr int kMaxCoverIterations = 24;

    bool nearlyEqual(double lhs, double rhs, double tolerance = 1e-6) {
        return std::abs(lhs - rhs) <= tolerance;
    }

    void printProgressEvent(const rxgaming::ProgressEvent& event) {
        static std::mutex progressMutex;
        std::lock_guard<std::mutex> lock(progressMutex);

        std::ostringstream line;
        line << "[progress] stage=" << event.stage;
        if (event.completed >= 0 && event.total >= 0) {
            line << " completed=" << event.completed << "/" << event.total;
        }
        if (event.unitIndex >= 0) {
            line << " unitIndex=" << event.unitIndex;
        }
        if (!event.unitName.empty()) {
            line << " unitName=" << event.unitName;
        }
        if (!event.message.empty()) {
            line << " message=" << event.message;
        }
        std::cout << line.str() << "\n" << std::flush;
    }

    bool sameTreatmentOutcome(const RxGamingRxUnit& lhs, const RxGamingRxUnit& rhs) {
        return lhs.treatedTaos.size() == rhs.treatedTaos.size()
            && lhs.cutTaos.size() == rhs.cutTaos.size()
            && nearlyEqual(lhs.treatedStructure.ba, rhs.treatedStructure.ba)
            && nearlyEqual(lhs.treatedStructure.tph, rhs.treatedStructure.tph)
            && nearlyEqual(lhs.treatedStructure.cc, rhs.treatedStructure.cc);
    }

    void optimizeCoverTreatment(RxGamingRxUnit& unit, double targetCc, TreatmentEngine& treater) {
        unit.targetStructure.cc = targetCc;

        RxGamingRxUnit bestUnit = unit;
        RxGamingRxUnit anchorUnit = unit;
        const bool currentIsFeasible = unit.currentStructure.cc >= targetCc;
        double bestGap = currentIsFeasible ? unit.currentStructure.cc - targetCc : std::numeric_limits<double>::infinity();

        double anchorBa = unit.currentStructure.ba;
        double stepBa = std::max(unit.currentStructure.ba * 0.25, 0.5);
        const double minStepBa = std::max(unit.currentStructure.ba * 0.001, 0.01);
        size_t lastCutCount = anchorUnit.cutTaos.size();
        int unchangedRuns = 0;

        for (int iteration = 0; iteration < kMaxCoverIterations; ++iteration) {
            if (stepBa < minStepBa) {
                break;
            }

            const double candidateBa = std::max(kBaFloor, anchorBa - stepBa);
            if (nearlyEqual(candidateBa, anchorBa, minStepBa * 0.5)) {
                stepBa *= 0.5;
                continue;
            }

            RxGamingRxUnit candidateUnit = anchorUnit;
            candidateUnit.targetStructure.ba = candidateBa;
            treater.do_treatment(candidateUnit, candidateUnit.dbhMin, candidateUnit.dbhMax);

            if (sameTreatmentOutcome(candidateUnit, anchorUnit)) {
                ++unchangedRuns;
                stepBa *= 0.5;
                if (unchangedRuns >= 2) {
                    break;
                }
                continue;
            }

            unchangedRuns = 0;
            const double candidateCc = candidateUnit.treatedStructure.cc;
            const bool candidateIsFeasible = candidateCc >= targetCc;
            const size_t candidateCutCount = candidateUnit.cutTaos.size();
            const bool oneTreeBreakpoint =
                candidateCutCount == lastCutCount + 1 || (candidateCutCount > 0 && candidateCutCount + 1 == lastCutCount);

            if (candidateIsFeasible) {
                const double candidateGap = candidateCc - targetCc;
                if (candidateGap < bestGap
                    || (nearlyEqual(candidateGap, bestGap) && candidateUnit.treatedStructure.ba < bestUnit.treatedStructure.ba)) {
                    bestGap = candidateGap;
                    bestUnit = candidateUnit;
                }

                anchorUnit = candidateUnit;
                anchorBa = candidateBa;
                lastCutCount = candidateCutCount;

                if (oneTreeBreakpoint) {
                    stepBa *= 0.5;
                }
                continue;
            }

            stepBa *= 0.5;
        }

        unit = bestUnit;
    }

    void appendStructures(
        std::ofstream& stream,
        std::string& setting,
        std::string& prescription,
        std::string& type,
        double& presc_targ,
        rxtools::StructureSummary& current, 
        rxtools::StructureSummary& target,
        rxtools::StructureSummary& treated,
        rxtools::treatmentResult result) {
            stream << setting << "," << prescription << "," << type << "," << presc_targ << ",";
            stream << current.ba  << "," << current.mcs << "," << current.tph << "," << current.cc << ",";
            stream << target.ba  << "," << target.mcs << "," << target.tph << "," << target.cc << ",";
            stream << treated.ba  << "," << treated.mcs << "," << treated.tph << "," << treated.cc << ",";
            if(result == rxtools::treatmentResult::cuttingFailure) {
                stream << "cutting_failure";
            } else if (result == rxtools::treatmentResult::diameterFailure) {
                stream << "diameter_failure";
            } else {
                stream << "success";
            }
            stream << "\n";
        }

    void printUsage() {
        std::cout
            << "Usage:\n"
            << "  rxgaming_projectarea_smoke"
            << " <proj-data-dir>"
            << " <unit-shapefile>"
            << " <mcs-prop-csv>"
            << " <fia-dir>"
            << " <lidar-dir-or-taos.gpkg>"
            << " <unit-name-field>"
            << " <threads>"
            << " [project-name]"
            << " [ref-data-csv]"
            << " [save-path]\n\n"
            << "Example:\n"
            << "  rxgaming_projectarea_smoke resources resources/units.shp resources/mcs_prop.csv"
            << " resources/fia data/lidar UNIT_NAME 1 DemoProject\n\n"
            << "For a TAO GeoPackage, configure TaoGpkgInputs in this source first.\n"
            << "The FIA argument is unused in that mode; pass - as a placeholder.\n";
    }

    bool isHelpArg(std::string_view arg) {
        return arg == "--help" || arg == "-h";
    }

    ProjectSettings parseArgs(int argc, char** argv) {
        if (argc >= 2 && isHelpArg(argv[1])) {
            printUsage();
            std::exit(0);
        }

        if (argc < 8) {
            printUsage();
            throw std::runtime_error("Not enough arguments provided.");
        }

        ProjectSettings settings{};
        settings.name = argc >= 9 ? argv[8] : "rxgaming_projectarea_smoke";
        settings.unitPolyPath = argv[2];
        settings.refDataPath = argc >= 10 ? argv[9] : "";
        settings.mcsPropPath = argv[3];
        settings.fiaPath = argv[4];
        settings.lidarPath = argv[5];
        settings.unitName = argv[6];
        settings.savePath = argc >= 11 ? argv[10] : "";
        settings.nThread = std::stoi(argv[7]);
        return settings;
    }

    void validatePath(const fs::path& path, const char* label, bool expectDirectory) {
        if (!fs::exists(path)) {
            throw std::runtime_error(std::string(label) + " does not exist: " + path.string());
        }
        if (expectDirectory && !fs::is_directory(path)) {
            throw std::runtime_error(std::string(label) + " is not a directory: " + path.string());
        }
        if (!expectDirectory && fs::is_directory(path)) {
            throw std::runtime_error(std::string(label) + " is unexpectedly a directory: " + path.string());
        }
    }

    struct TaoGpkgInputs {
        // TODO: Set these paths for the standalone dataset. No processed folder is needed.
        // All three rasters must share a grid and a projected CRS in metres.
        // The mask's valid cells define surveyed area (including gaps between crowns).
        // Basin IDs must uniquely identify crowns; 1 is reserved for background.
        std::string maskPath = "D:/backbone/backboneNorth_Norcal_unit_4/backboneNorth_Norcal_unit_4/mask.tif";
        std::string chmPath = "D:/backbone/backboneNorth_Norcal_unit_4/backboneNorth_Norcal_unit_4/chm.tif";
        std::string basinPath = "D:/backbone/backboneNorth_Norcal_unit_4/backboneNorth_Norcal_unit_4/basin.tif";
        std::string dbhField = "dbh"; // TODO: Match the GeoPackage attribute name.
        double dbhToCm = 1.0;        // TODO: Use 2.54 if the DBH field is in inches.
        double chmHeightToM = 1.0;   // TODO: Use 0.3048 if CHM heights are in feet.
    };

    std::vector<RxGamingRxUnit> loadUnitsFromTaoGpkg(
        const ProjectSettings& settings, const std::string& gpkgPath, const TaoGpkgInputs& inputs)
    {
        if (inputs.maskPath.empty() || inputs.chmPath.empty() || inputs.basinPath.empty()) {
            throw std::runtime_error(
                "Fill in TaoGpkgInputs maskPath, chmPath and basinPath in projectarea_smoke.cpp. "
                "Tree points and DBH alone do not supply the raster data required by RxGamingRxUnit.");
        }
        validatePath(gpkgPath, "TAO GeoPackage", false);
        validatePath(inputs.maskPath, "TAO mask", false);
        validatePath(inputs.chmPath, "TAO CHM", false);
        validatePath(inputs.basinPath, "TAO basin raster", false);
        if (!std::isfinite(inputs.dbhToCm) || inputs.dbhToCm <= 0
            || !std::isfinite(inputs.chmHeightToM) || inputs.chmHeightToM <= 0) {
            throw std::runtime_error("TAO unit conversion factors must be finite and positive.");
        }

        auto mask = lapis::Raster<lapis::cell_t>(inputs.maskPath);
        auto chm = lapis::Raster<double>(inputs.chmPath);
        auto basin = lapis::Raster<int>(inputs.basinPath);
        const auto xyUnits = mask.crs().getXYLinearUnits();
        if (!mask.crs().isProjected() || !xyUnits
            || !nearlyEqual(xyUnits->convertOneFromThis(1, lapis::linearUnitPresets::meter), 1.0)) {
            throw std::runtime_error("Standalone TAO rasters must use a projected CRS in metres.");
        }

        // VectorDataset reads layer 0. TODO: Put the tree point layer first if the GPKG has multiple layers.
        auto points = lapis::VectorDataset<lapis::Point>(gpkgPath);
        if (points.crs().isEmpty()) {
            throw std::runtime_error("TAO GeoPackage needs a defined CRS.");
        }
        const auto& fields = points.getAllFieldNames();
        if (std::find(fields.begin(), fields.end(), inputs.dbhField) == fields.end()) {
            throw std::runtime_error("Missing TAO DBH field: " + inputs.dbhField);
        }
        points.projectInPlace(mask.crs());
        rxtools::TaoList taos(mask.crs());
        for (size_t i = 0; i < points.nFeature(); ++i) {
            const auto point = points.getFeature(i);
            const lapis::CoordXY xy{point.getGeometry().x(), point.getGeometry().y()};
            if (!mask.contains(xy.x, xy.y) || !mask.atXY(xy.x, xy.y).has_value()) {
                continue;
            }
            const double dbh = point.getNumericField<double>(inputs.dbhField) * inputs.dbhToCm;
            const int basinId = basin.atXY(xy.x, xy.y).value();
            const double height = chm.atXY(xy.x, xy.y).value();
            /*if (!std::isfinite(dbh) || dbh <= 0 || basinId <= 1 || height <= 0) {
                throw std::runtime_error("Invalid DBH, crown basin or height at TAO point index " + std::to_string(i) +
                                         " dbh: " +   std::to_string(dbh) + " basinId: " + std::to_string(basinId) + " height: " + std::to_string(height));
            }*/

            const double inputArea = point.getNumericField<double>("area");
            const double area = std::isnan(inputArea) ? 0.001 : inputArea;            // Approximate crown radius from its raster area. Replace if measured radii are available.
            const double radius = std::isnan(inputArea) ? 0.001 : 3;
            taos.addTao(xy, height, radius, area, dbh);
        }
        if (taos.size() == 0) {
            throw std::runtime_error("No TAO points overlap the supplied mask.");
        }

        auto polygons = lapis::VectorDataset<lapis::MultiPolygon>(settings.unitPolyPath);
        if (polygons.crs().isEmpty()) {
            throw std::runtime_error("Unit polygons need a defined CRS.");
        }
        polygons.projectInPlace(mask.crs());
        if (settings.nThread < 1) {
            throw std::runtime_error("Thread count must be positive.");
        }
        if (polygons.nFeature() > static_cast<size_t>(std::numeric_limits<int>::max())) {
            throw std::runtime_error("Too many unit polygons for the parallel loader.");
        }
        //const int totalUnits = static_cast<int>(polygons.nFeature());
        const int totalUnits = 218;
        // Each iteration owns one slot; collect results in polygon order after the barrier.
        std::vector<std::optional<RxGamingRxUnit>> unitsByIndex(totalUnits);
        std::vector<std::exception_ptr> unitErrors(totalUnits);
        #pragma omp parallel for num_threads(settings.nThread) schedule(dynamic, 1)
        for (int i = 0; i < totalUnits; ++i) {
            try {
                #pragma omp critical(tao_gpkg_progress)
                {
                    std::cout << i << "/" << totalUnits << "\n";
                }
                const auto polygon = polygons.getFeature(i);
                if (!mask.dataOverlapsMultiPolygon(polygon.getGeometry())) {
                    continue;
                }
                auto unitMask = lapis::cropRaster(mask, polygon.getGeometry().boundingBox(), lapis::SnapType::out);
                unitMask.maskByMultiPolygon(polygon.getGeometry());
                unitMask = lapis::trimRaster(unitMask);

                auto tmp = basin;
                for (lapis::cell_t cell = 0; cell < basin.ncell(); ++cell) {
                    auto x = basin.xFromCellUnsafe(cell);
                    auto y = basin.yFromCellUnsafe(cell);
                    if(((lapis::Extent)unitMask).contains(x,y)) {
                        if (!mask.atXY(basin.xFromCellUnsafe(cell),basin.yFromCellUnsafe(cell)).has_value()) {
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
                auto unitChm = chm;
                unitChm.mask(tmp);
                auto unitBasin = basin;
                unitBasin.mask(tmp);

                unitChm = lapis::trimRaster(unitChm);
                unitBasin = lapis::trimRaster(unitBasin);

                unitBasin = lapis::cropRaster(unitBasin, unitChm, lapis::SnapType::out);
                unitBasin = lapis::extendRaster(unitBasin, unitChm, lapis::SnapType::in);

                // RxUnit filters the shared TAO list using this unit's mask.
                unitsByIndex[i].emplace(polygon.getStringField(settings.unitName), unitMask, unitChm, unitBasin, taos);
            }
            catch (...) {
                // Exceptions must not escape an OpenMP worker; rethrow on the calling thread.
                unitErrors[i] = std::current_exception();
            }
        }
        std::vector<RxGamingRxUnit> units;
        units.reserve(totalUnits);
        for (int i = 0; i < totalUnits; ++i) {
            if (unitErrors[i]) {
                std::rethrow_exception(unitErrors[i]);
            }
            if (unitsByIndex[i]) {
                units.emplace_back(std::move(*unitsByIndex[i]));
            }
        }
        if (units.empty()) {
            throw std::runtime_error("No unit polygons overlap the supplied TAO mask.");
        }
        return units;
    }

    void printSettings(const ProjectSettings& settings, const fs::path& projDataDir) {
        std::cout << "ProjectArea smoke test configuration:\n";
        std::cout << "  PROJ data dir: " << projDataDir << "\n";
        std::cout << "  Project name: " << settings.name << "\n";
        std::cout << "  Unit shapefile: " << settings.unitPolyPath << "\n";
        std::cout << "  Reference data: " << (settings.refDataPath.empty() ? "<none>" : settings.refDataPath) << "\n";
        std::cout << "  MCS prop CSV: " << settings.mcsPropPath << "\n";
        std::cout << "  FIA dir: " << settings.fiaPath << "\n";
        std::cout << "  Lidar source: " << settings.lidarPath << "\n";
        std::cout << "  Unit field: " << settings.unitName << "\n";
        std::cout << "  Threads: " << settings.nThread << "\n";
        std::cout << std::flush;
    }
}

int main(int argc, char** argv) {
    try {
        auto settings = parseArgs(argc, argv);
        const fs::path projDataDir = fs::path(argv[1]);

        validatePath(projDataDir, "PROJ data directory", true);
        validatePath(projDataDir / "proj.db", "PROJ database", false);
        validatePath(settings.unitPolyPath, "Unit polygon shapefile", false);
        validatePath(settings.mcsPropPath, "MCS prop CSV", false);
        auto lidarExtension = fs::path(settings.lidarPath).extension().string();
        std::transform(lidarExtension.begin(), lidarExtension.end(), lidarExtension.begin(),
            [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        const bool useTaoGpkg = lidarExtension == ".gpkg";
        if (!useTaoGpkg) {
            validatePath(settings.fiaPath, "FIA directory", true);
        }
        validatePath(settings.lidarPath, "Lidar source", !useTaoGpkg);

        printSettings(settings, projDataDir);
        auto projDataDirArg = projDataDir.string();
        if (!projDataDirArg.empty() && projDataDirArg.back() != fs::path::preferred_separator) {
            projDataDirArg.push_back(static_cast<char>(fs::path::preferred_separator));
        }
        rxgaming::set_proj_db_path(projDataDirArg);

        std::cout << "Constructing RxGamingProjectArea...\n" << std::flush;
        rxgaming::ProgressCallback progressCallback = [](const rxgaming::ProgressEvent& event) {
            printProgressEvent(event);
        };
        // TODO: Fill in the standalone raster paths and field/unit settings above.
        const TaoGpkgInputs gpkgInputs{};
        auto projectArea = useTaoGpkg
            ? rxgaming::RxGamingProjectArea(loadUnitsFromTaoGpkg(settings, settings.lidarPath, gpkgInputs))
            : rxgaming::RxGamingProjectArea(settings, progressCallback);
        std::cout << "Construction complete.\n";
        std::cout << "Units loaded: " << projectArea.rxUnits.size() << "\n";

        auto projectpoly = lapis::VectorDataset<lapis::MultiPolygon>(settings.unitPolyPath);
        auto treater = rxgaming::TreatmentEngine();

        fs::path base = "F:/backbone_outputs";
        if(fs::exists(base)) {
            fs::remove_all(base) ;
        }
        fs::create_directory(base);

        std::ofstream outTable(base/"table.csv");
        outTable << "DA_SETTING" << "," << "prescription" << "," << "type" << "," << "prescription_target" << ",";
        outTable << "current_ba"  << "," << "current_mcs" << "," << "current_tph" << "," << "current_cc" << ",";
        outTable << "target_ba"  << "," << "target_mcs" << "," << "target_tph" << "," << "target_cc" << ",";
        outTable << "treated_ba"  << "," << "treated_mcs" << "," << "treated_tph" << "," << "treated_cc" << ",";
        outTable << "treatment_result"<< "\n";
        
        std::unordered_map<std::string, int> featureIndexByName;
        for (int featureIndex = 0; featureIndex < projectpoly.nFeature(); ++featureIndex) {
            featureIndexByName.emplace(projectpoly.getStringField(featureIndex, settings.unitName), featureIndex);
        }

        for (size_t i = 0; i < projectArea.rxUnits.size(); ++i) {
            std::cout << i << "\n";
            auto& unit = projectArea.rxUnits[i];
            auto featureMatch = featureIndexByName.find(unit.name);
            if (featureMatch == featureIndexByName.end()) {
                std::cout << "Skipping unit with no matching polygon record: " << unit.name << "\n";
                continue;
            }

            const int featureIndex = featureMatch->second;
            auto name = projectpoly.getStringField(featureIndex, "name");
            auto type = projectpoly.getStringField(featureIndex, "type");
            auto target = projectpoly.getRealField(featureIndex, "target");
            auto setting = projectpoly.getStringField(featureIndex, "DA_SETTING");
            std::cout << "Processing unit name=" << name
                << ", type=" << type
                << ", setting=" << setting
                << ", target=" << target << "\n";

            if(!fs::exists(base / setting)) {
                fs::create_directory(base / setting);
            }

            unit.dbhMin = 0;
            unit.dbhMax = 76.2;

            if(type == "sdi") {
                double qmd = unit.currentStructure.ba / unit.currentStructure.tph;
                qmd = qmd / 0.00007854;
                qmd = std::sqrt(qmd);

                target = target * 2.47;

                unit.targetStructure.tph = target / std::pow(qmd / 25.4, 1.605);
                unit.targetStructure.ba = unit.targetStructure.tph * 0.00007854 * std::pow(qmd, 2);
                if(name == "E1" || name == "E2" || name == "A" || name == "B") {
                    unit.dbhMax = 60.706;
                }
                treater.do_treatment(unit, unit.dbhMin, unit.dbhMax);
            } else if(type == "cover") {
                optimizeCoverTreatment(unit, target, treater);
            }

            //unit.write_chm_raster((base/setting/(setting+"_chm.tif")).string(), false);
            //unit.write_chm_raster((base/setting/(setting+"_treated_chm.tif")).string(), true);

            unit.taos.writeShapefile(base/setting/(setting+"_taos.shp"));
            unit.treatedTaos.writeShapefile(base/setting/(setting+"_treated_taos.shp"));
            appendStructures(outTable, setting, name, type, target, unit.currentStructure, unit.targetStructure, unit.treatedStructure, unit.result);
        }
        outTable.close();
    }
    catch (const std::exception& e) {
        std::cerr << "rxgaming_projectarea_smoke failed: " << e.what() << "\n";
        return 1;
    }
    catch (...) {
        std::cerr << "rxgaming_projectarea_smoke failed with an unknown exception.\n";
        return 1;
    }
}
