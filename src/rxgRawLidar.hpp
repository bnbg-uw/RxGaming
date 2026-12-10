#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "LasExtent.hpp"
#include "rxgProjectArea.hpp"
#include "models.hpp"

namespace rxgaming {
    struct LidarSource {
        std::unique_ptr<processedfolder::ProcessedFolder> processed;
        std::vector<std::string> pointFiles;
    };

    LidarSource resolve_lidar_source(const std::string& path);
    std::pair<std::string, std::string> inspect_lidar_source(const std::string& path, bool checkVerticalUnits);

    struct RawLidarTile {
        std::string path;
        lapis::LasExtent extent;
        lapis::LinearUnit elevationUnit;
    };

    std::vector<RawLidarTile> read_lidar_tiles(const std::vector<std::string>& paths, const std::string& fallbackUnit);
    void validate_raw_lidar_project_folder(const std::string& path);

    std::vector<RxGamingRxUnit> build_raw_lidar_units(
        const ProjectSettings& settings,
        const std::vector<RawLidarTile>& tiles,
        const lapis::VectorDataset<lapis::MultiPolygon>& units,
        const rxtools::allometry::DbhModel& dbhModel,
        const ProgressCallback& progress,
        const std::function<void()>& checkpoint);
}
