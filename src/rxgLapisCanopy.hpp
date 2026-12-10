#pragma once

// MaxPoint, SmoothAndFill, HighPoints, and WatershedSegment adapted from
// https://github.com/jontkane/Lapis at a5c05677e73f62deaf0a18d5e474d09476551b8f.
// Copyright (c) 2022 University of Washington. Developed in the Precision Forestry Cooperative by Jonathan Kane
//
// Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
//
// Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
//
// Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.
//
// Neither the name of the University of Washington nor the names of its contributors may be used to endorse or promote products derived from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE UNIVERSITY OF WASHINGTON AND CONTRIBUTORS “AS IS” AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE UNIVERSITY OF WASHINGTON AND CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES, LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

#include "RasterAlgos.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <queue>
#include <vector>

namespace rxgaming::lapis_canopy {
    inline constexpr double footprintRadiusMetres = 0.20;
    inline constexpr double minimumReturnHeight = -8;
    inline constexpr double maximumReturnHeight = 100;
    inline constexpr double canopyCutoff = 2;
    inline constexpr int backgroundBasin = 1;

    class MaxPoint {
    public:
        explicit MaxPoint(const lapis::Alignment& alignment)
            : maxima(alignment), radius(alignment.crs().getXYLinearUnits()->convertOneFromSI(footprintRadiusMetres)),
              diagonal(radius / std::sqrt(2.0)) {}

        void add(double x, double y, double z) {
            constexpr double epsilon = -0.000001;
            add_sample(x, y, z);
            add_sample(x + radius, y, z + epsilon);
            add_sample(x - radius, y, z + epsilon);
            add_sample(x, y + radius, z + epsilon);
            add_sample(x, y - radius, z + epsilon);
            add_sample(x + diagonal, y + diagonal, z + 2 * epsilon);
            add_sample(x + diagonal, y - diagonal, z + 2 * epsilon);
            add_sample(x - diagonal, y + diagonal, z + 2 * epsilon);
            add_sample(x - diagonal, y - diagonal, z + 2 * epsilon);
        }

        lapis::Raster<double> maxima;

    private:
        void add_sample(double x, double y, double z) {
            // The alignment includes the pulse footprint. Guard against roundoff on its outer edge.
            if (!maxima.contains(x, y)) {
                return;
            }
            auto cell = maxima[maxima.cellFromXYUnsafe(x, y)];
            if (!cell.has_value() || z > cell.value()) {
                cell = z;
            }
        }

        double radius;
        double diagonal;
    };

    struct Offset {
        lapis::rowcol_t row;
        lapis::rowcol_t col;
    };

    inline bool inside(const lapis::Alignment& grid, lapis::rowcol_t row, lapis::rowcol_t col) {
        return row >= 0 && row < grid.nrow() && col >= 0 && col < grid.ncol();
    }

    inline void fill_hole(const lapis::Raster<double>& maxima, lapis::Raster<double>& canopy, lapis::cell_t cell) {
        constexpr std::array<Offset, 8> directions{{{0, 1}, {0, -1}, {1, 0}, {-1, 0},
            {1, 1}, {1, -1}, {-1, 1}, {-1, -1}}};
        // Lapis uses five cardinal cells and three diagonal cells for a metric grid.
        const auto row = maxima.rowFromCellUnsafe(cell);
        const auto col = maxima.colFromCellUnsafe(cell);
        double numerator = 0;
        double weights = 0;
        int misses = 0;
        for (size_t i = 0; i < directions.size(); ++i) {
            const auto [rowStep, colStep] = directions[i];
            const bool isDiagonal = i >= 4;
            bool found = false;
            for (lapis::rowcol_t step = 1; step <= (isDiagonal ? 3 : 5); ++step) {
                const auto sampleRow = row + step * rowStep;
                const auto sampleCol = col + step * colStep;
                if (!inside(maxima, sampleRow, sampleCol)) {
                    found = true; // The raster edge counts toward directional coverage.
                    break;
                }
                const auto sample = maxima.atRCUnsafe(sampleRow, sampleCol);
                if (sample.has_value()) {
                    const double weight = 1 / (step * (isDiagonal ? std::sqrt(2.0) : 1.0));
                    numerator += weight * sample.value();
                    weights += weight;
                    found = true;
                    break;
                }
            }
            if (!found && ++misses > 2) {
                return;
            }
        }
        if (weights > 0) {
            canopy[cell] = numerator / weights;
        }
    }

    inline lapis::Raster<double> smooth_and_fill(lapis::Raster<double> maxima,
        const std::function<void()>& checkpoint) {
        lapis::Raster<double> canopy(static_cast<const lapis::Alignment&>(maxima));
        const auto distance = maxima.xres();
        for (lapis::cell_t cell = 0; cell < maxima.ncell(); ++cell) {
            if (checkpoint && cell % 2048 == 0) {
                checkpoint();
            }
            if (maxima[cell].has_value()) {
                const auto window = lapis::bufferExtent(maxima.extentFromCell(cell), distance);
                const lapis::CropView<double> neighbors(&maxima, window, lapis::SnapType::near);
                canopy[cell] = lapis::viewMean<double, double>(neighbors);
            }
            else {
                fill_hole(maxima, canopy, cell);
            }
        }
        return canopy;
    }

    inline std::vector<lapis::cell_t> high_points(const lapis::Raster<double>& canopy,
        const std::function<void()>& checkpoint) {
        constexpr std::array<Offset, 8> neighbors{{{1, 0}, {0, 1}, {1, 1}, {-1, 1},
            {-1, 0}, {0, -1}, {-1, -1}, {1, -1}}};
        std::vector<lapis::cell_t> seeds;
        for (lapis::cell_t cell = 0; cell < canopy.ncell(); ++cell) {
            if (checkpoint && cell % 2048 == 0) {
                checkpoint();
            }
            const auto height = canopy[cell];
            if (!height.has_value() || height.value() < canopyCutoff) {
                continue;
            }
            const auto row = canopy.rowFromCellUnsafe(cell);
            const auto col = canopy.colFromCellUnsafe(cell);
            bool isPeak = true;
            for (size_t i = 0; i < neighbors.size(); ++i) {
                const auto neighborRow = row + neighbors[i].row;
                const auto neighborCol = col + neighbors[i].col;
                if (!inside(canopy, neighborRow, neighborCol)) {
                    continue;
                }
                const auto neighbor = canopy.atRCUnsafe(neighborRow, neighborCol);
                if (neighbor.has_value() && (neighbor.value() > height.value()
                    || (i >= 4 && neighbor.value() == height.value()))) {
                    isPeak = false;
                    break;
                }
            }
            if (isPeak) {
                seeds.push_back(cell);
            }
        }
        return seeds;
    }

    inline lapis::Raster<int> watershed(const lapis::Raster<double>& canopy,
        const std::vector<lapis::cell_t>& seeds, const std::function<void()>& checkpoint) {
        constexpr std::array<Offset, 8> neighbors{{{1, 0}, {-1, 0}, {0, 1}, {0, -1},
            {1, 1}, {-1, -1}, {1, -1}, {-1, 1}}};
        constexpr double binSize = 0.01;
        const auto binCount = static_cast<size_t>(std::ceil((maximumReturnHeight - canopyCutoff) / binSize));
        std::vector<std::queue<lapis::cell_t>> queues(binCount);
        lapis::Raster<int> labels(static_cast<const lapis::Alignment&>(canopy));
        size_t currentBin = 0;
        const auto push = [&](lapis::cell_t cell) {
            const auto height = canopy[cell].value();
            const auto bin = static_cast<size_t>(std::max(0.0, maximumReturnHeight - height) / binSize);
            queues[std::clamp(bin, currentBin, queues.size() - 1)].push(cell);
        };
        for (size_t i = 0; i < seeds.size(); ++i) {
            labels[seeds[i]] = static_cast<int>(i) + backgroundBasin + 1;
            push(seeds[i]);
        }
        size_t visited = 0;
        for (; currentBin < queues.size(); ++currentBin) {
            auto& queue = queues[currentBin];
            while (!queue.empty()) {
                if (checkpoint && visited++ % 2048 == 0) {
                    checkpoint();
                }
                const auto cell = queue.front();
                queue.pop();
                const auto row = canopy.rowFromCellUnsafe(cell);
                const auto col = canopy.colFromCellUnsafe(cell);
                for (const auto [rowStep, colStep] : neighbors) {
                    if (!inside(canopy, row + rowStep, col + colStep)) {
                        continue;
                    }
                    const auto next = canopy.cellFromRowColUnsafe(row + rowStep, col + colStep);
                    const auto height = canopy[next];
                    if (height.has_value() && height.value() >= canopyCutoff && !labels[next].has_value()) {
                        labels[next] = labels[cell].value();
                        push(next);
                    }
                }
            }
        }
        return labels;
    }
}
