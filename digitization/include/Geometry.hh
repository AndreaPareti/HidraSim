// Load detector dimensions and the tower map from simulation metadata.
// Check module IDs and build the lookup used to locate each fibre on the sensor plane.

#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
#include <nlohmann/json.hpp>
namespace hidra::pipeline {
using Json = nlohmann::json;
inline void Require(bool condition, const std::string& message) {
    if (!condition)
        throw std::runtime_error(message);
}
struct Geometry {
    int nx{}, ny{}, columns{}, rows{}, active{};
    double radius{}, packing{}, length{};
    bool rotated{false};
    std::vector<int> map, sipm;
    std::vector<int> moduleColumn, moduleRow;
    bool IsSiPM(int tower) const;
    std::pair<double, double> Position(int tower, int fibre, bool cher) const;
    static Geometry Load(const Json& metadata) {
        const auto& j = metadata.contains("geometry") ? metadata.at("geometry") : metadata;
        Geometry g;
        g.nx = j.at("n_modules_x");
        g.ny = j.at("n_modules_y");
        g.columns = j.at("fibers_columns");
        g.rows = j.at("fibers_rows");
        g.radius = j.at("tube_radius_mm");
        g.packing = j.at("packing_factor");
        g.length = j.at("module_length_mm");
        g.rotated = j.at("rotated_modules");
        g.map = j.at("module_map").get<std::vector<int>>();
        g.sipm = j.at("sipm_modules").get<std::vector<int>>();
        g.active = j.at("active_modules");
        Require(g.nx > 0 && g.ny > 0 && g.active > 0 && g.columns > 0 && g.rows > 0 && g.rows % 2 == 0 &&
                    std::isfinite(g.radius) && g.radius > 0 && std::isfinite(g.packing) && g.packing > 0 &&
                    std::isfinite(g.length) && g.length > 0 && g.map.size() == std::size_t(g.nx) * g.ny &&
                    g.columns <= std::numeric_limits<int>::max() / g.rows &&
                    std::size_t(g.active) <= g.map.size(),
                "invalid geometry dimensions");
        std::vector<int> seen(g.active, 0);
        for (int id : g.map) {
            Require(id >= -1 && id < g.active, "invalid geometry module ID");
            if (id >= 0)
                ++seen[id];
        }
        Require(std::all_of(seen.begin(), seen.end(), [](int n) { return n == 1; }),
                "geometry module map must contain each active ID once");
        std::vector<int> sorted = g.sipm;
        std::sort(sorted.begin(), sorted.end());
        Require(std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end(), "duplicate SiPM module");
        for (int id : g.sipm)
            Require(id >= 0 && id < g.active, "invalid SiPM module");
        g.moduleColumn.resize(g.active);
        g.moduleRow.resize(g.active);
        for (std::size_t slot = 0; slot < g.map.size(); ++slot) {
            const int tower = g.map[slot];
            if (tower < 0)
                continue;
            g.moduleColumn[tower] = slot % g.nx;
            g.moduleRow[tower] = slot / g.nx;
        }
        return g;
    }
};
} // namespace hidra::pipeline
