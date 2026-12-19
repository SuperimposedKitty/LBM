#pragma once

#include <array>
#include <cstddef>

namespace lbm {

struct PhaseMonitor {
    std::array<double, 3> momentum{};
    double max_alpha_a = 0.0;
    std::size_t core_cells = 0;       // alpha.A > 0.5
    std::size_t mixed_cells = 0;      // 0.1 < alpha.A < 0.9
    std::size_t interface_links = 0;  // 跨过 0.5 等值面的轴向格链数
    std::size_t negative_populations = 0;
    std::size_t limited_cells = 0; // 最近一次碰撞中触发保正限制的格点

    // 沿格轴统计的等效厚度，非几何法向厚度；无界面时须同时查看核心格数。
    double thickness() const {
        return interface_links ? static_cast<double>(mixed_cells) / interface_links : 0.0;
    }
};

} // namespace lbm
