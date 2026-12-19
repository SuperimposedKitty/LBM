#pragma once

#include "lbm/single_phase.hpp"

namespace lbm {

// 两相界面模型与 BGK/MRT 碰撞方式相互独立。
enum class TwoPhaseModel { ShanChen, ColorGradient };

} // namespace lbm
