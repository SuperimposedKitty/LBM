#pragma once

#include "lbm/parallel.hpp"

#ifdef LBM_AVX2
#include "lbm/solver.hpp"
#include "lbm/solver3d.hpp"
#include "lbm/two_phase_solver.hpp"
#include "lbm/two_phase_solver3d.hpp"
#include "color_gradient.hpp"

namespace lbm::detail {

// 不跨行、不跨障碍。遇到固体后从下一个流体位置重新组块，不要求首地址对齐。
inline bool fluid_block(const std::uint8_t* solid) {
    return !(solid[0] | solid[1] | solid[2] | solid[3]);
}

void collide_four(Grid& g,const SolverConfig& c,const double* nu,int x,int y,StreamMode mode,double lid_velocity);
void collide_four(Grid3D& g,const Solver3DConfig& c,const double* nu,int x,int y,int z,StreamMode mode,double lid_velocity);

// fa 和 fb 指向本行连续四格，返回其中触发限幅的格点数。
std::size_t collide_four(const TwoPhaseConfig& c,const ColorGrid& colors,int x,int y,
                         const PhaseCell* cells,double* fa,double* fb);
std::size_t collide_four(const TwoPhaseConfig3D& c,const ColorGrid& colors,int x,int y,int z,
                         const PhaseCell* cells,double* fa,double* fb);

} // namespace lbm::detail
#endif
