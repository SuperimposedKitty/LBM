#pragma once

#include "lbm/grid.hpp"
#include "lbm/grid3d.hpp"
#include "lbm/single_phase.hpp"

namespace lbm::detail {

// 明确区分全周期更新和带固体/进出口的掩膜更新。
void eddy_viscosity(std::vector<double>& nu, const Grid& grid, const SinglePhaseOptions& flow,
                    const std::vector<WallNode>& walls, double tau, bool periodic,
                    int threads,LesWorkspace& workspace);
void eddy_viscosity(std::vector<double>& nu, const Grid3D& grid, const SinglePhaseOptions& flow,
                    const std::vector<WallNode>& walls, double tau, bool periodic,
                    int threads,LesWorkspace& workspace);
} // namespace lbm::detail
