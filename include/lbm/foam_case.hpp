#pragma once

#include "lbm/openfoam.hpp"
#include "lbm/convergence.hpp"
#include "lbm/pressure_probes.hpp"
#include "lbm/solver.hpp"
#include "lbm/solver3d.hpp"
#include "lbm/two_phase_solver.hpp"
#include "lbm/two_phase_solver3d.hpp"

namespace lbm {

// 文件顺序和格点顺序显式映射，不能假定 blockMesh 的单元编号。
struct FoamCase {
    FoamSnapshot initial;
    std::vector<std::size_t> cell_order;
    SolverConfig single;
    Solver3DConfig single3d;
    TwoPhaseConfig two;
    TwoPhaseConfig3D two3d;
    int steps = 100;
    int write_interval = 10;
    double inlet_velocity = 0.0;
    double reference_length = 0.0;
    double max_mach = 0.15;
    double density_warning = 0.01;
    bool parabolic_inlet = false;
    double inlet_ramp_steps = 0.0;
    ConvergenceConfig convergence{};
    std::vector<std::array<double, 3>> pressure_probes;
    double reference_area = 0.0; // 三维力系数参考面积（格子单位）；0 沿用 L^2
    int force_start = -1; // 非负时从该步开始逐步采样升阻力
    int channel_start = -1; // 非负时逐步采样周期平板通道
};

struct FoamRunSummary {
    int steps = 0;
    bool converged = false;
    double velocity_change = 0, density_change = 0, force_range = 0;
    double drag = 0, lift = 0, maximum_mach = 0;
    std::vector<double> pressures; // 初始或最后实际计算步的探针压力，SI 为 Pa。
    double pressure_min = 0, pressure_max = 0;
    double inlet_pressure_second_difference = 0; // 入口切向三点压力二阶差分最大值，不除以格距平方。
    std::size_t inlet_pressure_stencils = 0; // 0 表示没有可用入口三点组，不能据此声称没有振荡。
    double drag_mean=0, lift_rms=0, strouhal=0;
};

FoamCase read_foam_case(const std::filesystem::path &path);
void block_mesh_case(const std::filesystem::path &path);
void check_surface_case(const std::filesystem::path& path);
void check_surface_file(const std::filesystem::path& path);
void voxel_mesh_case(const std::filesystem::path& path);
void check_mesh_case(const std::filesystem::path& path);
void set_fields_case(const std::filesystem::path &path);
void solve_foam_case(const std::filesystem::path &path);
FoamRunSummary run_foam_case(const FoamCase& simulation, const char* output_case);
void refine_foam_case(const std::filesystem::path& source,
                      const std::filesystem::path& target, int factor);

} // namespace lbm
