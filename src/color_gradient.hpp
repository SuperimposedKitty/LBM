#pragma once

#include "lbm/geometry_mask.hpp"
#include "lbm/two_phase_model.hpp"
#include "two_phase_common.hpp"

#include <type_traits>

namespace lbm::detail {

template<class Config>
void validate_phase_model(const Config& c) {
    if (c.collision_model!=CollisionModel::MRT && c.collision_model!=CollisionModel::BGK)
        throw std::invalid_argument("Two-phase solvers require MRT or BGK collision.");
    if (c.open_boundary == OpenBoundaryModel::VelocityPressure &&
        (c.phase_model != TwoPhaseModel::ColorGradient ||
         !(c.outlet_density > 0) || !std::isfinite(c.outlet_density)))
        throw std::invalid_argument("Two-phase velocityPressure requires colorGradient and positive outlet density.");
    if (c.phase_model == TwoPhaseModel::ShanChen) return;
    if (c.phase_model != TwoPhaseModel::ColorGradient)
        throw std::invalid_argument("Unknown two-phase model.");
    if (!std::isfinite(c.surface_tension) || c.surface_tension < 0)
        throw std::invalid_argument("Color-gradient surfaceTension must be finite and nonnegative.");
    if (!(c.contact_angle_degrees > 0 && c.contact_angle_degrees < 180))
        throw std::invalid_argument("Color-gradient contactAngle must be in (0,180).");
    if (!(c.recoloring_strength >= 0 && c.recoloring_strength <= 1))
        throw std::invalid_argument("Color-gradient recoloring must be in [0,1].");
}

// 重构的是混合分布，已含半步力修正。入口指定组分比，出口沿用内侧新时间层的组分比。
void color_boundary(const Lattice3DDescriptor& l, std::vector<double>& fa,
                    std::vector<double>& fb, std::size_t base,
                    bool inlet, double inlet_alpha, double outlet_density,
                    const PhaseVector& force, const PhaseVector& velocity);

// 在一个时间层中只读取宏观组分场，直接覆盖碰撞后的分布，不随格点遍历顺序变化。
struct ColorGrid {
    int nx, ny, nz;
    const std::vector<double>& a;
    const std::vector<double>& b;
    const std::vector<std::uint8_t>& solid;
    const std::vector<GeometryCell>& boundary;
    bool open;
    double angle;

    PhaseVector gradient(const Lattice3DDescriptor& l, int x, int y, int z) const;
};

// 二阶矩扰动的体积部分与偏应力部分分别按各自松弛率注入。
void perturb_color(const Lattice3DDescriptor& l, double* total, const PhaseVector& normal,
                   double tension_delta, double shear_rate, double bulk_rate);

// 单格与向量碰撞共用表面张力扰动、纯相保护和非负拆分。
template<class Config>
bool finish_color(const Config& c, const Lattice3DDescriptor& l, const PhaseCell& cell,
                  const PhaseVector& gradient, double* total, double* fa, double* fb) {
    const double alpha = cell.a / (cell.a + cell.b);
    const double tau = alpha * c.tau_a + (1 - alpha) * c.tau_b;
    const double norm = std::sqrt(gradient[0]*gradient[0] + gradient[1]*gradient[1] +
                                  gradient[2]*gradient[2]);
    PhaseVector n{};
    if (norm > 1.e-12) {
        for (int k = 0; k < 3; ++k) n[k] = gradient[k] / norm;
        const double bulk = c.collision_model == CollisionModel::MRT ? c.mrt.bulk : 1 / tau;
        perturb_color(l, total, n, 0.5 * c.surface_tension * norm, 1 / tau, bulk);
    }

    // 用静止平衡权重沿界面法向分离组分。即使梯度为零也须拆分混合物。
    const double strength = c.recoloring_strength * alpha * cell.b;
    bool limited = false;
    // 严格纯相不按舍入残差生成另一组分。
    if (cell.a == 0 || cell.b == 0) {
        for (int q = 0; q < l.q; ++q) {
            if (total[q] < 0 || !std::isfinite(total[q]))
                throw std::runtime_error("Invalid color-gradient mixture population in pure phase.");
            fa[q] = cell.a == 0 ? 0 : total[q];
            fb[q] = cell.b == 0 ? 0 : total[q];
        }
        return false;
    }
    const bool valid = split_mixture(l.q, total, fa, fb, cell.a, [&](int q, double f) {
        const double x = l.cx[q], y = l.cy[q], z = l.cz[q];
        const double cosine = q ? (x*n[0] + y*n[1] + z*n[2]) / std::sqrt(x*x+y*y+z*z) : 0;
        const double red = alpha * f + strength * l.w[q] * cosine;
        limited |= red < 0 || red > f;
        return red;
    });
    if (!valid) throw std::runtime_error("Invalid color-gradient mixture population; "
                                         "check velocity, forcing and surfaceTension.");
    return limited;
}

template<class Config>
bool collide_color(const Config& c, const Lattice3DDescriptor& l, const PhaseCell& cell,
                   const PhaseVector& gradient, double* fa, double* fb) {
    const double rho = cell.a + cell.b;
    const double alpha = cell.a / rho;
    const double tau = alpha * c.tau_a + (1 - alpha) * c.tau_b;
    const auto& u = cell.u;
    const double fx = cell.force_a[0] + cell.force_b[0];
    const double fy = cell.force_a[1] + cell.force_b[1];
    using Population = std::conditional_t<std::is_same_v<decltype(c.mrt), MrtRelaxationRates>,
                                          D2Q9Population, D3Population>;
    Population total{};
    for (int q = 0; q < l.q; ++q) total[q] = fa[q] + fb[q];
    if constexpr (std::is_same_v<Population, D2Q9Population>) {
        collide_population(total, rho, u[0], u[1], tau, c.collision_model, c.mrt,
                           guo_source(u[0], u[1], fx, fy));
    } else {
        const double fz = cell.force_a[2] + cell.force_b[2];
        collide_population3d(c.lattice_model, total, rho, u[0], u[1], u[2], tau,
            c.collision_model, c.mrt, guo_source3d(c.lattice_model, u[0], u[1], u[2], fx, fy, fz));
    }

    return finish_color(c,l,cell,gradient,total.data(),fa,fb);
}

} // namespace lbm::detail
