#pragma once

#include "lbm/collision3d.hpp"
#include "lbm/single_phase.hpp"
#include "lbm/two_phase_diagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace lbm::detail {

using PhaseVector = std::array<double, 3>;

inline bool valid_phase_densities(double a, double b) {
    return a >= 0 && b >= 0 && a + b > 0 && std::isfinite(a + b);
}

struct PhaseCell {
    double a, b;
    PhaseVector u, force_a, force_b;

    // 换算到表观速度后，阻力为 -rho*(linear + quadratic*|u|)*u。
    // 直接求半步力方程的正根，不用上个时间层的速度估计当前阻力。
    template<class Config>
    void center_velocity(const Config& c, double porosity, bool prescribed) {
        if (!prescribed) {
            for (int k = 0; k < 3; ++k)
                u[k] += 0.5 * (force_a[k] + force_b[k]) / (a + b);
        }
        if (porosity < c.free_flow_porosity && porosity > 0) {
            const double eps = std::clamp(porosity, 0.05, 1.0);
            const double solid = std::max(1.0 - eps, 1.e-6);
            const double diameter = std::max(c.porous_pore_diameter, 1.0);
            const double permeability = diameter * diameter * eps * eps * eps / (180 * solid * solid);
            const double nu = Lattice3DDescriptor::cs2 * (0.5 * (c.tau_a + c.tau_b) - 0.5);
            const double linear = c.darcy_drag_scale * nu / (permeability * porosity);
            const double quadratic = c.forchheimer_drag_scale /
                                     (std::sqrt(permeability) * porosity * porosity);
            const double speed = std::sqrt(u[0]*u[0] + u[1]*u[1] + u[2]*u[2]);
            const double h = 1 + 0.5 * linear;
            const double scale = prescribed ? 1 : 2 / (h + std::sqrt(h*h + 2*quadratic*speed));
            const double drag = linear + quadratic * speed * scale;
            for (int k = 0; k < 3; ++k) {
                u[k] *= scale;
                force_a[k] -= a * drag * u[k];
                force_b[k] -= b * drag * u[k];
            }
        }
        for (double value : u)
            if (!std::isfinite(value)) throw std::runtime_error("Non-finite two-phase velocity.");
    }

    // 只有碰撞平衡速度按松弛率加权。输出速度和 Guo 源项仍用物理速度 u。
    // v = sum_k omega_k*(j_k+F_k/2) / sum_k omega_k*rho_k。
    PhaseVector equilibrium_velocity(const Lattice3DDescriptor& l, const double* fa,
                                     double tau_a, double tau_b) const {
        if (tau_a == tau_b) return u;
        PhaseVector ja{};
        for (int q = 0; q < l.q; ++q) {
            ja[0] += l.cx[q] * fa[q];
            ja[1] += l.cy[q] * fa[q];
            ja[2] += l.cz[q] * fa[q];
        }
        const double scale = (tau_b - tau_a) / (tau_b * a + tau_a * b);
        PhaseVector v = u;
        for (int k = 0; k < 3; ++k)
            v[k] += scale * (ja[k] + 0.5 * force_a[k] - a * u[k]);
        return v;
    }
};

// 初始场和刚重建的速度入口给定的是物理速度，原始动量必须少半步力。
template<class Population>
void subtract_half_source(double* f, const Population& source, int q_count) {
    for (int q = 0; q < q_count; ++q) f[q] -= 0.5 * source[q];
}

// 在保持每个方向总量的前提下，把截断残差按剩余容量分摊到各方向。
// 总分布为负时不存在非负拆分，不掩盖这类不稳定性，保留原值供诊断。
template<class Candidate>
bool split_mixture(int count, const double* total, double* fa, double* fb, double a,
                   Candidate candidate) {
    D3Population red{};
    double sum = 0, available = 0;
    for (int q = 0; q < count; ++q) {
        if (total[q] < 0 || !std::isfinite(total[q])) return false;
        red[q] = std::clamp(candidate(q, total[q]), 0.0, total[q]);
        sum += red[q];
        available += total[q] - red[q];
    }
    const double residual = a - sum;
    const double capacity = residual > 0 ? available : sum;
    const double fraction = capacity > 0 ? residual / capacity : 0;
    for (int q = 0; q < count; ++q) {
        const double share = residual > 0 ? total[q] - red[q] : red[q];
        fa[q] = std::clamp(red[q] + fraction * share, 0.0, total[q]);
        fb[q] = total[q] - fa[q];
    }
    return true;
}

template<class Candidate>
bool split_populations(int count, double* fa, double* fb, double a, Candidate candidate) {
    D3Population total{};
    for (int q = 0; q < count; ++q) total[q] = fa[q] + fb[q];
    return split_mixture(count, total.data(), fa, fb, a, candidate);
}

// 尖锐纯相界面在过松弛时可能产生负组分。只修正异常格点，不给纯相添加底密度。
template<class Population>
bool limit_populations(int count, Population& fa, Population& fb, double a) {
    for (int q = 0; q < count; ++q)
        if (fa[q] < 0 || fb[q] < 0)
            return split_populations(count, fa.data(), fb.data(), a,
                                     [&](int i, double) { return fa[i]; });
    return false;
}

inline void recolor_cell(const Lattice3DDescriptor& l, double* fa, double* fb,
                         double a, double b, const PhaseVector& gradient, double beta) {
    const auto& g = gradient;
    const double norm = std::sqrt(g[0]*g[0] + g[1]*g[1] + g[2]*g[2]);
    const double ratio = a / (a + b);
    // 仅在界面带重着色，避免把均匀背景中的舍入扰动放大成小液滴。
    if (norm <= 1.e-12 || ratio < 0.04 || ratio > 0.96) return;
    const double strength = beta * ratio * b;
    split_populations(l.q, fa, fb, a, [&](int q, double total) {
        const double x = l.cx[q], y = l.cy[q], z = l.cz[q];
        const double cosine = q ? (x*g[0] + y*g[1] + z*g[2]) /
                                  (norm * std::sqrt(x*x + y*y + z*z)) : 0;
        return ratio * total + strength * l.w[q] * cosine;
    });
}

inline void monitor_cell(PhaseMonitor& d, std::size_t s, int x, int y, int z,
                         int nx, int ny, int count, const PhaseVector& u,
                         const std::vector<double>& a, const std::vector<double>& b,
                         const std::vector<std::uint8_t>& solid,
                         const std::vector<double>& fa, const std::vector<double>& fb) {
    const double rho = a[s] + b[s];
    const double alpha = a[s] / rho;
    d.max_alpha_a = std::max(d.max_alpha_a, alpha);
    d.core_cells += a[s] > b[s];
    d.mixed_cells += alpha > 0.1 && alpha < 0.9;
    for (int k = 0; k < 3; ++k) d.momentum[k] += rho * u[k];
    const auto crosses = [&](std::size_t n) {
        return !solid[n] && (a[s] > b[s]) != (a[n] > b[n]);
    };
    if (x) d.interface_links += crosses(s - 1);
    if (y) d.interface_links += crosses(s - nx);
    if (z) d.interface_links += crosses(s - static_cast<std::size_t>(nx) * ny);
    for (int q = 0; q < count; ++q) {
        const auto i = s * count + q;
        d.negative_populations += (fa[i] < 0) + (fb[i] < 0);
    }
}

} // namespace lbm::detail
