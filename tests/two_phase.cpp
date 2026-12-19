#include "lbm/two_phase_solver.hpp"
#include "lbm/two_phase_solver3d.hpp"
#include "two_phase_common.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

using namespace lbm;

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// 两个组分等质量反向运动，总动量为零，单一混合速度直接碰撞会引入漂移。
void counterflow(CollisionModel model, int q) {
    const auto m = q == 19 ? Lattice3DModel::D3Q19 : Lattice3DModel::D3Q27;
    const auto& l = q == 9 ? detail::flow_lattice2d() : lattice3d(m);
    detail::PhaseCell cell{0.5, 0.5, {}, {}, {}};
    const auto verify = [&](auto& a, auto& b) {
        double j = 0;
        for (int i = 0; i < q; ++i) j += l.cx[i] * (a[i] + b[i]);
        check(std::abs(j) < 1.e-12, "Unequal tau changed mixture momentum");
    };
    const double ta = 0.8, tb = 1.2;
    if (q == 9) {
        auto a = detail::equilibrium_population(cell.a, 0.02, 0);
        auto b = detail::equilibrium_population(cell.b, -0.02, 0);
        auto v = cell.equilibrium_velocity(l, a.data(), ta, tb);
        detail::collide_population(a, cell.a, v[0], v[1], ta, model, {}, {}, 1/ta);
        detail::collide_population(b, cell.b, v[0], v[1], tb, model, {}, {}, 1/tb);
        verify(a, b);
    } else {
        auto a = detail::equilibrium_population3d(m, cell.a, 0.02, 0, 0);
        auto b = detail::equilibrium_population3d(m, cell.b, -0.02, 0, 0);
        auto v = cell.equilibrium_velocity(l, a.data(), ta, tb);
        detail::collide_population3d(m, a, cell.a, v[0], v[1], v[2], ta, model, {}, {}, 1/ta);
        detail::collide_population3d(m, b, cell.b, v[0], v[1], v[2], tb, model, {}, {}, 1/tb);
        verify(a, b);
    }
}

template<class Solver>
void fields(Solver& solver, int nz) {
    FoamSnapshot input;
    input.nx = input.ny = 11;
    input.nz = nz;
    input.two_dimensional = nz == 1;
    input.two_phase = true;
    input.cells.resize(121 * nz);
    const auto center = input.cells.size()/2;
    // 在边界扰动到达前，均匀场满足 u(t)=u0+t*F/rho；复用同一实例检查旧力残留。
    for (double alpha : {0.5, 0.0, 1.0}) {
        for (auto& c : input.cells) {
            c.rho_a = alpha;
            c.rho_b = 1-alpha;
            c.velocity[0] = 0.01;
        }
        solver.initialize_fields(input);
        for (int t = 0; t <= 3; ++t) {
            if (t) solver.step_closed();
            const auto c = solver.openfoam_snapshot().cells[center];
            check(std::abs(c.velocity[0] - (0.01 + t*1.e-5)) < 1.e-12,
                  "Uniform acceleration or half-force initialization failed");
            if (alpha == 0) check(c.rho_a == 0, "Created A in pure B");
            if (alpha == 1) check(c.rho_b == 0, "Created B in pure A");
        }
    }

    // 两片严格纯相相邻时，两种密度都应允许从零开始演化。
    for (std::size_t i = 0; i < input.cells.size(); ++i) {
        auto& c = input.cells[i];
        c.rho_a = i % 11 < 5 ? 1 : 0;
        c.rho_b = 1 - c.rho_a;
        c.velocity[0] = 0;
    }
    solver.initialize_fields(input);
    const auto before = solver.diagnostics();
    solver.run_closed(6);
    const auto after = solver.diagnostics();
    check(std::abs(after.mass_a/before.mass_a - 1) < 1.e-10 &&
          std::abs(after.mass_b/before.mass_b - 1) < 1.e-10 &&
          after.phase.mixed_cells > 0, "Adjacent pure phases lost mass or did not mix");

    for (auto& c : input.cells) {
        c.rho_a = 1;
        c.rho_b = 0;
        c.velocity[0] = 0.01;
        c.porosity = 0.3;
    }
    solver.initialize_fields(input);
    solver.step_closed();
    const double speed = solver.openfoam_snapshot().cells[center].velocity[0];
    check(speed > 0 && speed < 0.01, "Porous drag failed to dissipate momentum");

    for (std::size_t i = 0; i < input.cells.size(); ++i) {
        auto& c = input.cells[i];
        c.porosity = 1;
        c.boundary = i % 11 == 0 ? 1 : (i % 11 == 10 ? 2 : 0);
        c.rho_a = 0;
        c.rho_b = 1;
        c.velocity[0] = 0;
    }
    solver.initialize_fields(input);
    solver.step();
    const auto out = solver.openfoam_snapshot();
    const auto& inlet = out.cells[center-5];
    const auto& outlet = out.cells[center+5];
    check(std::abs(inlet.velocity[0] - 0.02) < 1.e-12 && inlet.rho_b == 0,
          "Incorrect pure inlet");
    check(outlet.rho_a == 0 && outlet.rho_b == out.cells[center+4].rho_b &&
          outlet.velocity[0] == out.cells[center+4].velocity[0], "Incorrect zero-gradient outlet");
}

template<class Config>
void configure(Config& c, CollisionModel model, TwoPhaseModel phase, double ta, double tb) {
    c.collision_model = model;
    c.phase_model = phase;
    if (phase == TwoPhaseModel::ColorGradient) {
        c.recoloring_strength = 0.7;
    } else {
        c.interaction_strength = c.wall_adhesion_strength = c.recoloring_strength = 0;
    }
    c.rho_low = 0;
    c.inlet_velocity = 0.02;
    c.tau_a = ta;
    c.tau_b = tb;
    c.body_force_x = 1.e-5;
    c.body_force_y = 0;
}

template<class Solver>
void monitor_drop(Solver& solver, int interval) {
    const auto initial = solver.diagnostics();
    // 内力为零也会通过全域平衡检查，故单独验证界面附近有局部响应。
    solver.step_closed();
    check(solver.diagnostics().max_speed > 1.e-6, "Missing local Shan-Chen response");
    for (int n = 1; n <= 4; ++n) {
        solver.run_closed(n == 1 ? interval - 1 : interval);
        const auto d = solver.diagnostics();
        const auto& p = d.phase;
        const double error = std::max(std::abs(d.mass_a/initial.mass_a - 1),
                                      std::abs(d.mass_b/initial.mass_b - 1));
        std::cout << "step=" << n*interval << " core=" << p.core_cells << "/"
                  << initial.phase.core_cells << " peak=" << p.max_alpha_a
                  << " width=" << p.thickness() << " massError=" << error
                  << " negative=" << p.negative_populations << " maxU=" << d.max_speed << '\n';
        check(error < 1.e-10, "Closed droplet mass drift");
        check(p.core_cells > 0.7*initial.phase.core_cells &&
              p.core_cells < 1.3*initial.phase.core_cells && p.max_alpha_a > 0.85,
              "Droplet lost its core or grew excessively");
        check(p.thickness() > 0 && p.thickness() < 5 && p.negative_populations == 0,
              "Invalid interface width or negative distributions");
    }
}

void static_drops() {
    TwoPhaseConfig a;
    a.body_force_x = a.wall_adhesion_strength = 0;
    a.droplet_interface_width = 1.5;
    a.tau_a = a.tau_b = 0.9;
    a.recoloring_strength = 0.65;
    TwoPhaseSolver solver(48, 48, a);
    solver.initialize_droplet_impact(23.5, 24, 10, 0, 0);
    monitor_drop(solver, 300);

    TwoPhaseConfig3D b;
    b.body_force_y = b.wall_adhesion_strength = 0;
    b.bottom_wall_thickness = 1;
    b.interaction_strength = 2;
    b.recoloring_strength = 0.8;
    TwoPhaseSolver3D solver3d(16, 16, 16, b);
    solver3d.initialize_droplet_impact(7.5, 8, 7.5, 3.5, 0, 0, 0);
    monitor_drop(solver3d, 100);
}

} // namespace

int main() {
    try {
        for (auto model : {CollisionModel::BGK, CollisionModel::MRT}) {
            for (int q : {9, 19, 27}) counterflow(model, q);
            for (auto phase : {TwoPhaseModel::ShanChen, TwoPhaseModel::ColorGradient}) {
                for (double tb : {0.8, 1.2}) {
                    TwoPhaseConfig a;
                    configure(a, model, phase, 0.8, tb);
                    TwoPhaseSolver s(11, 11, a);
                    fields(s, 1);
                    for (auto lattice : {Lattice3DModel::D3Q19, Lattice3DModel::D3Q27}) {
                        TwoPhaseConfig3D b;
                        configure(b, model, phase, 0.8, tb);
                        b.lattice_model = lattice;
                        TwoPhaseSolver3D t(11, 11, 11, b);
                        fields(t, 11);
                    }
                }
            }
        }
        static_drops();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
