#include "color_gradient.hpp"
#include "lbm/two_phase_solver.hpp"
#include "lbm/two_phase_solver3d.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

using namespace lbm;
constexpr double pi = 3.14159265358979323846;

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

template<class Config>
void configure(Config& c) {
    c.phase_model = TwoPhaseModel::ColorGradient;
    c.rho_low = 0;
    c.tau_a = c.tau_b = 0.85;
    c.recoloring_strength = 0.7;
    c.surface_tension = 0.025;
    c.contact_angle_degrees = 90;
    c.body_force_x = c.body_force_y = 0;
    c.droplet_interface_width = 1.5;
    c.bottom_wall_thickness = 1;
}

template<class Config>
void configure_open(Config& c) {
    configure(c);
    c.open_boundary = OpenBoundaryModel::VelocityPressure;
    c.outlet_density = 1.02;
    c.inlet_velocity = 0.01;
    c.body_force_x = 1.e-5;
    c.surface_tension = 0.004;
}

template<class Solver>
void open_flow(Solver& solver, int nz) {
    FoamSnapshot input;
    input.nx = 12;
    input.ny = 8;
    input.nz = nz;
    input.two_dimensional = nz == 1;
    input.two_phase = true;
    input.cells.resize(input.nx*input.ny*nz);
    for (std::size_t i = 0; i < input.cells.size(); ++i) {
        auto& c = input.cells[i];
        const auto x = i % input.nx;
        c.boundary = x == 0 ? 1 : (x+1 == input.nx ? 2 : 0);
        c.rho = 1.02;
        c.rho_a = 0.1;
        c.rho_b = c.rho-c.rho_a;
    }
    solver.initialize_fields(input);
    solver.run(80);
    const auto field = solver.openfoam_snapshot();
    for (std::size_t i = 0; i < field.cells.size(); i += input.nx) {
        const auto& inlet = field.cells[i];
        const auto& outlet = field.cells[i+input.nx-1];
        const auto& inside = field.cells[i+input.nx-2];
        check(std::abs(inlet.velocity[0]-0.01) < 1.e-12 && inlet.rho_b == 0,
              "Color-gradient velocity inlet mismatch");
        check(std::abs(outlet.rho-1.02) < 1.e-12 &&
              std::abs(outlet.rho_a/outlet.rho-inside.rho_a/inside.rho) < 1.e-12,
              "Color-gradient pressure outlet mismatch");
    }
    const auto& center = field.cells[(nz/2*input.ny+input.ny/2)*input.nx+input.nx/2];
    check(center.velocity[0] > 0.001, "Insufficient interior flow");
}

template<class Diagnostics>
void conservation(const Diagnostics& initial, const Diagnostics& d) {
    const double error = std::max(std::abs(d.mass_a / initial.mass_a - 1),
                                  std::abs(d.mass_b / initial.mass_b - 1));
    check(error < 1.e-10, "Closed color-gradient mass drift");
    check(d.phase.negative_populations == 0, "Negative color-gradient population");
    check(d.phase.core_cells > 0 && d.phase.max_alpha_a > 0.9, "Droplet disappeared");
}

void moments(const Lattice3DDescriptor& l) {
    const int dim = l.q == 9 ? 2 : 3;
    detail::PhaseVector n{0.6, 0.8, 0};
    if (dim == 3) n = {1.0/3, 2.0/3, 2.0/3};
    detail::D3Population f{};
    detail::perturb_color(l, f.data(), n, 0.015, 1.25, 1.1);
    double mass = 0;
    detail::PhaseVector j{};
    std::array<detail::PhaseVector,3> second{};
    for (int q = 0; q < l.q; ++q) {
        const int c[] = {l.cx[q], l.cy[q], l.cz[q]};
        mass += f[q];
        for (int k = 0; k < dim; ++k) {
            j[k] += c[k]*f[q];
            for (int m = 0; m < dim; ++m) second[k][m] += c[k]*c[m]*f[q];
        }
    }
    check(std::abs(mass) < 1.e-14, "Capillary mass source");
    for (int k = 0; k < dim; ++k) {
        check(std::abs(j[k]) < 1.e-14, "Capillary momentum source");
        for (int m = 0; m < dim; ++m) {
            const double I = k == m ? 1 : 0;
            const double expected = 0.015*(1.25*(n[k]*n[m] - I/dim) + 1.1*(I/dim - I));
            check(std::abs(second[k][m] - expected) < 1.e-14, "Capillary stress mismatch");
        }
    }
}

// 分别在液滴中心与远场采样，排除界面层；由核心面积/体积估计半径。
double laplace(const FoamSnapshot& field, double radius, double sigma, double speed) {
    const int dim = field.two_dimensional ? 2 : 3;
    double inside = 0, outside = 0;
    int ni = 0, no = 0, core = 0;
    for (std::size_t i = 0; i < field.cells.size(); ++i) {
        const auto& c = field.cells[i];
        if (c.solid) continue;
        const double x = i%field.nx - 0.5*(field.nx-1);
        const double y = (i/field.nx)%field.ny - 0.5*(field.ny-1);
        const double z = i/(field.nx*field.ny) - 0.5*(field.nz-1);
        const double r = std::sqrt(x*x+y*y+z*z);
        if (r < 0.4*radius) { inside += c.rho/3; ++ni; }
        if (r > radius + 4) { outside += c.rho/3; ++no; }
        core += c.rho_a > c.rho_b;
    }
    check(ni && no && core, "Insufficient pressure samples");
    const double r = dim == 2 ? std::sqrt(core/pi) : std::cbrt(0.75*core/pi);
    const double dp = inside/ni - outside/no;
    const double measured = dp*r/(dim-1);
    std::cout << dim << "D R=" << r << " dP=" << dp << " sigma=" << measured
              << " target=" << sigma << " maxU=" << speed << std::endl;
    check(speed < 0.002, "Excess static droplet currents");
    return measured;
}

double disk(int radius, double sigma, CollisionModel model) {
    TwoPhaseConfig c;
    configure(c);
    c.collision_model = model;
    c.surface_tension = sigma;
    TwoPhaseSolver s(48,48,c);
    s.initialize_droplet_impact(23.5,23.5,radius,0,0);
    const auto initial = s.diagnostics();
    s.run_closed(1200);
    const auto d = s.diagnostics();
    conservation(initial,d);
    check(s.openfoam_snapshot().interaction_strength == 0, "Shan-Chen bulk pressure leaked");
    return laplace(s.openfoam_snapshot(),radius,sigma,d.max_speed);
}

double sphere(Lattice3DModel lattice) {
    TwoPhaseConfig3D c;
    configure(c);
    c.lattice_model = lattice;
    TwoPhaseSolver3D s(20,20,20,c);
    s.initialize_droplet_impact(9.5,9.5,9.5,5,0,0,0);
    const auto initial = s.diagnostics();
    s.run_closed(360);
    const auto d = s.diagnostics();
    conservation(initial,d);
    return laplace(s.openfoam_snapshot(),5,c.surface_tension,d.max_speed);
}

// 扫描右半边的 alpha=0.5 交点，剔除最靠壁的一层，按对称圆弧拟合圆心和半径。
// 采用半格反弹位置 y=0.5 作为壁面，不能把第一层流体中心当作壁面。
double fit_angle(const TwoPhaseSolver& s) {
    double sy = 0, syy = 0, sr = 0, syr = 0;
    int count = 0;
    for (int y = 2; y < s.ny()-1; ++y) {
        for (int x = s.nx()/2; x < s.nx()-2; ++x) {
            const double a = s.phase_at(x,y), b = s.phase_at(x+1,y);
            if (a < 0 || b >= 0) continue;
            const double dx = x + a/(a-b) - 0.5*(s.nx()-1);
            const double h = y-0.5;
            const double r2 = dx*dx + h*h;
            sy += h;
            syy += h*h;
            sr += r2;
            syr += h*r2;
            ++count;
        }
    }
    check(count >= 5, "Too few contour samples");
    const double center = (syr - sy*sr/count) / (2*(syy - sy*sy/count));
    const double radius = std::sqrt((sr-2*center*sy)/count + center*center);
    return std::acos(-center/radius)*180/pi;
}

double sessile(double angle) {
    TwoPhaseConfig c;
    configure(c);
    c.contact_angle_degrees = angle;
    TwoPhaseSolver s(66,42,c);
    s.initialize_droplet_impact(32.5,0.5,12,0,0);
    const auto initial = s.diagnostics();
    s.run_closed(2400);
    const auto d = s.diagnostics();
    conservation(initial,d);
    const double measured = fit_angle(s);
    std::cout << "angle=" << angle << " measured=" << measured << " maxU=" << d.max_speed << std::endl;
    return measured;
}

} // namespace

int main() {
    try {
        moments(detail::flow_lattice2d());
        moments(d3q19);
        moments(d3q27);
        TwoPhaseConfig c;
        configure_open(c);
        TwoPhaseSolver solver(12,8,c);
        open_flow(solver,1);
        for (const auto lattice : {Lattice3DModel::D3Q19, Lattice3DModel::D3Q27}) {
            TwoPhaseConfig3D c3;
            configure_open(c3);
            c3.lattice_model = lattice;
            TwoPhaseSolver3D solver3(12,8,7,c3);
            open_flow(solver3,7);
        }
        const auto wet = sessile(60), neutral = sessile(90), dry = sessile(120);
        const auto small = disk(8, 0.025, CollisionModel::MRT);
        const auto large = disk(12, 0.025, CollisionModel::MRT);
        const auto bgk = disk(10, 0.0125, CollisionModel::BGK);
        const auto zero = disk(10, 0, CollisionModel::MRT);
        const auto q19 = sphere(Lattice3DModel::D3Q19), q27 = sphere(Lattice3DModel::D3Q27);
        check(std::abs(wet-60) < 4 && std::abs(neutral-90) < 4 && std::abs(dry-120) < 4,
              "Sessile angle outside tolerance");
        check(std::abs(small/0.025-1) < 0.1 && std::abs(large/0.025-1) < 0.1 &&
              std::abs(bgk/0.0125-1) < 0.1 && std::abs(zero) < 1.e-10, "2D Laplace law failed");
        check(std::abs(q19/0.025-1) < 0.1 && std::abs(q27/0.025-1) < 0.1, "3D Laplace law failed");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
