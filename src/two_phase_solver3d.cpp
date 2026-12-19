#include "lbm/two_phase_solver3d.hpp"
#include "parallel.hpp"
#include "collision_avx2.hpp"
#include "two_phase_common.hpp"
#include "color_gradient.hpp"

#include "lbm/grid3d.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace lbm {
namespace {

constexpr double min_density = 1.0e-12;
constexpr double pi = 3.141592653589793238462643383279502884;

bool positive_half_link(int cx, int cy, int cz) {
    return cx > 0 || (cx == 0 && cy > 0) || (cx == 0 && cy == 0 && cz > 0);
}

} // namespace

TwoPhaseSolver3D::TwoPhaseSolver3D(
    int nx, int ny, int nz, TwoPhaseConfig3D config)
    : nx_(nx),
      ny_(ny),
      nz_(nz),
      q_(lattice3d(config.lattice_model).q),
      config_(config),
      fa_(detail::checked_grid3d_cells(nx, ny, nz) * static_cast<std::size_t>(q_), 0.0),
      fb_(fa_.size(), 0.0),
      fa_next_(fa_.size(), 0.0),
      fb_next_(fa_.size(), 0.0),
      rho_a_(detail::checked_grid3d_cells(nx, ny, nz), config.rho_low),
      rho_b_(rho_a_.size(), config.rho_high),
      rho_(rho_a_.size(), config.rho_high + config.rho_low),
      porosity_(rho_a_.size(), config.free_flow_porosity),
      solid_(rho_a_.size(), 0) {
    if (nx <= 4 || ny <= 4 || nz <= 4) {
        throw std::invalid_argument(
            "Two-phase 3D grid dimensions must all be greater than 4.");
    }
    detail::validate_threads(config_.threads);
    config_.cpu_kernel=resolve_cpu_kernel(config_.cpu_kernel);
    detail::validate_phase_model(config_);
    detail::validate_collision_parameters3d(
        config_.collision_model, config_.tau_a, config_.mrt);
    detail::validate_collision_parameters3d(
        config_.collision_model, config_.tau_b, config_.mrt);
    if (!detail::valid_phase_densities(config_.rho_high, config_.rho_low)) {
        throw std::invalid_argument("Phase densities must be nonnegative with a finite positive sum.");
    }
    if (config_.droplet_interface_width <= 0.0) {
        throw std::invalid_argument("Three-dimensional droplet interface width must be positive.");
    }
    if (config_.recoloring_strength < 0.0 || config_.recoloring_strength > 1.0) {
        throw std::invalid_argument("Three-dimensional recoloring strength must be in [0, 1].");
    }
    if (config_.bottom_wall_thickness < 1 ||
        config_.bottom_wall_thickness >= ny_ - 2) {
        throw std::invalid_argument("Invalid three-dimensional bottom wall thickness.");
    }
    if (config_.bottom_wall_repulsion_strength < 0.0 ||
        config_.bottom_wall_repulsion_range < 0) {
        throw std::invalid_argument("Three-dimensional wall repulsion must be non-negative.");
    }
    if (config_.free_flow_porosity <= 0.0 || config_.free_flow_porosity > 1.0 ||
        config_.porous_porosity <= 0.0 || config_.porous_porosity > 1.0) {
        throw std::invalid_argument("Three-dimensional porosity must be in (0, 1].");
    }
    if (config_.porous_pore_diameter <= 0.0 || config_.darcy_drag_scale < 0.0 ||
        config_.forchheimer_drag_scale < 0.0) {
        throw std::invalid_argument("Invalid three-dimensional porous-medium parameters.");
    }

    for (auto& component : velocity_) {
        component.assign(rho_.size(), 0.0);
    }
    for (auto& component : force_a_) {
        component.assign(rho_.size(), 0.0);
    }
    for (auto& component : force_b_) {
        component.assign(rho_.size(), 0.0);
    }
}

int TwoPhaseSolver3D::nx() const {
    return nx_;
}

int TwoPhaseSolver3D::ny() const {
    return ny_;
}

int TwoPhaseSolver3D::nz() const {
    return nz_;
}

double TwoPhaseSolver3D::phase_at(int x, int y, int z) const {
    if (is_outside(x, y, z)) {
        throw std::out_of_range("phase_at coordinates are outside the 3D grid.");
    }
    const std::size_t s = scalar_index(x, y, z);
    return (rho_a_[s] - rho_b_[s]) / std::max(rho_[s], min_density);
}

double TwoPhaseSolver3D::porosity_at(int x, int y, int z) const {
    if (is_outside(x, y, z)) {
        throw std::out_of_range("porosity_at coordinates are outside the 3D grid.");
    }
    return porosity_[scalar_index(x, y, z)];
}

bool TwoPhaseSolver3D::solid_at(int x, int y, int z) const {
    if (is_outside(x, y, z)) {
        throw std::out_of_range("solid_at coordinates are outside the 3D grid.");
    }
    return solid_[scalar_index(x, y, z)] != 0;
}

void TwoPhaseSolver3D::initialize_droplet_impact(
    double center_x,
    double center_y,
    double center_z,
    double radius,
    double initial_ux,
    double initial_uy,
    double initial_uz) {
    if (radius <= 0.0) {
        throw std::invalid_argument("Three-dimensional droplet radius must be positive.");
    }
    geometry_initialized_ = false;
    geometry_cells_.clear();

    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                const bool wall = x == 0 || x == nx_ - 1 ||
                                  y < config_.bottom_wall_thickness || y == ny_ - 1 ||
                                  z == 0 || z == nz_ - 1;
                solid_[s] = wall ? 1 : 0;
                porosity_[s] = wall ? 0.0 : config_.free_flow_porosity;

                const double dx = static_cast<double>(x) - center_x;
                const double dy = static_cast<double>(y) - center_y;
                const double dz = static_cast<double>(z) - center_z;
                const double signed_distance =
                    radius - std::sqrt(dx * dx + dy * dy + dz * dz);
                const double fraction =
                    wall ? 0.0
                         : 0.5 * (1.0 + std::tanh(
                                            signed_distance /
                                            config_.droplet_interface_width));
                const double rho_a =
                    config_.rho_low +
                    (config_.rho_high - config_.rho_low) * fraction;
                const double rho_b =
                    config_.rho_high -
                    (config_.rho_high - config_.rho_low) * fraction;
                set_equilibrium_cell(
                    x,
                    y,
                    z,
                    rho_a,
                    rho_b,
                    initial_ux * fraction,
                    initial_uy * fraction,
                    initial_uz * fraction);
            }
        }
    }
    compute_forces(true, false);
}

void TwoPhaseSolver3D::initialize_geometry_displacement(
    const GeometryMask3D& mask) {
    if (mask.width() != nx_ || mask.height() != ny_ || mask.depth() != nz_) {
        throw std::invalid_argument(
            "3D geometry dimensions must match the two-phase solver.");
    }
    if (!mask.contains(GeometryCell::Inlet) || !mask.contains(GeometryCell::Outlet)) {
        throw std::invalid_argument(
            "Three-dimensional displacement requires an inlet and an outlet.");
    }
    geometry_cells_ = mask.cells();
    geometry_initialized_ = true;

    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                const GeometryCell cell = geometry_cells_[s];
                if (cell == GeometryCell::Inlet &&
                    geometry_cells_[scalar_index(1, y, z)] == GeometryCell::Solid) {
                    throw std::invalid_argument(
                        "Each 3D inlet must connect to fluid on its right.");
                }
                if (cell == GeometryCell::Outlet &&
                    geometry_cells_[scalar_index(nx_ - 2, y, z)] ==
                        GeometryCell::Solid) {
                    throw std::invalid_argument(
                        "Each 3D outlet must connect to fluid on its left.");
                }
                solid_[s] = cell == GeometryCell::Solid ? 1 : 0;
                porosity_[s] =
                    solid_[s] ? 0.0
                              : (cell == GeometryCell::Porous
                                     ? config_.porous_porosity
                                     : config_.free_flow_porosity);
                const bool inlet = cell == GeometryCell::Inlet;
                set_equilibrium_cell(
                    x,
                    y,
                    z,
                    inlet ? config_.rho_high : config_.rho_low,
                    solid_[s]
                        ? config_.rho_low
                        : (inlet ? config_.rho_low : config_.rho_high),
                    inlet ? config_.inlet_velocity : 0.0,
                    0.0,
                    0.0);
            }
        }
    }
    compute_forces(true, true);
}

void TwoPhaseSolver3D::step() {
    if (!geometry_initialized_) {
        throw std::logic_error(
            "initialize_geometry_displacement must be called before open 3D steps.");
    }
    collide(true);
    if (config_.phase_model == TwoPhaseModel::ShanChen) recolor();
    stream();
    apply_geometry_boundaries();
    compute_macroscopic(true);
}

void TwoPhaseSolver3D::step_closed() {
    collide(false);
    if (config_.phase_model == TwoPhaseModel::ShanChen) recolor();
    stream();
    compute_macroscopic(false);
}

void TwoPhaseSolver3D::run(int steps) {
    if (steps < 0) {
        throw std::invalid_argument("Steps must be non-negative.");
    }
    for (int i = 0; i < steps; ++i) {
        step();
    }
}

void TwoPhaseSolver3D::run_closed(int steps) {
    if (steps < 0) {
        throw std::invalid_argument("Steps must be non-negative.");
    }
    for (int i = 0; i < steps; ++i) {
        step_closed();
    }
}

TwoPhaseDiagnostics3D TwoPhaseSolver3D::diagnostics() const {
    TwoPhaseDiagnostics3D diagnostics{};
    diagnostics.phase.limited_cells = limited_cells_;
    double weight_sum = 0.0;
    double pore_speed_sum = 0.0;
    std::size_t porous_cells = 0;

    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    continue;
                }
                diagnostics.mass_a += rho_a_[s];
                diagnostics.mass_b += rho_b_[s];
                detail::monitor_cell(diagnostics.phase, s, x, y, z, nx_, ny_, q_,
                    {velocity_[0][s], velocity_[1][s], velocity_[2][s]}, rho_a_, rho_b_, solid_, fa_, fb_);
                const double speed =
                    std::sqrt(
                        velocity_[0][s] * velocity_[0][s] +
                        velocity_[1][s] * velocity_[1][s] +
                        velocity_[2][s] * velocity_[2][s]);
                diagnostics.max_speed = std::max(diagnostics.max_speed, speed);
                const double fraction = std::clamp(
                    (rho_a_[s] - config_.rho_low) /
                        std::max(
                            config_.rho_high - config_.rho_low, min_density),
                    0.0,
                    1.0);
                diagnostics.phase_a_centroid_x += x * fraction;
                diagnostics.phase_a_centroid_y += y * fraction;
                diagnostics.phase_a_centroid_z += z * fraction;
                weight_sum += fraction;

                if (porosity_[s] > 0.0 &&
                    porosity_[s] < config_.free_flow_porosity) {
                    const double pore_speed = speed / porosity_[s];
                    pore_speed_sum += pore_speed;
                    diagnostics.porous_max_pore_speed =
                        std::max(diagnostics.porous_max_pore_speed, pore_speed);
                    ++porous_cells;
                }
            }
        }
    }
    if (weight_sum > 0.0) {
        diagnostics.phase_a_centroid_x /= weight_sum;
        diagnostics.phase_a_centroid_y /= weight_sum;
        diagnostics.phase_a_centroid_z /= weight_sum;
    }
    if (porous_cells > 0) {
        diagnostics.porous_mean_pore_speed =
            pore_speed_sum / static_cast<double>(porous_cells);
    }
    diagnostics.interaction_force_balance_x = interaction_force_balance_[0];
    diagnostics.interaction_force_balance_y = interaction_force_balance_[1];
    diagnostics.interaction_force_balance_z = interaction_force_balance_[2];
    return diagnostics;
}

void TwoPhaseSolver3D::write_vtk(const std::string& path) const {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Failed to open two-phase 3D VTK output: " + path);
    }
    out << "# vtk DataFile Version 3.0\n";
    out << "Three-dimensional two-phase lattice Boltzmann flow\n";
    out << "ASCII\nDATASET STRUCTURED_POINTS\n";
    out << "DIMENSIONS " << nx_ << ' ' << ny_ << ' ' << nz_ << '\n';
    out << "ORIGIN 0 0 0\nSPACING 1 1 1\n";
    out << "POINT_DATA " << rho_.size() << '\n';
    out << std::setprecision(17);
    out << "SCALARS phase double 1\nLOOKUP_TABLE default\n";
    for (std::size_t s = 0; s < rho_.size(); ++s) {
        out << (rho_a_[s] - rho_b_[s]) / std::max(rho_[s], min_density)
            << '\n';
    }
    out << "SCALARS porosity double 1\nLOOKUP_TABLE default\n";
    for (double value : porosity_) {
        out << value << '\n';
    }
    out << "SCALARS solid int 1\nLOOKUP_TABLE default\n";
    for (std::uint8_t value : solid_) {
        out << static_cast<int>(value) << '\n';
    }
    out << "VECTORS velocity double\n";
    for (std::size_t s = 0; s < rho_.size(); ++s) {
        out << velocity_[0][s] << ' ' << velocity_[1][s] << ' '
            << velocity_[2][s] << '\n';
    }
}

std::size_t TwoPhaseSolver3D::scalar_index(int x, int y, int z) const {
    return (static_cast<std::size_t>(z) * ny_ + y) * nx_ + x;
}

std::size_t TwoPhaseSolver3D::dist_index(
    int x, int y, int z, int direction) const {
    return scalar_index(x, y, z) * static_cast<std::size_t>(q_) + direction;
}

double TwoPhaseSolver3D::psi(double rho) {
    return 1.0 - std::exp(-std::max(rho, 0.0));
}

void TwoPhaseSolver3D::set_equilibrium_cell(
    int x,
    int y,
    int z,
    double rho_a,
    double rho_b,
    double ux,
    double uy,
    double uz) {
    const std::size_t s = scalar_index(x, y, z);
    rho_a_[s] = rho_a;
    rho_b_[s] = rho_b;
    rho_[s] = rho_a + rho_b;
    velocity_[0][s] = solid_[s] ? 0.0 : ux;
    velocity_[1][s] = solid_[s] ? 0.0 : uy;
    velocity_[2][s] = solid_[s] ? 0.0 : uz;
    for (int q = 0; q < q_; ++q) {
        fa_[dist_index(x, y, z, q)] = detail::equilibrium3d(
            config_.lattice_model,
            q,
            rho_a,
            velocity_[0][s],
            velocity_[1][s],
            velocity_[2][s]);
        fb_[dist_index(x, y, z, q)] = detail::equilibrium3d(
            config_.lattice_model,
            q,
            rho_b,
            velocity_[0][s],
            velocity_[1][s],
            velocity_[2][s]);
    }
}

void TwoPhaseSolver3D::compute_macroscopic(bool open) {
    const auto& lattice = lattice3d(config_.lattice_model);
    detail::parallel_for(nz_,config_.threads,[&](int z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    rho_a_[s] = config_.rho_low;
                    rho_b_[s] = config_.rho_low;
                    rho_[s] = rho_a_[s] + rho_b_[s];
                    velocity_[0][s] = 0.0;
                    velocity_[1][s] = 0.0;
                    velocity_[2][s] = 0.0;
                    continue;
                }
                double rho_a = 0.0;
                double rho_b = 0.0;
                std::array<double, 3> momentum{};
                for (int q = 0; q < q_; ++q) {
                    const double fa = fa_[dist_index(x, y, z, q)];
                    const double fb = fb_[dist_index(x, y, z, q)];
                    rho_a += fa;
                    rho_b += fb;
                    const double total = fa + fb;
                    momentum[0] += lattice.cx[q] * total;
                    momentum[1] += lattice.cy[q] * total;
                    momentum[2] += lattice.cz[q] * total;
                }
                if (!detail::valid_phase_densities(rho_a, rho_b)) {
                    throw std::runtime_error("Non-physical two-phase density at cell " +
                                             std::to_string(s) + ": A=" + std::to_string(rho_a) +
                                             ", B=" + std::to_string(rho_b));
                }
                rho_a_[s] = rho_a;
                rho_b_[s] = rho_b;
                rho_[s] = rho_a + rho_b;
                for (int axis = 0; axis < 3; ++axis) {
                    velocity_[axis][s] = momentum[axis] / rho_[s];
                }
            }
        }
    });
    compute_forces(false, open);
}

void TwoPhaseSolver3D::compute_shan_chen_forces(bool open) {
    // 下一步的迁移缓冲区在此时空闲，用前 N 项缓存伪势，避免每条格链重复计算 exp。
    auto* potential_a=fa_next_.data();
    auto* potential_b=fb_next_.data();
    detail::parallel_for(nz_,config_.threads,[&](int z) {
        const auto begin=static_cast<std::size_t>(z)*nx_*ny_;
        for (auto i=begin;i<begin+static_cast<std::size_t>(nx_)*ny_;++i) {
            potential_a[i]=psi(rho_a_[i]);
            potential_b[i]=psi(rho_b_[i]);
        }
    });
    // 成对累加会写两个端点，按原格链次序串行执行。
    const auto& lattice = lattice3d(config_.lattice_model);

    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    continue;
                }
                for (int q = 1; q < q_; ++q) {
                    if (!positive_half_link(
                            lattice.cx[q], lattice.cy[q], lattice.cz[q])) {
                        continue;
                    }
                    const int nx = x + lattice.cx[q];
                    const int ny = y + lattice.cy[q];
                    const int nz = z + lattice.cz[q];
                    if (is_outside(nx, ny, nz)) {
                        continue;
                    }
                    const std::size_t neighbor = scalar_index(nx, ny, nz);
                    if (solid_[neighbor]) {
                        continue;
                    }
                    const double a_to_b =
                        -config_.interaction_strength * lattice.w[q] *
                        potential_a[s] * potential_b[neighbor];
                    const double b_to_a =
                        -config_.interaction_strength * lattice.w[q] *
                        potential_b[s] * potential_a[neighbor];
                    const std::array<int, 3> direction{
                        lattice.cx[q], lattice.cy[q], lattice.cz[q]};
                    for (int axis = 0; axis < 3; ++axis) {
                        const double c = static_cast<double>(direction[axis]);
                        force_a_[axis][s] += a_to_b * c;
                        force_b_[axis][neighbor] -= a_to_b * c;
                        force_b_[axis][s] += b_to_a * c;
                        force_a_[axis][neighbor] -= b_to_a * c;
                    }
                }
            }
        }
    }
    for (std::size_t s = 0; s < rho_.size(); ++s) {
        for (int axis = 0; axis < 3; ++axis) {
            interaction_force_balance_[axis] +=
                force_a_[axis][s] + force_b_[axis][s];
        }
    }

    // x 方向开放边界外采用零法向梯度虚拟储液层。
    if (open) {
        for (int z = 0; z < nz_; ++z) {
            for (int y = 0; y < ny_; ++y) {
                for (int x = 0; x < nx_; ++x) {
                    const std::size_t s = scalar_index(x, y, z);
                    if (geometry_cells_[s] != GeometryCell::Inlet &&
                        geometry_cells_[s] != GeometryCell::Outlet) {
                        continue;
                    }
                    for (int q = 1; q < q_; ++q) {
                        const int gx = x + lattice.cx[q];
                        const int gy = y + lattice.cy[q];
                        const int gz = z + lattice.cz[q];
                        if (!is_outside(gx, gy, gz) || gy < 0 || gy >= ny_ ||
                            gz < 0 || gz >= nz_) {
                            continue;
                        }
                        const std::size_t ghost =
                            scalar_index(std::clamp(gx, 0, nx_ - 1), gy, gz);
                        if (solid_[ghost]) {
                            continue;
                        }
                        const double fa =
                            -config_.interaction_strength * lattice.w[q] *
                            potential_a[s] * potential_b[ghost];
                        const double fb =
                            -config_.interaction_strength * lattice.w[q] *
                            potential_b[s] * potential_a[ghost];
                        force_a_[0][s] += fa * lattice.cx[q];
                        force_a_[1][s] += fa * lattice.cy[q];
                        force_a_[2][s] += fa * lattice.cz[q];
                        force_b_[0][s] += fb * lattice.cx[q];
                        force_b_[1][s] += fb * lattice.cy[q];
                        force_b_[2][s] += fb * lattice.cz[q];
                    }
                }
            }
        }
    }

    const double wetting_bias =
        config_.wall_adhesion_strength *
        std::cos(config_.contact_angle_degrees * pi / 180.0);

    detail::parallel_for(nz_,config_.threads,[&](int z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    continue;
                }
                std::array<double, 3> wall_normal{};
                for (int q = 1; q < q_; ++q) {
                    const int wx = x + lattice.cx[q];
                    const int wy = y + lattice.cy[q];
                    const int wz = z + lattice.cz[q];
                    if (is_outside(wx, wy, wz) ||
                        !solid_[scalar_index(wx, wy, wz)]) {
                        continue;
                    }
                    wall_normal[0] += lattice.w[q] * lattice.cx[q];
                    wall_normal[1] += lattice.w[q] * lattice.cy[q];
                    wall_normal[2] += lattice.w[q] * lattice.cz[q];
                }
                const double psi_a = potential_a[s];
                const double psi_b = potential_b[s];
                const double total_rho = std::max(rho_[s], min_density);
                for (int axis = 0; axis < 3; ++axis) {
                    force_a_[axis][s] +=
                        wetting_bias * psi_a * wall_normal[axis];
                    force_b_[axis][s] -=
                        wetting_bias * psi_b * wall_normal[axis];
                }

                if (config_.bottom_wall_repulsion_strength > 0.0 &&
                    config_.bottom_wall_repulsion_range > 0) {
                    const int distance = y - config_.bottom_wall_thickness;
                    if (distance >= 0 &&
                        distance < config_.bottom_wall_repulsion_range) {
                        const double fraction =
                            1.0 - static_cast<double>(distance) /
                                      config_.bottom_wall_repulsion_range;
                        const double saturation = rho_a_[s] / total_rho;
                        if (saturation > 0.08) {
                            force_a_[1][s] +=
                                config_.bottom_wall_repulsion_strength *
                                fraction * fraction * saturation * psi_a;
                        }
                    }
                }
            }
        }
    });
}

void TwoPhaseSolver3D::compute_forces(bool initializing, bool open) {
    if (initializing) limited_cells_ = 0;
    for (int axis = 0; axis < 3; ++axis) {
        std::fill(force_a_[axis].begin(), force_a_[axis].end(), 0.0);
        std::fill(force_b_[axis].begin(), force_b_[axis].end(), 0.0);
        interaction_force_balance_[axis] = 0.0;
    }
    if (config_.phase_model == TwoPhaseModel::ShanChen) compute_shan_chen_forces(open);
    const std::array<double, 3> body_force{
        config_.body_force_x, config_.body_force_y, config_.body_force_z};
    detail::parallel_for(nz_,config_.threads,[&](int z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) continue;
                const double total_rho = std::max(rho_[s], min_density);
                for (int axis = 0; axis < 3; ++axis) {
                    force_a_[axis][s] += body_force[axis] * rho_a_[s] / total_rho;
                    force_b_[axis][s] += body_force[axis] * rho_b_[s] / total_rho;
                }

                detail::PhaseCell cell{rho_a_[s], rho_b_[s], {velocity_[0][s], velocity_[1][s], velocity_[2][s]},
                    {force_a_[0][s], force_a_[1][s], force_a_[2][s]}, {force_b_[0][s], force_b_[1][s], force_b_[2][s]}};
                const bool prescribed = initializing || (open &&
                    config_.open_boundary == OpenBoundaryModel::Legacy &&
                    geometry_cells_[s] == GeometryCell::Inlet);
                cell.center_velocity(config_, porosity_[s], prescribed);
                for (int k = 0; k < 3; ++k) {
                    velocity_[k][s] = cell.u[k];
                    force_a_[k][s] = cell.force_a[k];
                    force_b_[k][s] = cell.force_b[k];
                }
                if (prescribed) {
                    const auto base = dist_index(x, y, z, 0);
                    detail::subtract_half_source(fa_.data() + base, detail::guo_source3d(config_.lattice_model,
                        velocity_[0][s], velocity_[1][s], velocity_[2][s],
                        force_a_[0][s], force_a_[1][s], force_a_[2][s]), q_);
                    detail::subtract_half_source(fb_.data() + base, detail::guo_source3d(config_.lattice_model,
                        velocity_[0][s], velocity_[1][s], velocity_[2][s],
                        force_b_[0][s], force_b_[1][s], force_b_[2][s]), q_);
                }
            }
        }
    });
}

void TwoPhaseSolver3D::collide(bool open) {
    const detail::ColorGrid colors{nx_, ny_, nz_, rho_a_, rho_b_, solid_, geometry_cells_,
                                   open, config_.contact_angle_degrees * pi / 180.0};
    const auto& lattice = lattice3d(config_.lattice_model);
    const auto phase_cell=[&](std::size_t i) {
        return detail::PhaseCell{rho_a_[i], rho_b_[i], {velocity_[0][i], velocity_[1][i], velocity_[2][i]},
            {force_a_[0][i], force_a_[1][i], force_a_[2][i]}, {force_b_[0][i], force_b_[1][i], force_b_[2][i]}};
    };
    limited_by_plane_.resize(nz_);
    detail::parallel_for(nz_,config_.threads,[&](int z) {
        std::size_t limited=0;
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    continue;
                }
#ifdef LBM_AVX2
                if (config_.cpu_kernel==CpuKernel::AVX2 && nx_-x>=4 && detail::fluid_block(&solid_[s])) {
                    const detail::PhaseCell cells[]{phase_cell(s),phase_cell(s+1),phase_cell(s+2),phase_cell(s+3)};
                    const auto base=dist_index(x,y,z,0);
                    limited+=detail::collide_four(config_,colors,x,y,z,cells,fa_.data()+base,fb_.data()+base);
                    x+=3;
                    continue;
                }
#endif
                const auto cell=phase_cell(s);
                if (config_.phase_model == TwoPhaseModel::ColorGradient) {
                    const auto base = dist_index(x, y, z, 0);
                    const auto gradient = colors.gradient(lattice, x, y, z);
                    limited += detail::collide_color(config_, lattice, cell, gradient,
                        fa_.data() + base, fb_.data() + base);
                    continue;
                }
                detail::D3Population population_a{};
                detail::D3Population population_b{};
                for (int q = 0; q < q_; ++q) {
                    population_a[q] = fa_[dist_index(x, y, z, q)];
                    population_b[q] = fb_[dist_index(x, y, z, q)];
                }
                const detail::D3Population source_a = detail::guo_source3d(
                    config_.lattice_model,
                    velocity_[0][s],
                    velocity_[1][s],
                    velocity_[2][s],
                    force_a_[0][s],
                    force_a_[1][s],
                    force_a_[2][s]);
                const detail::D3Population source_b = detail::guo_source3d(
                    config_.lattice_model,
                    velocity_[0][s],
                    velocity_[1][s],
                    velocity_[2][s],
                    force_b_[0][s],
                    force_b_[1][s],
                    force_b_[2][s]);
                const auto v = cell.equilibrium_velocity(lattice3d(config_.lattice_model),
                    population_a.data(), config_.tau_a, config_.tau_b);
                detail::collide_population3d(
                    config_.lattice_model,
                    population_a,
                    rho_a_[s],
                    v[0], v[1], v[2],
                    config_.tau_a,
                    config_.collision_model,
                    config_.mrt,
                    source_a,
                    1.0 / config_.tau_a);
                detail::collide_population3d(
                    config_.lattice_model,
                    population_b,
                    rho_b_[s],
                    v[0], v[1], v[2],
                    config_.tau_b,
                    config_.collision_model,
                    config_.mrt,
                    source_b,
                    1.0 / config_.tau_b);
                limited += detail::limit_populations(
                    q_, population_a.data(), population_b.data(), rho_a_[s]);
                for (int q = 0; q < q_; ++q) {
                    fa_[dist_index(x, y, z, q)] = population_a[q];
                    fb_[dist_index(x, y, z, q)] = population_b[q];
                }
            }
        }
        limited_by_plane_[z]=limited;
    });
    limited_cells_=0;
    for (auto count:limited_by_plane_) limited_cells_+=count;
}

void TwoPhaseSolver3D::recolor() {
    if (config_.recoloring_strength <= 0.0) {
        return;
    }
    const auto& lattice = lattice3d(config_.lattice_model);
    // 伪势已用完；迁移前复用同一缓冲区暂存相场。
    auto* phase=fa_next_.data();
    for (std::size_t s = 0; s < rho_.size(); ++s) {
        if (!solid_[s]) {
            phase[s] =
                (rho_a_[s] - rho_b_[s]) / std::max(rho_[s], min_density);
        }
    }

    detail::parallel_for(nz_,config_.threads,[&](int z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const std::size_t s = scalar_index(x, y, z);
                if (solid_[s]) {
                    continue;
                }
                std::array<double, 3> gradient{};
                for (int q = 1; q < q_; ++q) {
                    const int gx = x + lattice.cx[q];
                    const int gy = y + lattice.cy[q];
                    const int gz = z + lattice.cz[q];
                    if (is_outside(gx, gy, gz)) {
                        continue;
                    }
                    const std::size_t neighbor = scalar_index(gx, gy, gz);
                    if (solid_[neighbor]) {
                        continue;
                    }
                    gradient[0] +=
                        lattice.w[q] * (phase[neighbor] - phase[s]) * lattice.cx[q];
                    gradient[1] +=
                        lattice.w[q] * (phase[neighbor] - phase[s]) * lattice.cy[q];
                    gradient[2] +=
                        lattice.w[q] * (phase[neighbor] - phase[s]) * lattice.cz[q];
                }
                const auto base = dist_index(x, y, z, 0);
                detail::recolor_cell(lattice, fa_.data() + base, fb_.data() + base,
                    rho_a_[s], rho_b_[s], gradient, config_.recoloring_strength);
            }
        }
    });
}

void TwoPhaseSolver3D::stream() {
    const auto& lattice = lattice3d(config_.lattice_model);
    // 每个流体分布恰由上游格点或本格点反弹覆盖；固体分布不参与求矩。
    detail::parallel_for(nz_,config_.threads,[&](int z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                if (solid_[scalar_index(x, y, z)]) {
                    continue;
                }
                for (int q = 0; q < q_; ++q) {
                    const int dx = x + lattice.cx[q];
                    const int dy = y + lattice.cy[q];
                    const int dz = z + lattice.cz[q];
                    if (is_outside(dx, dy, dz) ||
                        solid_[scalar_index(dx, dy, dz)]) {
                        const std::size_t target =
                            dist_index(x, y, z, lattice.opposite[q]);
                        fa_next_[target] = fa_[dist_index(x, y, z, q)];
                        fb_next_[target] = fb_[dist_index(x, y, z, q)];
                    } else {
                        const std::size_t target = dist_index(dx, dy, dz, q);
                        fa_next_[target] = fa_[dist_index(x, y, z, q)];
                        fb_next_[target] = fb_[dist_index(x, y, z, q)];
                    }
                }
            }
        }
    });
    fa_.swap(fa_next_);
    fb_.swap(fb_next_);
}

void TwoPhaseSolver3D::apply_geometry_boundaries() {
    if (!geometry_initialized_) {
        return;
    }
    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const GeometryCell cell =
                    geometry_cells_[scalar_index(x, y, z)];
                if (cell != GeometryCell::Inlet && cell != GeometryCell::Outlet) continue;
                if (config_.open_boundary == OpenBoundaryModel::VelocityPressure) {
                    const bool inlet = cell == GeometryCell::Inlet;
                    const auto base = dist_index(x, y, z, 0);
                    if (porosity_[scalar_index(x, y, z)] < config_.free_flow_porosity)
                        throw std::invalid_argument("velocityPressure requires free-flow boundary cells.");
                    const auto source = scalar_index(inlet ? x+1 : x-1, y, z);
                    detail::color_boundary(lattice3d(config_.lattice_model), fa_, fb_, base,
                        inlet, config_.rho_high/(config_.rho_high+config_.rho_low), config_.outlet_density,
                        {config_.body_force_x, config_.body_force_y, config_.body_force_z},
                        {config_.inlet_velocity, inlet ? 0 : velocity_[1][source], inlet ? 0 : velocity_[2][source]});
                    continue;
                }
                if (cell == GeometryCell::Inlet) {
                    set_equilibrium_cell(
                        x,
                        y,
                        z,
                        config_.rho_high,
                        config_.rho_low,
                        config_.inlet_velocity,
                        0.0,
                        0.0);
                } else if (cell == GeometryCell::Outlet) {
                    for (int q = 0; q < q_; ++q) {
                        fa_[dist_index(x, y, z, q)] =
                            fa_[dist_index(nx_ - 2, y, z, q)];
                        fb_[dist_index(x, y, z, q)] =
                            fb_[dist_index(nx_ - 2, y, z, q)];
                    }
                }
            }
        }
    }
}

bool TwoPhaseSolver3D::is_outside(int x, int y, int z) const {
    return x < 0 || x >= nx_ || y < 0 || y >= ny_ || z < 0 || z >= nz_;
}

FoamSnapshot TwoPhaseSolver3D::openfoam_snapshot() const {
    FoamSnapshot snapshot;
    snapshot.nx = nx_;
    snapshot.ny = ny_;
    snapshot.nz = nz_;
    snapshot.two_dimensional = false;
    snapshot.two_phase = true;
    snapshot.interaction_strength = config_.phase_model == TwoPhaseModel::ShanChen
        ? config_.interaction_strength : 0.0;
    snapshot.cells.resize(rho_.size());
    for (std::size_t i = 0; i < snapshot.cells.size(); ++i) {
        auto& cell = snapshot.cells[i];
        cell.solid = solid_[i] != 0;
        cell.rho = rho_[i];
        cell.velocity = {velocity_[0][i], velocity_[1][i], velocity_[2][i]};
        cell.rho_a = rho_a_[i];
        cell.rho_b = rho_b_[i];
        cell.porosity = porosity_[i];
        if (geometry_cells_.size() == snapshot.cells.size()) {
            cell.boundary = geometry_cells_[i] == GeometryCell::Inlet ? 1 :
                            (geometry_cells_[i] == GeometryCell::Outlet ? 2 : 0);
        }
    }
    return snapshot;
}

void TwoPhaseSolver3D::initialize_fields(const FoamSnapshot& input) {
    validate_initial_snapshot(input);
    if (input.nx != nx_ || input.ny != ny_ || input.nz != nz_ ||
        input.two_phase != true || input.two_dimensional != false ||
        input.cells.size() != rho_.size())
        throw std::invalid_argument("Imported fields do not match solver dimensions/model.");
    geometry_cells_.resize(input.cells.size());
    geometry_initialized_ = true;
    for (int z = 0; z < nz_; ++z) {
        for (int y = 0; y < ny_; ++y) {
            for (int x = 0; x < nx_; ++x) {
                const auto i = scalar_index(x, y, z);
                const auto& cell = input.cells[i];
                solid_[i] = cell.solid ? 1 : 0;
                geometry_cells_[i] = cell.solid ? GeometryCell::Solid :
                    (cell.boundary == 1 ? GeometryCell::Inlet :
                     (cell.boundary == 2 ? GeometryCell::Outlet : GeometryCell::Fluid));
                porosity_[i] = cell.solid ? 0.0 : cell.porosity;
                set_equilibrium_cell(x, y, z, cell.rho_a, cell.rho_b,
                    cell.velocity[0], cell.velocity[1], cell.velocity[2]);
            }
        }
    }
    compute_forces(true, true);
}

} // namespace lbm
