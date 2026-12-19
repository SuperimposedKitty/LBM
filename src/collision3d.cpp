#include "lbm/collision3d.hpp"
#include "advanced_collision.hpp"
#include "collision_moments.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace lbm::detail {
namespace {

constexpr double cs2 = Lattice3DDescriptor::cs2;
constexpr double cs4 = cs2 * cs2;

void validate_rate(double value, const char* name) {
    if (!std::isfinite(value) || value <= 0.0 || value >= 2.0) {
        throw std::invalid_argument(std::string(name) + " must be in the range (0, 2).");
    }
}

} // namespace

void validate_collision_parameters3d(
    CollisionModel model, double tau, const MrtRelaxationRates3D& rates) {
    if (model != CollisionModel::MRT && model != CollisionModel::BGK &&
        model != CollisionModel::Regularized && model != CollisionModel::CentralMoment &&
        model != CollisionModel::Cumulant) {
        throw std::invalid_argument("Unknown collision model.");
    }
    if (!std::isfinite(tau) || tau <= 0.5) {
        throw std::invalid_argument("Three-dimensional relaxation time must be greater than 0.5.");
    }
    if (model == CollisionModel::MRT) {
        validate_rate(rates.bulk, "Three-dimensional MRT bulk relaxation rate");
        validate_rate(rates.kinetic, "Three-dimensional MRT kinetic relaxation rate");
    }
}

double equilibrium3d(
    Lattice3DModel model,
    int direction,
    double rho,
    double ux,
    double uy,
    double uz) {
    const auto& lattice = lattice3d(model);
    if (direction < 0 || direction >= lattice.q) {
        throw std::out_of_range("Three-dimensional lattice direction is out of range.");
    }
    const double cu = static_cast<double>(lattice.cx[direction]) * ux +
                      static_cast<double>(lattice.cy[direction]) * uy +
                      static_cast<double>(lattice.cz[direction]) * uz;
    const double u2 = ux * ux + uy * uy + uz * uz;
    return lattice.w[direction] * rho *
           (1.0 + cu / cs2 + 0.5 * cu * cu / cs4 - 0.5 * u2 / cs2);
}

D3Population equilibrium_population3d(
    Lattice3DModel model, double rho, double ux, double uy, double uz) {
    const auto& lattice = lattice3d(model);
    D3Population result{};
    for (int q = 0; q < lattice.q; ++q) {
        result[q] = equilibrium3d(model, q, rho, ux, uy, uz);
    }
    return result;
}

D3Population guo_source3d(
    Lattice3DModel model,
    double ux,
    double uy,
    double uz,
    double fx,
    double fy,
    double fz) {
    const auto& lattice = lattice3d(model);
    D3Population source{};
    if (fx==0 && fy==0 && fz==0) return source;
    for (int q = 0; q < lattice.q; ++q) {
        const double cx = static_cast<double>(lattice.cx[q]);
        const double cy = static_cast<double>(lattice.cy[q]);
        const double cz = static_cast<double>(lattice.cz[q]);
        const double cu = cx * ux + cy * uy + cz * uz;
        const double term_x = (cx - ux) / cs2 + cu * cx / cs4;
        const double term_y = (cy - uy) / cs2 + cu * cy / cs4;
        const double term_z = (cz - uz) / cs2 + cu * cz / cs4;
        source[q] = lattice.w[q] * (term_x * fx + term_y * fy + term_z * fz);
    }
    return source;
}

void collide_population3d(
    Lattice3DModel lattice_model,
    D3Population& population,
    double rho,
    double ux,
    double uy,
    double uz,
    double tau,
    CollisionModel collision_model,
    const MrtRelaxationRates3D& rates,
    const D3Population& source,
    double momentum_relaxation) {
    validate_collision_parameters3d(collision_model, tau, rates);
    const auto& lattice = lattice3d(lattice_model);
    if (collision_model==CollisionModel::CentralMoment || collision_model==CollisionModel::Cumulant) {
        collide_central(lattice,population.data(),source.data(),rho,{ux,uy,uz},tau,
                        collision_model==CollisionModel::Cumulant);
        return;
    }
    const D3Population equilibrium_values =
        equilibrium_population3d(lattice_model, rho, ux, uy, uz);
    const double shear_rate = 1.0 / tau;

    if (collision_model == CollisionModel::BGK || collision_model == CollisionModel::Regularized) {
        if (collision_model==CollisionModel::Regularized) regularize_boundary(population,lattice);
        const double force_factor = 1.0 - 0.5 * shear_rate;
        for (int q = 0; q < lattice.q; ++q) {
            population[q] += -shear_rate * (population[q] - equilibrium_values[q]) +
                             force_factor * source[q];
        }
        return;
    }

    D3Population non_equilibrium{};
    for (int q = 0; q < lattice.q; ++q) {
        non_equilibrium[q] = population[q] - equilibrium_values[q];
    }
    const auto non_equilibrium_modes =
        moments::decompose_modes(lattice, non_equilibrium);
    // 无体力时无需对全零源项做五组 Hermite 投影。
    if (std::all_of(source.begin(),source.begin()+lattice.q,[](double v){return v==0;})) {
        for (int q=0;q<lattice.q;++q)
            population[q]=equilibrium_values[q]+relaxed_mode(non_equilibrium_modes,q,
                momentum_relaxation,rates.bulk,shear_rate,rates.kinetic,false);
        return;
    }
    const auto source_modes = moments::decompose_modes(lattice, source);

    for (int q = 0; q < lattice.q; ++q) {
        population[q] =
            equilibrium_values[q] +
            relaxed_mode(
                non_equilibrium_modes,
                q,
                momentum_relaxation,
                rates.bulk,
                shear_rate,
                rates.kinetic,
                false) +
            relaxed_mode(
                source_modes,
                q,
                momentum_relaxation,
                rates.bulk,
                shear_rate,
                rates.kinetic,
                true);
    }
}

} // namespace lbm::detail
