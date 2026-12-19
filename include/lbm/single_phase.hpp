#pragma once

#include "lbm/lattice.hpp"
#include "lbm/lattice3d.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace lbm {

enum class OpenBoundaryModel { Legacy, VelocityPressure };
enum class LesModel { None, Smagorinsky, WALE, DynamicSmagorinsky };
enum class LateralBoundary { NoSlip, Slip, FarField };
enum class OutletBoundary { Pressure, Convective, Characteristic };
enum class WallModel { None, Spalding };

struct SinglePhaseOptions {
    // 体积力 F 与加速度 a 分开给定，总力密度为 F + rho*a，均使用格子单位。
    std::array<double, 3> force_density{};
    std::array<double, 3> acceleration{};
    OpenBoundaryModel open_boundary = OpenBoundaryModel::Legacy;
    double outlet_density = 1.0;
    bool interpolated_walls = false;
    bool periodic_x = false;
    bool periodic_z = false;
    bool regularized_inlet = false; // 仅在速度入口重构后投影到二阶矩，默认保持原边界。
    LesModel les = LesModel::None;
    double smagorinsky = 0.16;
    double wale = 0.5;
    bool wall_damping = false;
    LateralBoundary lateral = LateralBoundary::NoSlip;
    OutletBoundary outlet = OutletBoundary::Pressure;
    double convection_speed = 0.05;
    int sponge_cells = 0;
    double sponge_strength = 0.05;
    WallModel wall_model = WallModel::None;
    int wall_sample_layer = 1; // 从两侧壁面分别向内数的流体层号
};

struct BoundaryDiagnostics {
    // 本步边界算子引起的质量增量；可与总质量变化直接核对。
    double mass_exchange = 0.0;
    double wall_mass_exchange = 0.0;
    std::array<double, 3> wall_force{};
    std::array<double, 3> obstacle_force{};
    std::size_t interpolation_fallbacks = 0;
    std::size_t surface_links = 0;
};

struct WallNode {
    double distance = 0.0;
    bool distance_known = false;
    bool obstacle = false;
    std::array<double, 3> velocity{};
    double inlet_scale = 1.0;
};

namespace detail {
// 周期流、方腔可直接写下一时间层；掩膜边界需要保留完整碰撞态。
enum class StreamMode { Periodic, Cavity, Masked };

struct LesWorkspace {
    std::vector<std::array<std::array<double,3>,3>> strain;
    std::vector<double> magnitude;
    std::vector<double> distance;
    std::vector<std::uint8_t> solid;
    std::array<bool,3> wrap{};
};

inline void validate_flow_options(const SinglePhaseOptions& o, bool two_d) {
    if (o.wall_sample_layer<1 || (o.wall_model==WallModel::None && o.wall_sample_layer!=1))
        throw std::invalid_argument("Invalid wall sample layer");
    if (o.wall_model==WallModel::Spalding &&
        (two_d || !o.periodic_x || !o.periodic_z || o.interpolated_walls ||
         o.lateral!=LateralBoundary::NoSlip || o.open_boundary!=OpenBoundaryModel::Legacy ||
         o.wall_damping || o.les==LesModel::None))
        throw std::invalid_argument("Spalding requires a 3D periodic LES channel without wall damping");
    if (!(o.smagorinsky>0 && o.smagorinsky<=1 && o.wale>0 && o.wale<=1) ||
        (o.wall_damping && o.les==LesModel::None))
        throw std::invalid_argument("Invalid LES coefficients or wall damping without LES");
    if (o.sponge_cells<0 || !(o.sponge_strength>0 && o.sponge_strength<=1) ||
        !(o.convection_speed>0 && o.convection_speed<=1))
        throw std::invalid_argument("Invalid sponge or convection settings");
    if ((o.outlet!=OutletBoundary::Pressure || o.sponge_cells ||
         o.lateral==LateralBoundary::FarField) && o.open_boundary!=OpenBoundaryModel::VelocityPressure)
        throw std::invalid_argument("Outlet and far-field options require velocityPressure");
    if (o.regularized_inlet && o.open_boundary!=OpenBoundaryModel::VelocityPressure)
        throw std::invalid_argument("Regularized inlet requires velocityPressure boundaries.");
    if (!std::isfinite(o.outlet_density) || o.outlet_density <= 0)
        throw std::invalid_argument("Outlet density must be positive and finite.");
    for (int d = 0; d < 3; ++d)
        if (!std::isfinite(o.force_density[d]) || !std::isfinite(o.acceleration[d]))
            throw std::invalid_argument("Single-phase force must be finite.");
    if (two_d && (o.force_density[2] != 0 || o.acceleration[2] != 0 || o.periodic_z))
        throw std::invalid_argument("D2Q9 cannot use z forcing/periodicity.");
}

inline std::array<double, 3> total_force(const SinglePhaseOptions& o, double rho) {
    return {o.force_density[0] + rho * o.acceleration[0],
            o.force_density[1] + rho * o.acceleration[1],
            o.force_density[2] + rho * o.acceleration[2]};
}

inline const Lattice3DDescriptor& flow_lattice2d() {
    static const auto descriptor = [] {
        Lattice3DDescriptor l;
        l.q = D2Q9::q;
        for (int q = 0; q < l.q; ++q) {
            l.cx[q] = D2Q9::cx[q]; l.cy[q] = D2Q9::cy[q];
            l.w[q] = D2Q9::w[q]; l.opposite[q] = D2Q9::opposite[q];
        }
        return l;
    }();
    return descriptor;
}

// 二阶 Hermite 投影保持原始零、一、二阶矩，仅去掉高阶非流体模态。
// 使用原始动量而非 rho*u，避免重复加入 Guo 半步力修正。
template <class Population>
void regularize_boundary(Population& f, const Lattice3DDescriptor& l) {
    using T=std::decay_t<decltype(f[0])>;
    using std::isfinite;
    T rho=0;
    std::array<T,3> j{};
    std::array<std::array<T,3>,3> second{};
    const int dimensions=l.q==D2Q9::q?2:3;
    for (int q=0; q<l.q; ++q) {
        if (!isfinite(f[q])) throw std::runtime_error("Non-finite population during regularization.");
        const std::array<int,3> c{l.cx[q],l.cy[q],l.cz[q]};
        rho+=f[q];
        for (int a=0; a<dimensions; ++a) {
            j[a]+=c[a]*f[q];
            for (int b=0; b<dimensions; ++b) second[a][b]+=c[a]*c[b]*f[q];
        }
    }
    if (!(rho>0) || !isfinite(rho)) throw std::runtime_error("Invalid density during regularization.");
    for (int a=0; a<dimensions; ++a) second[a][a]-=rho/3;
    for (int q=0; q<l.q; ++q) {
        const std::array<int,3> c{l.cx[q],l.cy[q],l.cz[q]};
        T value=rho;
        for (int a=0; a<dimensions; ++a) {
            value+=3*c[a]*j[a];
            for (int b=0; b<dimensions; ++b)
                value+=4.5*(c[a]*c[b]-(a==b?1.0/3:0))*second[a][b];
        }
        f[q]=l.w[q]*value;
    }
}

// 默认 Zou-He 型重构只补未知分布；可选入口投影会同时更新已知分布。
template <class Population>
void reconstruct_x_boundary(Population& f, const Lattice3DDescriptor& l,
                            const SinglePhaseOptions& o, bool inlet,
                            std::array<double, 3> u) {
    const int normal = inlet ? 1 : -1;
    double known = 0;
    for (int q = 0; q < l.q; ++q)
        if (l.cx[q] == 0) known += f[q];
        else if (l.cx[q] == -normal) known += 2 * f[q];
    double rho = o.outlet_density;
    if (inlet)
        rho = (known - 0.5 * normal * o.force_density[0]) /
              (1 - normal * u[0] + 0.5 * normal * o.acceleration[0]);
    else {
        const auto force = total_force(o, rho);
        u[0] = (normal * (rho - known) + 0.5 * force[0]) / rho;
    }
    if (!(rho > 0) || !std::isfinite(rho) || !std::isfinite(u[0]) || std::abs(u[0]) >= 0.5)
        throw std::runtime_error("Non-physical velocity/pressure boundary state.");
    const auto force = total_force(o, rho);
    std::array<double, 3> raw{u[0] - force[0] / (2*rho),
                              u[1] - force[1] / (2*rho),
                              u[2] - force[2] / (2*rho)};
    for (int q = 0; q < l.q; ++q)
        if (l.cx[q] == normal)
            f[q] = f[l.opposite[q]] + 6*l.w[q]*rho*
                (l.cx[q]*raw[0] + l.cy[q]*raw[1] + l.cz[q]*raw[2]);
    double jy = 0, jz = 0, sy = 0, sz = 0;
    for (int q = 0; q < l.q; ++q) {
        jy += l.cy[q]*f[q]; jz += l.cz[q]*f[q];
        if (l.cx[q] == normal) {
            sy += l.w[q]*l.cy[q]*l.cy[q];
            sz += l.w[q]*l.cz[q]*l.cz[q];
        }
    }
    for (int q = 0; q < l.q; ++q)
        if (l.cx[q] == normal) {
            if (sy > 0) f[q] += l.w[q]*l.cy[q]*(rho*raw[1]-jy)/sy;
            if (sz > 0) f[q] += l.w[q]*l.cz[q]*(rho*raw[2]-jz)/sz;
        }
    if (inlet && o.regularized_inlet) regularize_boundary(f,l);
}

inline double reflected_population(double outgoing, double opposite, double behind,
                                    double fraction, double wall_correction) {
    if (fraction < 0.5)
        return 2*fraction*outgoing + (1-2*fraction)*behind - wall_correction;
    return (outgoing + (2*fraction-1)*opposite - wall_correction)/(2*fraction);
}
} // namespace detail
} // namespace lbm
