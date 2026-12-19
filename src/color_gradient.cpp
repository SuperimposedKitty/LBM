#include "color_gradient.hpp"

namespace lbm::detail {
namespace {

double dot(const PhaseVector& a, const PhaseVector& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

} // namespace

void color_boundary(const Lattice3DDescriptor& l, std::vector<double>& fa,
                    std::vector<double>& fb, std::size_t base,
                    bool inlet, double inlet_alpha, double outlet_density,
                    const PhaseVector& force, const PhaseVector& velocity) {
    D3Population total{};
    for (int q = 0; q < l.q; ++q) total[q] = fa[base+q] + fb[base+q];
    SinglePhaseOptions options;
    options.outlet_density = outlet_density;
    options.force_density = force;
    reconstruct_x_boundary(total, l, options, inlet, velocity);
    double alpha = inlet_alpha;
    if (!inlet) {
        const auto upstream = base - l.q;
        double a = 0, b = 0;
        for (int q = 0; q < l.q; ++q) {
            a += fa[upstream+q];
            b += fb[upstream+q];
        }
        if (!valid_phase_densities(a,b)) throw std::runtime_error("Invalid phase density near outlet");
        alpha = a / (a+b);
    }
    for (int q = 0; q < l.q; ++q) {
        fa[base+q] = alpha * total[q];
        fb[base+q] = total[q] - fa[base+q];
    }
}

PhaseVector ColorGrid::gradient(const Lattice3DDescriptor& l, int x, int y, int z) const {
    const auto index = [&](int i, int j, int k) {
        return (static_cast<std::size_t>(k)*ny + j)*nx + i;
    };
    const auto phase = [&](std::size_t s) { return (a[s] - b[s]) / (a[s] + b[s]); };
    const auto s = index(x,y,z);
    const double center = phase(s);
    PhaseVector g{}, wall{};
    for (int q = 1; q < l.q; ++q) {
        int i = x + l.cx[q];
        const int j = y + l.cy[q], k = z + l.cz[q];
        // 开口外侧沿法向延拓相场；无掩膜的封闭外边界也视为固壁。
        if ((i < 0 || i >= nx) && open &&
            (boundary[s] == GeometryCell::Inlet || boundary[s] == GeometryCell::Outlet))
            i = x;
        const bool blocked = i < 0 || i >= nx || j < 0 || j >= ny || k < 0 || k >= nz ||
                             solid[index(i,j,k)];
        const double weight = l.w[q] / l.cs2;
        const double scale = blocked ? weight : weight * (phase(index(i,j,k)) - center);
        auto& v = blocked ? wall : g;
        v[0] += scale * l.cx[q];
        v[1] += scale * l.cy[q];
        v[2] += scale * l.cz[q];
    }

    // 壁面法向指向固体，颜色法向从 B 指向 A。保留切向朝向。
    const double length = std::sqrt(dot(wall,wall));
    if (length <= 1.e-12) return g;
    for (auto& value : wall) value /= length;
    const double normal = dot(g,wall);
    PhaseVector tangent{};
    for (int k = 0; k < 3; ++k) tangent[k] = g[k] - normal*wall[k];
    const double t = std::sqrt(dot(tangent,tangent));
    if (t <= 1.e-12) return g;
    // 靠壁的梯度模板缺少指向固体的格链。按可用切向二阶矩恢复切向导数，
    // 再由几何角度推算法向分量；接近平行壁面时限制病态放大。
    for (auto& value : tangent) value /= t;
    double moment = 0;
    for (int q = 1; q < l.q; ++q) {
        const int i = x + l.cx[q], j = y + l.cy[q], k = z + l.cz[q];
        if (i < 0 || i >= nx || j < 0 || j >= ny || k < 0 || k >= nz ||
            solid[index(i,j,k)]) continue;
        const double ct = l.cx[q]*tangent[0] + l.cy[q]*tangent[1] + l.cz[q]*tangent[2];
        moment += l.w[q] * ct * ct / l.cs2;
    }
    const double norm = std::min(2*std::sqrt(dot(g,g)), t/std::max(moment*std::sin(angle), 1.e-12));
    for (int k = 0; k < 3; ++k)
        g[k] = norm * (std::cos(angle)*wall[k] + std::sin(angle)*tangent[k]);
    return g;
}

void perturb_color(const Lattice3DDescriptor& l, double* total, const PhaseVector& n,
                   double tension_delta, double shear_rate, double bulk_rate) {
    // 将 sigma*|grad(phi)|/2 * (nn - I) 投影到二阶 Hermite 基。
    // 投影的零阶和一阶矩均为零，不额外注入混合物质量或动量。
    const int dim = l.q == D2Q9::q ? 2 : 3;
    const double trace_mean = 1.0 / dim - 1;
    const double scale = tension_delta / (2 * l.cs2 * l.cs2);
    for (int q = 0; q < l.q; ++q) {
        const double x = l.cx[q], y = l.cy[q], z = l.cz[q];
        const double c2 = x*x + y*y + z*z;
        const double cn = x*n[0] + y*n[1] + z*n[2];
        const double deviator = cn*cn - c2/dim;
        const double volume = trace_mean * (c2 - dim*l.cs2);
        total[q] += scale*l.w[q] * (shear_rate*deviator + bulk_rate*volume);
    }
}

} // namespace lbm::detail
