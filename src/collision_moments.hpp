#pragma once

#include "lbm/lattice3d.hpp"

namespace lbm::detail::moments {

// T 可以是单个 double 或四格宽的双精度向量；两个内核严格沿相同的方向次序求和。
template<class T>
std::array<T,9> to_moments(const std::array<T,9>& f) {
    // Lallemand-Luo 正交矩基，方向顺序与 D2Q9::cx/cy 完全一致。
    return {
        f[0] + f[1] + f[2] + f[3] + f[4] + f[5] + f[6] + f[7] + f[8],
        -4.0 * f[0] - f[1] - f[2] - f[3] - f[4] +
            2.0 * (f[5] + f[6] + f[7] + f[8]),
        4.0 * f[0] - 2.0 * (f[1] + f[2] + f[3] + f[4]) +
            f[5] + f[6] + f[7] + f[8],
        f[1] - f[3] + f[5] - f[6] - f[7] + f[8],
        -2.0 * f[1] + 2.0 * f[3] + f[5] - f[6] - f[7] + f[8],
        f[2] - f[4] + f[5] + f[6] - f[7] - f[8],
        -2.0 * f[2] + 2.0 * f[4] + f[5] + f[6] - f[7] - f[8],
        f[1] - f[2] + f[3] - f[4],
        f[5] - f[6] + f[7] - f[8],
    };
}

template<class T>
std::array<T,9> from_moments(const std::array<T,9>& m) {
    constexpr double one_over_36 = 1.0 / 36.0;
    return {
        (4.0 * m[0] - 4.0 * m[1] + 4.0 * m[2]) * one_over_36,
        (4.0 * m[0] - m[1] - 2.0 * m[2] + 6.0 * m[3] - 6.0 * m[4] +
         9.0 * m[7]) * one_over_36,
        (4.0 * m[0] - m[1] - 2.0 * m[2] + 6.0 * m[5] - 6.0 * m[6] -
         9.0 * m[7]) * one_over_36,
        (4.0 * m[0] - m[1] - 2.0 * m[2] - 6.0 * m[3] + 6.0 * m[4] +
         9.0 * m[7]) * one_over_36,
        (4.0 * m[0] - m[1] - 2.0 * m[2] - 6.0 * m[5] + 6.0 * m[6] -
         9.0 * m[7]) * one_over_36,
        (4.0 * m[0] + 2.0 * m[1] + m[2] + 6.0 * m[3] + 3.0 * m[4] +
         6.0 * m[5] + 3.0 * m[6] + 9.0 * m[8]) * one_over_36,
        (4.0 * m[0] + 2.0 * m[1] + m[2] - 6.0 * m[3] - 3.0 * m[4] +
         6.0 * m[5] + 3.0 * m[6] - 9.0 * m[8]) * one_over_36,
        (4.0 * m[0] + 2.0 * m[1] + m[2] - 6.0 * m[3] - 3.0 * m[4] -
         6.0 * m[5] - 3.0 * m[6] + 9.0 * m[8]) * one_over_36,
        (4.0 * m[0] + 2.0 * m[1] + m[2] + 6.0 * m[3] + 3.0 * m[4] -
         6.0 * m[5] - 3.0 * m[6] - 9.0 * m[8]) * one_over_36,
    };
}

constexpr double cs2 = Lattice3DDescriptor::cs2;
constexpr double cs4 = cs2 * cs2;

template<class T>
struct HermiteModes {
    std::array<T,27> density{};
    std::array<T,27> momentum{};
    std::array<T,27> bulk{};
    std::array<T,27> shear{};
    std::array<T,27> kinetic{};
};

template<class T>
HermiteModes<T> decompose_modes(const Lattice3DDescriptor& lattice, const std::array<T,27>& values) {
    HermiteModes<T> modes{};

    T density = 0.0;
    T jx = 0.0;
    T jy = 0.0;
    T jz = 0.0;
    for (int q = 0; q < lattice.q; ++q) {
        density += values[q];
        jx += static_cast<double>(lattice.cx[q]) * values[q];
        jy += static_cast<double>(lattice.cy[q]) * values[q];
        jz += static_cast<double>(lattice.cz[q]) * values[q];
    }

    std::array<T,27> second_order_remainder{};
    for (int q = 0; q < lattice.q; ++q) {
        const double cx = static_cast<double>(lattice.cx[q]);
        const double cy = static_cast<double>(lattice.cy[q]);
        const double cz = static_cast<double>(lattice.cz[q]);
        modes.density[q] = lattice.w[q] * density;
        modes.momentum[q] = lattice.w[q] * (cx * jx + cy * jy + cz * jz) / cs2;
        second_order_remainder[q] = values[q] - modes.density[q] - modes.momentum[q];
    }

    T pxx = 0.0;
    T pyy = 0.0;
    T pzz = 0.0;
    T pxy = 0.0;
    T pxz = 0.0;
    T pyz = 0.0;
    for (int q = 0; q < lattice.q; ++q) {
        const double cx = static_cast<double>(lattice.cx[q]);
        const double cy = static_cast<double>(lattice.cy[q]);
        const double cz = static_cast<double>(lattice.cz[q]);
        pxx += second_order_remainder[q] * cx * cx;
        pyy += second_order_remainder[q] * cy * cy;
        pzz += second_order_remainder[q] * cz * cz;
        pxy += second_order_remainder[q] * cx * cy;
        pxz += second_order_remainder[q] * cx * cz;
        pyz += second_order_remainder[q] * cy * cz;
    }

    const T mean_normal = (pxx + pyy + pzz) / 3.0;
    const T dxx = pxx - mean_normal;
    const T dyy = pyy - mean_normal;
    const T dzz = pzz - mean_normal;
    for (int q = 0; q < lattice.q; ++q) {
        const double cx = static_cast<double>(lattice.cx[q]);
        const double cy = static_cast<double>(lattice.cy[q]);
        const double cz = static_cast<double>(lattice.cz[q]);
        const double qxx = cx * cx - cs2;
        const double qyy = cy * cy - cs2;
        const double qzz = cz * cz - cs2;
        const double scale = lattice.w[q] / (2.0 * cs4);
        modes.bulk[q] = scale * mean_normal * (qxx + qyy + qzz);
        modes.shear[q] =
            scale * (qxx * dxx + qyy * dyy + qzz * dzz +
                     2.0 * (cx * cy * pxy + cx * cz * pxz + cy * cz * pyz));
        modes.kinetic[q] =
            second_order_remainder[q] - modes.bulk[q] - modes.shear[q];
    }
    return modes;
}

template<class T>
T relaxed_mode(
    const HermiteModes<T>& modes,
    int q,
    double momentum_rate,
    double bulk_rate,
    T shear_rate,
    double kinetic_rate,
    bool source) {
    const double factor = source ? 0.5 : 1.0;
    return modes.density[q] +
           (1.0 - factor * momentum_rate) * modes.momentum[q] +
           (1.0 - factor * bulk_rate) * modes.bulk[q] +
           (1.0 - factor * shear_rate) * modes.shear[q] +
           (1.0 - factor * kinetic_rate) * modes.kinetic[q];
}

} // namespace lbm::detail::moments
