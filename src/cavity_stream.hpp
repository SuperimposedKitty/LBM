#pragma once

#include "lbm/lattice3d.hpp"

#include <cstddef>

namespace lbm::detail {

// 普通迁移与半格反弹二选一，每个目标流体分布只有一个写入者。
// 连续的格点共享同一格链方向，在 x 方向逐格判断是否穿过固壁。
template<int Width,class GridType>
inline void stream_cavity(GridType& g,const Lattice3DDescriptor& l,int x,int y,int z,int depth,
                          int q,const double* values,double lid_velocity) {
    const int dy=y+l.cy[q], dz=z+l.cz[q];
    const bool in_plane=dy>=0 && dy<g.ny && dz>=0 && dz<depth;
    const auto base=(static_cast<std::size_t>(z)*g.ny+y)*g.nx+x;
    for (int k=0;k<Width;++k) {
        const int dx=x+k+l.cx[q];
        const bool inside=in_plane && dx>=0 && dx<g.nx;
        if (inside) {
            const auto dst=(static_cast<std::size_t>(dz)*g.ny+dy)*g.nx+dx;
            if (!g.solid[dst]) {
                g.f_next[dst*l.q+q]=values[k];
                continue;
            }
        }
        const double cu=l.cx[q]*(inside && dy==g.ny-1 ? lid_velocity : 0.0);
        const double correction=2*l.w[q]*g.rho[base+k]*cu/l.cs2;
        g.f_next[(base+k)*l.q+l.opposite[q]]=values[k]-correction;
    }
}
} // namespace lbm::detail
