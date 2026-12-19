#pragma once

#include "lbm/single_phase.hpp"

namespace lbm::detail {

inline void validate_layer(const SinglePhaseOptions& o,int nx) {
    if (o.sponge_cells>0 && o.sponge_cells>=nx-1)
        throw std::invalid_argument("Sponge must leave at least two cells upstream");
}

inline double reservoir(const Lattice3DDescriptor& l,int q,double rho,double speed) {
    const double cu=l.cx[q]*speed;
    return rho*l.w[q]*(1+3*cu+4.5*cu*cu-1.5*speed*speed);
}

// 横向外边界的镜面反射保留切向位移；角点同时翻转两个法向分量。
inline int mirrored_direction(const Lattice3DDescriptor& l,int q,bool y,bool z) {
    for (int r=1;r<l.q;++r)
        if (l.cx[r]==l.cx[q] && l.cy[r]==(y?-l.cy[q]:l.cy[q]) && l.cz[r]==(z?-l.cz[q]:l.cz[q]))
            return r;
    throw std::logic_error("Missing specular lattice direction");
}

inline void scatter_side(const Lattice3DDescriptor& l,const SinglePhaseOptions& o,
                         int q,bool y,bool z,double outgoing,double speed,
                         double* target,BoundaryDiagnostics& diagnostics) {
    const int r=mirrored_direction(l,q,y,z);
    if (o.lateral==LateralBoundary::FarField) {
        const double incoming=reservoir(l,r,o.outlet_density,speed);
        target[r]+=incoming;
        diagnostics.mass_exchange+=incoming-outgoing;
    } else {
        target[r]+=outgoing;
        diagnostics.wall_force[1]+=(l.cy[q]-l.cy[r])*outgoing;
        diagnostics.wall_force[2]+=(l.cz[q]-l.cz[r])*outgoing;
    }
}

template<class Population>
void open_face(Population& f,const Lattice3DDescriptor& l,const SinglePhaseOptions& o,
               bool inlet,std::array<double,3> u,const double* previous,const double* upstream) {
    if (inlet || o.outlet==OutletBoundary::Pressure) {
        reconstruct_x_boundary(f,l,o,inlet,u);
    } else if (o.outlet==OutletBoundary::Convective) {
        // 迎风离散，上一层取本格点碰撞后分布，上游取刚迁移得到的分布。
        for (int q=0;q<l.q;++q)
            f[q]=(previous[q]+o.convection_speed*upstream[q])/(1+o.convection_speed);
    } else {
        // 线性化入射声学特征：rho*(ux-Uref)=cs*(rho-rhoRef)。
        // 与已知分布的质量/法向动量约束联立，保持同一半步力约定。
        const double cs=std::sqrt(l.cs2);
        double known=0;
        for (int q=0;q<l.q;++q) known+=(1+l.cx[q])*f[q];
        auto local=o;
        local.outlet_density=(known+0.5*o.force_density[0]+cs*o.outlet_density)/
                             (1+u[0]+cs-0.5*o.acceleration[0]);
        reconstruct_x_boundary(f,l,local,false,u);
        // 抑制低黏度时出口切向的高阶格点振荡，不改变刚重构的密度、动量和应力。
        regularize_boundary(f,l);
    }
}

inline void sponge(const SinglePhaseOptions& o,const Lattice3DDescriptor& l,int x,int nx,
                   double speed,double* f,BoundaryDiagnostics& diagnostics) {
    const double eta=double(x-(nx-1-o.sponge_cells)+1)/o.sponge_cells;
    const double blend=o.sponge_strength*eta*eta;
    for (int q=0;q<l.q;++q) {
        const double delta=blend*(reservoir(l,q,o.outlet_density,speed)-f[q]);
        f[q]+=delta;
        diagnostics.mass_exchange+=delta;
    }
}

} // namespace lbm::detail
