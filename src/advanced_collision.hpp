#pragma once

#include "lbm/single_phase.hpp"

namespace lbm::detail {

// 单相中心矩与累积量共享二阶更新。三阶及更高阶松弛率固定为 1，
// 因而不必显式计算碰撞前最终会被消去的高阶模态。
template<class T>
void central_transform(const Lattice3DDescriptor& l,T* f,const T* source,
                       T rho,const std::array<T,3>& u,T tau,bool cumulant) {
    const int dim=l.q==9?2:3;
    T xx=0, yy=0, zz=0, xy=0, xz=0, yz=0;
    for (int q=0; q<l.q; ++q) {
        // 两侧各加半步 Guo 源项，中心速度为物理速度。
        const T w=(f[q]+0.5*source[q])/rho;
        const T x=l.cx[q]-u[0], y=l.cy[q]-u[1], z=l.cz[q]-u[2];
        xx+=w*x*x; yy+=w*y*y; zz+=w*z*z;
        xy+=w*x*y; xz+=w*x*z; yz+=w*y*z;
    }
    const T mean=(xx+yy+zz)/dim;
    const T keep=1-1/tau;
    constexpr double sound_speed_squared=1./3;
    xx=sound_speed_squared+keep*(xx-mean); yy=sound_speed_squared+keep*(yy-mean); zz=sound_speed_squared+keep*(zz-mean);
    xy*=keep; xz*=keep; yz*=keep;

    // m[a+3b+9c] = <(cx-ux)^a (cy-uy)^b (cz-uz)^c>，按密度归一化。
    std::array<T,27> m{};
    m[0]=1; m[2]=xx; m[6]=yy; m[4]=xy;
    m[8]=sound_speed_squared*sound_speed_squared;
    if (dim==3) {
        m[18]=zz; m[10]=xz; m[12]=yz;
        m[20]=m[24]=sound_speed_squared*sound_speed_squared;
        m[26]=sound_speed_squared*sound_speed_squared*sound_speed_squared;
    }
    if (cumulant) {
        // 令三至六阶累积量为零后，用二阶累积量的全部配对重构高阶中心矩。
        m[8]=xx*yy+2*xy*xy; m[20]=xx*zz+2*xz*xz; m[24]=yy*zz+2*yz*yz;
        m[14]=xx*yz+2*xy*xz; m[16]=yy*xz+2*xy*yz; m[22]=zz*xy+2*xz*yz;
        m[26]=xx*yy*zz+2*(xx*yz*yz+yy*xz*xz+zz*xy*xy)+8*xy*xz*yz;
    }

    // 逐轴逆变换，位置 0/1/2 依次对应离散速度 0/+1/-1。
    const int count=dim==2?9:27;
    int stride=1;
    for (int k=0;k<dim;++k,stride*=3) {
        for (int base=0;base<count;base+=3*stride) for (int i=base;i<base+stride;++i) {
            const T j=m[i+stride]+u[k]*m[i];
            const T p=m[i+2*stride]+u[k]*(m[i+stride]+j);
            m[i]-=p;
            m[i+stride]=0.5*(p+j);
            m[i+2*stride]=0.5*(p-j);
        }
    }
    if (l.q==19) {
        // D3Q19 没有体对角方向。按容斥分配到面、轴和静止方向，保留全部二维边缘分布。
        for (int x:{1,2}) for (int y:{3,6}) for (int z:{9,18}) {
            const T v=m[x+y+z];
            m[x+y]+=v; m[x+z]+=v; m[y+z]+=v;
            m[x]-=v; m[y]-=v; m[z]-=v; m[0]+=v;
        }
    }
    const auto slot=[](int v){return v<0?2:v;};
    for (int q=0;q<l.q;++q) {
        const int i=slot(l.cx[q])+3*slot(l.cy[q])+9*slot(l.cz[q]);
        f[q]=rho*m[i]+0.5*source[q];
    }
}

inline void collide_central(const Lattice3DDescriptor& l,double* f,const double* source,
                            double rho,const std::array<double,3>& u,double tau,bool cumulant) {
    if (cumulant && l.q!=27) throw std::invalid_argument("Cumulant collision requires D3Q27.");
    if (!(rho>0) || !std::isfinite(rho)) throw std::runtime_error("Invalid central moment density");
    central_transform(l,f,source,rho,u,tau,cumulant);
}

} // namespace lbm::detail
