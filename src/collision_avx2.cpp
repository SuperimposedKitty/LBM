#include "collision_avx2.hpp"
#include "advanced_collision.hpp"
#include "cavity_stream.hpp"
#include "collision_moments.hpp"

#include <immintrin.h>

namespace lbm::detail {
namespace {

// 每个分量对应相邻的四个格点；向量内部从不水平求和。
struct Four {
    __m256d v;
    Four() = default;
    Four(double x) : v(_mm256_set1_pd(x)) {}
    Four(__m256d x) : v(x) {}
    friend bool isfinite(Four a) {
        const auto abs=_mm256_andnot_pd(_mm256_set1_pd(-0.0),a.v);
        return _mm256_movemask_pd(_mm256_cmp_pd(abs,_mm256_set1_pd(HUGE_VAL),_CMP_LT_OQ))==15;
    }
    friend bool operator>(Four a,double b) {
        return _mm256_movemask_pd(_mm256_cmp_pd(a.v,_mm256_set1_pd(b),_CMP_GT_OQ))==15;
    }
    Four& operator+=(Four b) { v=_mm256_add_pd(v,b.v); return *this; }
    Four& operator-=(Four b) { v=_mm256_sub_pd(v,b.v); return *this; }
    Four& operator*=(Four b) { v=_mm256_mul_pd(v,b.v); return *this; }
    friend Four operator+(Four a,Four b) { return _mm256_add_pd(a.v,b.v); }
    friend Four operator-(Four a,Four b) { return _mm256_sub_pd(a.v,b.v); }
    friend Four operator*(Four a,Four b) { return _mm256_mul_pd(a.v,b.v); }
    friend Four operator/(Four a,Four b) { return _mm256_div_pd(a.v,b.v); }
};

using Vector = std::array<Four,3>;
template<std::size_t N> using Block = std::array<Four,N>;

Four load(const double* p) { return _mm256_loadu_pd(p); }

// 4×4 转置：外部布局 f[格点][方向]，工作块 f[方向][格点]。末尾不足四个方向单独读写。
inline void transpose(__m256d a,__m256d b,__m256d c,__m256d d,
                      Four& x,Four& y,Four& z,Four& w) {
    const auto ab0=_mm256_unpacklo_pd(a,b), ab1=_mm256_unpackhi_pd(a,b);
    const auto cd0=_mm256_unpacklo_pd(c,d), cd1=_mm256_unpackhi_pd(c,d);
    x=_mm256_permute2f128_pd(ab0,cd0,0x20);
    y=_mm256_permute2f128_pd(ab1,cd1,0x20);
    z=_mm256_permute2f128_pd(ab0,cd0,0x31);
    w=_mm256_permute2f128_pd(ab1,cd1,0x31);
}

template<std::size_t N>
Block<N> pack(const double* f,int q) {
    Block<N> block{};
    int i=0;
    for (;i+3<q;i+=4)
        transpose(load(f+i).v,load(f+q+i).v,load(f+2*q+i).v,load(f+3*q+i).v,
                  block[i],block[i+1],block[i+2],block[i+3]);
    for (;i<q;++i)
        block[i]=_mm256_setr_pd(f[i],f[q+i],f[2*q+i],f[3*q+i]);
    return block;
}

template<std::size_t N>
void unpack(const Block<N>& block,int q,double* f) {
    int i=0;
    for (;i+3<q;i+=4) {
        Four a,b,c,d;
        transpose(block[i].v,block[i+1].v,block[i+2].v,block[i+3].v,a,b,c,d);
        _mm256_storeu_pd(f+i,a.v);
        _mm256_storeu_pd(f+q+i,b.v);
        _mm256_storeu_pd(f+2*q+i,c.v);
        _mm256_storeu_pd(f+3*q+i,d.v);
    }
    for (;i<q;++i) {
        double lane[4];
        _mm256_storeu_pd(lane,block[i].v);
        for (int k=0;k<4;++k) f[k*q+i]=lane[k];
    }
}

bool has_force(const Vector& force) {
    const auto bits=_mm256_or_pd(force[0].v,_mm256_or_pd(force[1].v,force[2].v));
    return !_mm256_testz_si256(_mm256_castpd_si256(bits),_mm256_castpd_si256(bits));
}

template<std::size_t N>
Block<N> guo(const Lattice3DDescriptor& l,const Vector& u,const Vector& force) {
    Block<N> source{};
    constexpr double c2=1./3, c4=c2*c2;
    for (int i=0;i<l.q;++i) {
        const double x=l.cx[i],y=l.cy[i],z=l.cz[i];
        Four cu=x*u[0]+y*u[1];
        if constexpr (N!=9) cu+=z*u[2];
        Four value=((x-u[0])/c2+cu*x/c4)*force[0]+((y-u[1])/c2+cu*y/c4)*force[1];
        if constexpr (N!=9) value+=((z-u[2])/c2+cu*z/c4)*force[2];
        source[i]=l.w[i]*value;
    }
    return source;
}

// 保持标量表达式的括号和运算次序。两相的平衡态速度 v 和 Guo 物理速度 u 不一定相同。
template<std::size_t N,class Config>
void collide(const Config& c,const Lattice3DDescriptor& l,Block<N>& f,Four rho,
             const Vector& v,const Vector& u,const Vector& force,Four tau,double momentum_rate=0) {
    if (!(tau>0.5) || !isfinite(tau)) throw std::invalid_argument("Invalid relaxation time in AVX2 collision");
    const bool forced=has_force(force);
    const auto source=forced?guo<N>(l,u,force):Block<N>{};
    if (c.collision_model==CollisionModel::CentralMoment || c.collision_model==CollisionModel::Cumulant) {
        if (!(rho>0) || !isfinite(rho)) throw std::runtime_error("Invalid central moment density");
        central_transform(l,f.data(),source.data(),rho,v,tau,c.collision_model==CollisionModel::Cumulant);
        return;
    }
    constexpr double c2=1./3, c4=c2*c2;
    Four u2=v[0]*v[0]+v[1]*v[1];
    if constexpr (N!=9) u2+=v[2]*v[2];
    Block<N> eq{};
    for (int i=0;i<l.q;++i) {
        Four cu=l.cx[i]*v[0]+l.cy[i]*v[1];
        if constexpr (N==9)
            eq[i]=l.w[i]*rho*(1+3*cu+4.5*cu*cu-1.5*u2);
        else {
            cu+=l.cz[i]*v[2];
            eq[i]=l.w[i]*rho*(1+cu/c2+0.5*cu*cu/c4-0.5*u2/c2);
        }
    }
    const Four shear=1/tau;
    if (c.collision_model==CollisionModel::BGK || c.collision_model==CollisionModel::Regularized) {
        if (c.collision_model==CollisionModel::Regularized) regularize_boundary(f,l);
        for (int i=0;i<l.q;++i) {
            const Four delta=shear*(f[i]-eq[i]);
            const Four applied=(1-0.5*shear)*source[i];
            if constexpr (N==9) f[i]=f[i]-delta+applied;
            else f[i]+=applied-delta;
        }
        return;
    }
    const auto& rates=c.mrt;
    if constexpr (N==9) {
        auto m=moments::to_moments(f);
        const auto meq=moments::to_moments(eq);
        const auto mf=moments::to_moments(source);
        const Block<9> r{0,rates.bulk,rates.energy,momentum_rate,rates.energy_flux,
                         momentum_rate,rates.energy_flux,shear,shear};
        for (int i=0;i<9;++i) {
            m[i]-=r[i]*(m[i]-meq[i]);
            m[i]+=(1-0.5*r[i])*mf[i];
        }
        f=moments::from_moments(m);
    } else {
        for (int i=0;i<l.q;++i) f[i]-=eq[i];
        const auto modes=moments::decompose_modes(l,f);
        for (int i=0;i<l.q;++i)
            f[i]=eq[i]+moments::relaxed_mode(modes,i,momentum_rate,rates.bulk,shear,rates.kinetic,false);
        if (forced) {
            const auto mf=moments::decompose_modes(l,source);
            for (int i=0;i<l.q;++i)
                f[i]+=moments::relaxed_mode(mf,i,momentum_rate,rates.bulk,shear,rates.kinetic,true);
        }
    }
}

template<std::size_t N,class GridType,class Config>
void single(GridType& g,const Config& c,const Lattice3DDescriptor& l,
            const double* nu,int x,int y,int z,StreamMode mode,double lid_velocity) {
    const std::size_t s=(static_cast<std::size_t>(z)*g.ny+y)*g.nx+x;
    double* const f=g.f.data()+s*l.q;
    auto block=pack<N>(f,l.q);
    const Four rho=load(&g.rho[s]);
    Vector u{load(&g.ux[s]),load(&g.uy[s]),0},force{};
    if constexpr (N!=9) u[2]=load(&g.uz[s]);
    for (int k=0;k<(N==9?2:3);++k)
        force[k]=c.flow.force_density[k]+rho*c.flow.acceleration[k];
    const Four tau=nu?c.tau+3*load(nu+s):Four(c.tau);
    collide(c,l,block,rho,u,u,force,tau);
    if (mode==StreamMode::Cavity) {
        int depth=1;
        if constexpr (N!=9) depth=g.nz;
        for (int i=0;i<l.q;++i) {
            double lane[4];
            _mm256_storeu_pd(lane,block[i].v);
            stream_cavity<4>(g,l,x,y,z,depth,i,lane,lid_velocity);
        }
        return;
    }
    if (mode==StreamMode::Masked) {
        unpack(block,l.q,f);
        return;
    }
    // 周期域保持碰撞与迁移融合。向量不跨行，只有最左或最右一格可能回绕。
    for (int i=0;i<l.q;++i) {
        const auto dy=g.wrap_y(y+l.cy[i]);
        int dz=0;
        if constexpr (N!=9) dz=g.wrap_z(z+l.cz[i]);
        double* row=g.f_next.data()+((static_cast<std::size_t>(dz)*g.ny+dy)*g.nx)*l.q+i;
        double lane[4];
        _mm256_storeu_pd(lane,block[i].v);
        for (int k=0;k<4;++k) row[g.wrap_x(x+k+l.cx[i])*l.q]=lane[k];
    }
}

template<class F>
Four gather(F component) {
    return _mm256_setr_pd(component(0),component(1),component(2),component(3));
}

template<std::size_t N,class Config>
std::size_t phases(const Config& c,const Lattice3DDescriptor& l,const ColorGrid& colors,
                   int x,int y,int z,const PhaseCell* cells,double* fa,double* fb) {
    auto a=pack<N>(fa,l.q), b=pack<N>(fb,l.q);
    const Four ra=gather([&](int i){return cells[i].a;});
    const Four rb=gather([&](int i){return cells[i].b;});
    Vector u{},force_a{},force_b{};
    for (int k=0;k<(N==9?2:3);++k) {
        u[k]=gather([&](int i){return cells[i].u[k];});
        force_a[k]=gather([&](int i){return cells[i].force_a[k];});
        force_b[k]=gather([&](int i){return cells[i].force_b[k];});
    }
    std::size_t limited=0;
    if (c.phase_model==TwoPhaseModel::ColorGradient) {
        for (int q=0;q<l.q;++q) a[q]+=b[q];
        Vector force{};
        for (int k=0;k<3;++k) force[k]=force_a[k]+force_b[k];
        const Four rho=ra+rb, alpha=ra/rho;
        const Four tau=alpha*c.tau_a+(1-alpha)*c.tau_b;
        collide(c,l,a,rho,u,u,force,tau);
        double total[4*N];
        unpack(a,l.q,total);
        for (int i=0;i<4;++i) {
            const auto gradient=colors.gradient(l,x+i,y,z);
            limited+=finish_color(c,l,cells[i],gradient,total+i*l.q,fa+i*l.q,fb+i*l.q);
        }
    } else {
        // 不等松弛时间修正只改变平衡速度，不改变 Guo 源项中的物理速度。
        Vector v=u;
        if (c.tau_a!=c.tau_b) {
            std::array<PhaseVector,4> eq{};
            for (int i=0;i<4;++i)
                eq[i]=cells[i].equilibrium_velocity(l,fa+i*l.q,c.tau_a,c.tau_b);
            for (int k=0;k<3;++k) v[k]=gather([&](int i){return eq[i][k];});
        }
        collide(c,l,a,ra,v,u,force_a,c.tau_a,1/c.tau_a);
        collide(c,l,b,rb,v,u,force_b,c.tau_b,1/c.tau_b);
        unpack(a,l.q,fa);
        unpack(b,l.q,fb);
        for (int i=0;i<4;++i)
            limited+=limit_populations(l.q,fa+i*l.q,fb+i*l.q,cells[i].a);
    }
    return limited;
}
} // namespace

void collide_four(Grid& g,const SolverConfig& c,const double* nu,int x,int y,StreamMode mode,double lid_velocity) {
    single<9>(g,c,flow_lattice2d(),nu,x,y,0,mode,lid_velocity);
}

void collide_four(Grid3D& g,const Solver3DConfig& c,const double* nu,int x,int y,int z,StreamMode mode,double lid_velocity) {
    single<27>(g,c,lattice3d(c.lattice_model),nu,x,y,z,mode,lid_velocity);
}

std::size_t collide_four(const TwoPhaseConfig& c,const ColorGrid& colors,int x,int y,
                         const PhaseCell* cells,double* fa,double* fb) {
    return phases<9>(c,flow_lattice2d(),colors,x,y,0,cells,fa,fb);
}

std::size_t collide_four(const TwoPhaseConfig3D& c,const ColorGrid& colors,int x,int y,int z,
                         const PhaseCell* cells,double* fa,double* fb) {
    return phases<27>(c,lattice3d(c.lattice_model),colors,x,y,z,cells,fa,fb);
}
} // namespace lbm::detail
