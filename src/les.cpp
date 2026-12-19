#include "les.hpp"
#include "parallel.hpp"

#include <algorithm>
#include <limits>

namespace lbm::detail {
namespace {
using Vector=std::array<double,3>;
using Tensor=std::array<Vector,3>;

struct Stencil {
    std::array<int,3> n;
    std::array<bool,3> wrap;
    const std::vector<std::uint8_t>& solid;
    std::array<const std::vector<double>*,3> u;
    const SinglePhaseOptions& flow;
    const std::vector<WallNode>& walls;
    int dim() const { return u[2]?3:2; }

    int neighbor(int id,int axis,int offset) const {
        const int stride=axis==0?1:(axis==1?n[0]:n[0]*n[1]);
        int pos=(id/stride)%n[axis]+offset;
        if (pos<0 || pos>=n[axis]) {
            if (!wrap[axis]) return -1;
            offset+=pos<0?n[axis]:-n[axis];
        }
        return id+stride*offset;
    }

    bool side(int id,int axis) const {
        if (axis==0 || flow.lateral==LateralBoundary::NoSlip) return false;
        const int pos=axis==1?(id/n[0])%n[1]:id/(n[0]*n[1]);
        return pos==0 || pos==n[axis]-1;
    }

    Tensor gradient(int id) const {
        Tensor g{};
        for (int k=0;k<dim();++k) {
            const int a=neighbor(id,k,-1), b=neighbor(id,k,1);
            for (int j=0;j<dim();++j) {
                const auto& v=*u[j];
                // 开口用单边差分。半格固壁通过镜像速度施加无滑移，滑移面只反转法向。
                auto sample=[&](int r) {
                    if (!solid[r]) return v[r];
                    // 壁面模型直接传递切应力，不再用无滑移镜像重复引入切向剪切。
                    if (side(r,k) || (k==1 && flow.wall_model==WallModel::Spalding))
                        return j==k?-v[id]:v[id];
                    const auto wall=walls.empty()?v[r]:walls[r].velocity[j];
                    return 2*wall-v[id];
                };
                if (a>=0 && b>=0) g[j][k]=0.5*(sample(b)-sample(a));
                else if (a>=0) g[j][k]=v[id]-sample(a);
                else if (b>=0) g[j][k]=sample(b)-v[id];
            }
        }
        return g;
    }
};

Tensor symmetric(const Tensor& g,int dim,bool traceless) {
    Tensor s{};
    const double mean=traceless?(g[0][0]+g[1][1]+g[2][2])/dim:0;
    for (int i=0;i<dim;++i) for (int j=0;j<dim;++j)
        s[i][j]=0.5*(g[i][j]+g[j][i])-(i==j?mean:0);
    return s;
}

double contract(const Tensor& a,const Tensor& b) {
    double value=0;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j) value+=a[i][j]*b[i][j];
    return value;
}

// 3^d 盒式测试滤波；固体和域外不参与平均，剩余权重重新归一化。
double dynamic_coefficient(const Stencil& grid,int id,const LesWorkspace& workspace) {
    const int d=grid.dim(), depth=d==3?1:0;
    Tensor uu{},s{},product{};
    Vector u{};
    int count=0;
    for (int dz=-depth;dz<=depth;++dz) {
        const int z=grid.neighbor(id,2,dz);
        if (z<0) continue;
        for (int dy=-1;dy<=1;++dy) {
            const int y=grid.neighbor(z,1,dy);
            if (y<0) continue;
            for (int dx=-1;dx<=1;++dx) {
                const int r=grid.neighbor(y,0,dx);
                if (r<0 || grid.solid[r]) continue;
                ++count;
                const auto& sr=workspace.strain[r];
                const double norm=workspace.magnitude[r];
                for (int i=0;i<d;++i) {
                    const double vi=(*grid.u[i])[r];
                    u[i]+=vi;
                    for (int j=0;j<d;++j) {
                        uu[i][j]+=vi*(*grid.u[j])[r];
                        s[i][j]+=sr[i][j];
                        product[i][j]+=norm*sr[i][j];
                    }
                }
            }
        }
    }
    Tensor L{},M{};
    for (int i=0;i<d;++i) for (int j=0;j<d;++j) {
        s[i][j]/=count;
        L[i][j]=uu[i][j]/count-(u[i]/count)*(u[j]/count);
    }
    const double magnitude=std::sqrt(2*contract(s,s));
    for (int i=0;i<d;++i) for (int j=0;j<d;++j)
        M[i][j]=2*(product[i][j]/count-9*magnitude*s[i][j]);
    L=symmetric(L,d,true);
    M=symmetric(M,d,true);
    const double mm=contract(M,M);
    const double cap=grid.flow.smagorinsky;
    return mm<1.e-30?0:std::clamp(contract(L,M)/mm,0.,cap*cap);
}

// 半格壁面起算的网格路径距离，只用于近壁阻尼，不替代曲面格链交点。
std::vector<double> wall_distance(const Stencil& grid) {
    std::vector<double> distance(grid.solid.size(),std::numeric_limits<double>::infinity());
    std::vector<int> queue;
    for (int id=0;id<static_cast<int>(distance.size());++id) {
        if (!grid.solid[id]) continue;
        if (grid.side(id,1) || (grid.dim()==3 && grid.side(id,2))) continue;
        queue.push_back(id);
        distance[id]=-0.5;
    }
    for (std::size_t k=0;k<queue.size();++k) {
        const int i=queue[k];
        for (int axis=0;axis<grid.dim();++axis) for (int sign:{-1,1}) {
            const int j=grid.neighbor(i,axis,sign);
            if (j<0 || grid.solid[j] || distance[j]<=distance[i]+1) continue;
            distance[j]=distance[i]+1;
            queue.push_back(j);
        }
    }
    return distance;
}

void evaluate(std::vector<double>& nu,const Stencil& grid,double tau,int threads,LesWorkspace& workspace) {
    const auto& o=grid.flow;
    if (o.les==LesModel::None) { nu.clear(); return; }
    nu.resize(grid.solid.size());
    const int n=static_cast<int>(nu.size()),d=grid.dim();
    const bool dynamic=o.les==LesModel::DynamicSmagorinsky;
    auto& strain=workspace.strain;
    const int rows=n/grid.n[0];
    if (dynamic) {
        // 每个应变张量和模长可被相邻的多个测试滤波窗口复用。
        strain.resize(n);
        workspace.magnitude.resize(n);
        parallel_for(rows,threads,[&](int row) {
            for (int i=row*grid.n[0];i<(row+1)*grid.n[0];++i) {
                if (grid.solid[i]) continue;
                strain[i]=symmetric(grid.gradient(i),d,false);
                workspace.magnitude[i]=std::sqrt(2*contract(strain[i],strain[i]));
            }
        });
    }
    // grid() 可暴露可写掩膜，按内容和周期方向判定缓存是否仍然有效。
    if (o.wall_damping && (workspace.wrap!=grid.wrap || workspace.solid!=grid.solid)) {
        workspace.distance=wall_distance(grid);
        workspace.wrap=grid.wrap;
        workspace.solid=grid.solid;
    }
    const auto& distance=workspace.distance;
    parallel_for(rows,threads,[&](int row) {
      for (int id=row*grid.n[0];id<(row+1)*grid.n[0];++id) {
        if (grid.solid[id]) { nu[id]=0; continue; }
        const auto g=dynamic?Tensor{}:grid.gradient(id);
        const auto s=dynamic?Tensor{}:symmetric(g,d,false);
        const double ss=dynamic?0:contract(s,s);
        const double magnitude=dynamic?workspace.magnitude[id]:std::sqrt(2*ss);
        if (o.les==LesModel::WALE) {
            // WALE 使用 G*G 的对称无迹部分，不是 G 与其转置的乘积。
            Tensor square{};
            for (int i=0;i<d;++i) for (int j=0;j<d;++j)
                for (int k=0;k<d;++k) square[i][j]+=g[i][k]*g[k][j];
            const auto sd=symmetric(square,3,true);
            const double dd=contract(sd,sd);
            const double denom=ss*ss*std::sqrt(ss)+dd*std::sqrt(std::sqrt(dd));
            nu[id]=denom>0?o.wale*o.wale*dd*std::sqrt(dd)/denom:0;
        } else {
            const double coefficient=dynamic?dynamic_coefficient(grid,id,workspace):o.smagorinsky*o.smagorinsky;
            nu[id]=coefficient*magnitude;
        }
        if (o.wall_damping && std::isfinite(distance[id])) {
            // 局部剪切估计摩擦速度，给混合长度施加 Van Driest 型限制。
            const double yplus=distance[id]*std::sqrt(magnitude*3/(tau-0.5));
            const double damping=-std::expm1(-yplus/26);
            nu[id]*=damping*damping;
        }
        if (!std::isfinite(nu[id])) throw std::runtime_error("Non-finite LES viscosity");
      }
    });
}
} // namespace

void eddy_viscosity(std::vector<double>& nu,const Grid& g,const SinglePhaseOptions& o,
                    const std::vector<WallNode>& walls,double tau,bool periodic,int threads,LesWorkspace& workspace) {
    evaluate(nu,{{g.nx,g.ny,1},{periodic||o.periodic_x,periodic,false},g.solid,
                 {&g.ux,&g.uy,nullptr},o,walls},tau,threads,workspace);
}
void eddy_viscosity(std::vector<double>& nu,const Grid3D& g,const SinglePhaseOptions& o,
                    const std::vector<WallNode>& walls,double tau,bool periodic,int threads,LesWorkspace& workspace) {
    evaluate(nu,{{g.nx,g.ny,g.nz},{periodic||o.periodic_x,periodic,periodic||o.periodic_z},g.solid,
                 {&g.ux,&g.uy,&g.uz},o,walls},tau,threads,workspace);
}
} // namespace lbm::detail
