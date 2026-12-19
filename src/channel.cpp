#include "channel.hpp"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <stdexcept>

namespace lbm::detail {

void validate_channel(const FoamSnapshot& field) {
    if (field.two_dimensional || field.two_phase || field.ny<5 || !field.wall_links.empty())
        throw std::invalid_argument("Expected a three-dimensional single-phase plane channel");
    for (std::size_t i=0;i<field.cells.size();++i) {
        const auto& c=field.cells[i];
        const int y=static_cast<int>((i/field.nx)%field.ny);
        const bool wall=y==0 || y==field.ny-1;
        if (c.solid!=wall || c.obstacle || c.boundary || (wall && c.velocity!=std::array<double,3>{}))
            throw std::invalid_argument("Channel requires two stationary y walls and no openings or obstacles");
    }
}

double spalding_friction_velocity(double speed,double distance,double viscosity) {
    if (!(speed>=0 && distance>0 && viscosity>0) ||
        !std::isfinite(speed) || !std::isfinite(distance) || !std::isfinite(viscosity))
        throw std::invalid_argument("Invalid wall velocity, distance or viscosity");
    if (speed==0) return 0;
    // 以 u+ 为未知数求解 u+ y+(u+) = |U_t| y / nu。单调有根，二分不依赖上一步初值。
    constexpr double kappa=.41, E=9.8;
    const double re=speed*distance/viscosity;
    if (re<1.e-6) return std::sqrt(speed*viscosity/distance);
    double lo=0,hi=std::min(std::sqrt(re),100.);
    for (int i=0;i<36;++i) {
        const double u=.5*(lo+hi), a=kappa*u;
        const double y=u+(std::expm1(a)-a-a*a*(.5+a/6))/E;
        if (u*y<re) lo=u;
        else hi=u;
    }
    return speed/(.5*(lo+hi));
}

void apply_channel_stress(Grid3D& grid,double tau,int layer,BoundaryDiagnostics& diagnostics) {
    const auto& l=lattice3d(grid.lattice_model);
    const double nu=(tau-.5)/3;
    for (int y:{1,grid.ny-2}) {
        const int inward=y==1?1:-1;
        for (int z=0;z<grid.nz;++z) for (int x=0;x<grid.nx;++x) {
            const auto id=grid.scalar_index(x,y,z);
            // 速度在指定高度取样，切应力仍仅施加在壁面相邻层。
            const auto sample=grid.scalar_index(x,y+inward*(layer-1),z);
            const double ux=grid.ux[sample],uz=grid.uz[sample],speed=std::hypot(ux,uz);
            if (speed==0) continue;
            const double friction=spalding_friction_velocity(speed,layer-.5,nu);
            const double scale=grid.rho[id]*friction*friction/speed;
            const double tx=scale*ux,tz=scale*uz;
            // 先完成镜面迁移，再只校正射入流体的半空间。两种格子均有
            // sum(w cx^2)=sum(w cz^2)=1/18，奇次矩抵消，质量和法向动量不变。
            for (int q=1;q<l.q;++q) if (l.cy[q]==inward)
                grid.f_next[id*l.q+q]-=18*l.w[q]*(tx*l.cx[q]+tz*l.cz[q]);
            diagnostics.wall_force[0]+=tx;
            diagnostics.wall_force[2]+=tz;
        }
    }
}

void ChannelStatistics::begin(const Grid3D& g) {
    area_=g.nx*g.nz;
    planes_.resize(g.ny-2);
    // 统计窗口起点取首个采样步之前的物理动量。
    for (std::size_t i=0;i<g.rho.size();++i) if (!g.solid[i]) {
        start_momentum_+=g.rho[i]*g.ux[i];
        first_bulk_+=g.ux[i];
    }
    first_bulk_/=double(area_)*planes_.size();
    last_momentum_=start_momentum_;
}

void ChannelStatistics::observe(const Grid3D& g,const Solver3DConfig& config,
                                const BoundaryDiagnostics& boundary) {
    double mass=0,bulk=0,momentum=0;
    for (int z=0;z<g.nz;++z) for (int y=1;y<g.ny-1;++y) for (int x=0;x<g.nx;++x) {
        const auto id=g.scalar_index(x,y,z);
        const double u=g.ux[id],v=g.uy[id],w=g.uz[id];
        auto& p=planes_[y-1];
        // 按 x/z 平面与时间在线更新中心二阶矩，避免小脉动被两个大数相减淹没。
        const double count=double(steps_)*area_+z*g.nx+x+1;
        const double du=u-p.u,dv=v-p.v,dw=w-p.w;
        p.u+=du/count; p.v+=dv/count; p.w+=dw/count;
        p.uu+=du*(u-p.u); p.vv+=dv*(v-p.v); p.ww+=dw*(w-p.w);
        p.uv+=du*(v-p.v);
        mass+=g.rho[id];
        momentum+=g.rho[id]*u;
        bulk+=u;
    }
    const double cells=double(area_)*planes_.size();
    mass_sum_+=mass;
    const double drive=mass*config.flow.acceleration[0]+cells*config.flow.force_density[0];
    const double residual=momentum-last_momentum_-drive+boundary.wall_force[0];
    max_balance_error_=std::max(max_balance_error_,std::abs(residual));
    last_momentum_=momentum;
    drive_sum_+=drive;
    wall_sum_+=boundary.wall_force[0];
    last_bulk_=bulk/cells;
    ++steps_;
}

void ChannelStatistics::report(std::ostream& out,double tau) const {
    if (!steps_) return;
    const double n=double(steps_)*area_,h=.5*planes_.size(),nu=(tau-.5)/3;
    const double rho=mass_sum_/(2*h*n);
    const double friction=std::sqrt(std::abs(wall_sum_)/(2*n*rho));
    out << "channelSamples=" << steps_ << " wallShearLU=" << wall_sum_/(2*n)
        << " uTauLU=" << friction << " ReTau=" << h*friction/nu
        << " bulkChangeLU=" << last_bulk_-first_bulk_
        << " momentumChangeLU=" << last_momentum_-start_momentum_
        << " netImpulseLU=" << drive_sum_-wall_sum_
        << " maxMomentumResidualLU=" << max_balance_error_;
    if (drive_sum_!=0)
        out << " driveReTau=" << h*std::sqrt(std::abs(drive_sum_)/(2*n*rho))/nu
            << " wallToDrive=" << wall_sum_/drive_sum_;
    out << '\n';
    if (friction==0) return;
    out << "channelProfile: y/h y+ U+ rmsU+ rmsV+ rmsW+ minusUV+\n";
    for (std::size_t i=0;i<planes_.size();++i) {
        const auto& p=planes_[i];
        const auto rms=[&](double vv) {
            return std::sqrt(std::max(0.,vv/n))/friction;
        };
        out << "channelPlane " << (i+.5)/h << ' ' << (i+.5)*friction/nu << ' '
            << p.u/friction << ' ' << rms(p.uu) << ' ' << rms(p.vv) << ' '
            << rms(p.ww) << ' ' << -p.uv/(n*friction*friction) << '\n';
    }
}

} // namespace lbm::detail
