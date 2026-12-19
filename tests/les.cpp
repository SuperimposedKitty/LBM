#include "lbm/solver.hpp"
#include "lbm/solver3d.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace lbm;
void check(bool ok,const char* error) {
    if (!ok) throw std::runtime_error(error);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid configuration accepted");
}

template<class SolverType> void shear(SolverType& s) {
    s.initialize_shear_wave(.01,1);
    auto field=s.openfoam_snapshot();
    field.cells[0].velocity[0]=.023;
    check(std::abs(detail::velocity_derivative(field,0,1,0)-.01*std::sin(2*std::acos(-1.)/32))<1.e-13,
          "Output derivative missed periodic neighbor");
    const double mass=s.diagnostics().mass;
    s.run(80);
    const auto& g=s.grid();
    const double k=2*std::acos(-1.)/g.ny;
    double u=0;
    for (std::size_t i=0;i<g.ux.size();++i) u+=g.ux[i]*std::sin(k*((i/g.nx)%g.ny));
    const double nu=-std::log(2*u/(.01*g.ux.size()))/(80*k*k);
    check(std::abs(nu/.1-1)<.02,"Shear viscosity");
    check(std::abs(s.diagnostics().mass/mass-1)<1.e-12,"Periodic mass drift");
}

void collisions() {
    for (auto model:{CollisionModel::CentralMoment,CollisionModel::Regularized,CollisionModel::Cumulant}) {
        if (model!=CollisionModel::Cumulant) {
            SolverConfig config;
            config.collision_model=model;
            Solver s(6,32,config);
            shear(s);
        }
        for (auto lattice:{Lattice3DModel::D3Q19,Lattice3DModel::D3Q27}) {
            Solver3DConfig config;
            config.collision_model=model;
            config.lattice_model=lattice;
            if (model==CollisionModel::Cumulant && lattice==Lattice3DModel::D3Q19) {
                rejects([&]{ Solver3D s(6,32,4,config); });
                continue;
            }
            Solver3D s(6,32,4,config);
            shear(s);
            config.flow.acceleration={1.e-6,-2.e-6,3.e-6};
            Solver3D forced(5,5,5,config);
            forced.initialize_shear_wave(0,1);
            forced.run(12);
            const auto& g=forced.grid();
            // 初始分布已减半步源项，物理速度应恰好累积 12 步加速度。
            check(std::abs(g.rho[0]-1)<1.e-12 && std::abs(g.ux[0]-12.e-6)<1.e-12 &&
                  std::abs(g.uy[0]+24.e-6)<1.e-12 && std::abs(g.uz[0]-36.e-6)<1.e-12,
                  "Guo force or collision conservation");
        }
    }
    SolverConfig invalid;
    invalid.collision_model=CollisionModel::Cumulant;
    rejects([&]{ Solver s(6,6,invalid); });
    // 非平衡剪切下，累积量重构的四阶中心矩应包含二阶配对。
    const auto model=Lattice3DModel::D3Q27;
    const auto& l=lattice3d(model);
    for (auto collision:{CollisionModel::CentralMoment,CollisionModel::Cumulant}) {
        auto f=detail::equilibrium_population3d(model,1,0,0,0);
        for (int q=0;q<l.q;++q) f[q]+=.09*l.w[q]*l.cx[q]*l.cy[q];
        detail::collide_population3d(model,f,1,0,0,0,.8,collision,{});
        double xy=0,xxyy=0;
        for (int q=0;q<l.q;++q) {
            const int a=l.cx[q]*l.cy[q];
            xy+=a*f[q]; xxyy+=a*a*f[q];
        }
        const double correction=collision==CollisionModel::Cumulant?2*xy*xy:0;
        check(std::abs(xy+.0025)<1.e-13 && std::abs(xxyy-1./9-correction)<1.e-13,
              "Fourth central moment closure");
    }
}

void viscosity() {
    FoamSnapshot field;
    field.nx=field.ny=12;
    field.cells.resize(144);
    for (int i=0;i<144;++i) {
        auto& c=field.cells[i];
        c.solid=i<12 || i>=132;
        if (!c.solid) c.velocity[0]=.003*(i/12-.5);
    }
    SolverConfig config;
    auto calculate=[&] {
        Solver s(12,12,config);
        s.initialize_fields(field);
        return s.openfoam_snapshot().nu_t;
    };
    check(calculate().empty(),"LES must remain opt-in");
    config.flow.les=LesModel::Smagorinsky;
    const auto nu=calculate();
    check(std::abs(nu[65]-.003*.16*.16)<1.e-14,"Linear shear Smagorinsky");
    config.flow.wall_damping=true;
    const auto damped=calculate();
    check(damped[17]>0 && damped[17]<damped[65] && damped[65]<nu[65],"Van Driest damping");
    config.flow.wall_damping=false;
    config.flow.les=LesModel::WALE;
    check(calculate()[65]<1.e-20,"WALE in parallel shear");
    for (int i=12;i<132;++i) field.cells[i].velocity[1]=.003*(i%12);
    check(calculate()[65]>0,"WALE strain response");
    config.flow.les=LesModel::DynamicSmagorinsky;
    for (int i=12;i<132;++i) field.cells[i].velocity[0]=.02*std::sin(i*.3);
    auto dynamic=calculate();
    check(*std::max_element(dynamic.begin(),dynamic.end())>0,"Dynamic model never active");
    config.flow.les=LesModel::Smagorinsky;
    const auto cap=calculate();
    for (int i=0;i<144;++i) check(dynamic[i]>=0 && dynamic[i]<=cap[i]+1.e-16,"Dynamic clipping");

    // 验证涡黏度进入碰撞，而非仅输出诊断场。
    Solver regular(8,32,{}), eddy(8,32,config);
    for (auto* s:{&regular,&eddy}) { s->initialize_shear_wave(.05,1); s->run(60); }
    check(eddy.diagnostics().max_speed<regular.diagnostics().max_speed,"Missing LES dissipation");
}

// 右行小振幅声脉冲，在压力波往返出口后测量原位置的反射幅值。
double reflection(OutletBoundary outlet,int layer=0) {
    FoamSnapshot f;
    f.nx=90; f.ny=8; f.cells.resize(f.nx*f.ny);
    for (int y=0;y<f.ny;++y) for (int x=0;x<f.nx;++x) {
        auto& c=f.cells[y*f.nx+x];
        if (!y || y==f.ny-1) { c.solid=true; continue; }
        c.boundary=x==0?1:(x==f.nx-1?2:0);
        const double drho=1.e-4*std::exp(-std::pow((x-55)/5.,2));
        c.rho+=drho;
        c.velocity[0]=drho/std::sqrt(3.);
    }
    SolverConfig config;
    config.flow.open_boundary=OpenBoundaryModel::VelocityPressure;
    config.flow.outlet=outlet;
    config.flow.lateral=LateralBoundary::Slip;
    config.flow.sponge_cells=layer;
    config.flow.sponge_strength=.25;
    config.flow.convection_speed=1/std::sqrt(3.);
    Solver s(f.nx,f.ny,config);
    s.initialize_fields(f);
    double peak=0;
    for (int t=1;t<=160;++t) {
        const double before=s.diagnostics().mass;
        s.step_masked_flow(0);
        check(std::abs(s.diagnostics().mass-before-s.boundary_diagnostics().mass_exchange)<1.e-10,
              "Open boundary mass balance");
        const auto& g=s.grid();
        const double rho=g.rho[g.scalar_index(55,3)];
        check(std::abs(rho-g.rho[g.scalar_index(55,1)])<1.e-12,"Slip broke uniformity");
        if (t>=90) peak=std::max(peak,std::abs(rho-1));
    }
    return peak;
}
} // namespace

int main() {
    try {
        collisions();
        viscosity();
        const double pressure=reflection(OutletBoundary::Pressure);
        const double low=reflection(OutletBoundary::Characteristic);
        const double conv=reflection(OutletBoundary::Convective);
        const double layer=reflection(OutletBoundary::Pressure,16);
        std::cout << "reflected rho: pressure=" << pressure << " characteristic=" << low
                  << " convective=" << conv << " sponge=" << layer << '\n';
        check(pressure>1.e-5 && low<.1*pressure && conv<.25*pressure && layer<.4*pressure,
              "Insufficient attenuation");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
