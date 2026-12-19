#include "lbm/solver3d.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {
constexpr double pi=3.14159265358979323846;

// 通道的 y 两侧各留一层固体，x、z 周期。涡衰减则三向周期。
lbm::FoamSnapshot initial_field(bool channel) {
    lbm::FoamSnapshot f;
    f.two_dimensional=false;
    f.nx=channel?48:20;
    f.ny=channel?26:20;
    f.nz=channel?24:20;
    f.cells.resize(f.nx*f.ny*f.nz);
    for (int k=0;k<f.nz;++k) for (int j=0;j<f.ny;++j) for (int i=0;i<f.nx;++i) {
        auto& c=f.cells[(k*f.ny+j)*f.nx+i];
        const double x=2*pi*i/f.nx, z=2*pi*k/f.nz;
        if (channel) {
            if (j==0 || j==f.ny-1) { c.solid=true; continue; }
            const double r=2*(j-0.5)/(f.ny-2)-1;
            // 叠加由横截面流函数产生的涡对和流向扰动，避免完全对称初态。
            const double a=1-r*r, b=0.007*(1+0.45*std::cos(x));
            c.velocity={0.055*std::pow(a,1./7)+0.009*a*std::cos(2*z),
                        b*a*a*(std::cos(z)+0.6*std::cos(3*z+x)),
                        b*4*r*a*f.nz/(pi*(f.ny-2))*(std::sin(z)+0.2*std::sin(3*z+x))};
        } else {
            const double y=2*pi*j/f.ny, u=0.045;
            c.velocity={u*std::sin(x)*std::cos(y)*std::cos(z),
                        -u*std::cos(x)*std::sin(y)*std::cos(z),0};
            c.rho=1+3*u*u/16*(std::cos(2*x)+std::cos(2*y))*(2+std::cos(2*z));
        }
    }
    return f;
}

void run(bool channel) {
    const char* name=channel?"channelLes3d":"taylorGreen3d";
    lbm::Solver3DConfig config;
    config.lattice_model=lbm::Lattice3DModel::D3Q27;
    config.collision_model=lbm::CollisionModel::Cumulant;
    config.tau=channel?0.5009:0.506;
    config.flow.les=channel?lbm::LesModel::DynamicSmagorinsky:lbm::LesModel::WALE;
    auto field=initial_field(channel);
    if (channel) {
        config.flow.periodic_x=config.flow.periodic_z=true;
        config.flow.wall_damping=true;
        const double half_width=0.5*(field.ny-2);
        // 按充分发展时的平均动量平衡设定驱动力；启动阶段实际壁面应力尚未平衡。
        const double u_tau=180*(config.tau-0.5)/(3*half_width);
        config.flow.acceleration[0]=u_tau*u_tau/half_width;
    }
    lbm::Solver3D solver(field.nx,field.ny,field.nz,config);
    if (channel) solver.initialize_fields(field);
    else solver.initialize_periodic_fields(field);
    const int interval=channel?120:40;
    const double initial_mass=solver.diagnostics().mass;
    double previous=0, initial_energy=0;
    lbm::OpenFoamWriter writer(lbm::openfoam_result_path(name),solver.openfoam_snapshot());
    for (int t=0;t<=12*interval;++t) {
        if (t>0) {
            if (channel) solver.step_masked_flow(0);
            else solver.step();
        }
        if (t%interval) continue;
        field=solver.openfoam_snapshot();
        double energy=0, transverse=0;
        int fluid=0;
        for (const auto& c:field.cells) if (!c.solid) {
            const auto& u=c.velocity;
            const double cross=u[1]*u[1]+u[2]*u[2];
            energy+=0.5*c.rho*(u[0]*u[0]+cross);
            transverse+=cross;
            ++fluid;
        }
        energy/=fluid;
        if (!t) initial_energy=energy;
        const auto diagnostics=solver.diagnostics();
        const double drift=diagnostics.mass/initial_mass-1;
        const double mach=std::sqrt(3.)*diagnostics.max_speed;
        const auto peak=*std::max_element(field.nu_t.begin(),field.nu_t.end());
        if (!(energy>0 && std::isfinite(energy) && std::abs(drift)<1.e-9 && peak>0 && mach<.2))
            throw std::runtime_error("Invalid kinetic energy, mass, Mach or LES viscosity");
        std::cout << name << " step=" << t << " meanEnergy=" << energy
                  << " transverseRms=" << std::sqrt(transverse/fluid)
                  << " maxNuT=" << peak << " massDrift=" << drift << " Ma=" << mach;
        if (t && !channel) std::cout << " decayRate=" << (previous-energy)/interval;
        std::cout << '\n';
        previous=energy;
        writer.write(t,field);
    }
    if (!channel && previous>=initial_energy)
        throw std::runtime_error("Taylor-Green kinetic energy did not decay");
}
} // namespace

int main() {
    try {
        std::cout << std::setprecision(10);
        run(false);
        run(true);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
