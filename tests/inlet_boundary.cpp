#include "lbm/foam_case.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void check(bool ok,const char* message) {if (!ok) throw std::runtime_error(message);}
using Population=std::array<double,27>;
std::array<double,10> moments(const Population& f,const lbm::Lattice3DDescriptor& l) {
    std::array<double,10> m{};
    for (int q=0; q<l.q; ++q) {
        const double x=l.cx[q],y=l.cy[q],z=l.cz[q];
        const std::array<double,10> basis{1,x,y,z,x*x,y*y,z*z,x*y,x*z,y*z};
        for (int k=0; k<10; ++k) m[k]+=basis[k]*f[q];
    }
    return m;
}
void same_moments(const Population& a,const Population& b,const lbm::Lattice3DDescriptor& l) {
    const auto ma=moments(a,l),mb=moments(b,l);
    for (int k=0; k<10; ++k) check(std::abs(ma[k]-mb[k])<1e-12,"Regularization changed low-order moment");
}
void projection() {
    for (const auto* l:{&lbm::detail::flow_lattice2d(),&lbm::d3q19,&lbm::d3q27}) {
        Population f{};
        for (int q=0; q<l->q; ++q) f[q]=l->w[q]*(1+0.02*std::cos(1.7*q));
        const auto before=f;
        lbm::detail::regularize_boundary(f,*l);
        same_moments(before,f,*l);
        double changed=0; for (int q=0; q<l->q; ++q) changed+=std::abs(before[q]-f[q]);
        check(changed>1e-5,"Projection did not remove test high-order modes");
        const auto once=f;
        lbm::detail::regularize_boundary(f,*l);
        for (int q=0; q<l->q; ++q) check(std::abs(f[q]-once[q])<1e-14,"Projection is not idempotent");
        for (int q=0; q<l->q; ++q) {
            const double cu=l->cx[q]*0.02+l->cy[q]*0.003;
            f[q]=l->w[q]*1.2*(1+3*cu+4.5*cu*cu-1.5*(0.02*0.02+0.003*0.003));
        }
        const auto equilibrium=f;
        lbm::detail::regularize_boundary(f,*l);
        for (int q=0; q<l->q; ++q) check(std::abs(f[q]-equilibrium[q])<1e-14,"Projection changed equilibrium");
        for (bool forced:{false,true}) for (bool inlet:{false,true}) {
            lbm::SinglePhaseOptions o; o.open_boundary=lbm::OpenBoundaryModel::VelocityPressure;
            if (forced) {o.force_density={1e-5,-2e-5,l->q>9?3e-5:0}; o.acceleration={2e-5,1e-5,0};}
            const std::array<double,3> u{0.03,0.001,l->q>9?0.002:0};
            auto plain=before,filtered=before;
            lbm::detail::reconstruct_x_boundary(plain,*l,o,inlet,u);
            o.regularized_inlet=true;
            lbm::detail::reconstruct_x_boundary(filtered,*l,o,inlet,u);
            same_moments(plain,filtered,*l);
            if (!inlet) check(plain==filtered,"Inlet option changed pressure outlet");
            const auto m=moments(filtered,*l);
            const auto force=lbm::detail::total_force(o,m[0]);
            for (int a=inlet?0:1; a<3; ++a)
                check(std::abs((m[a+1]+force[a]/2)/m[0]-u[a])<1e-12,"Forced inlet physical momentum changed");
        }
    }
    lbm::SolverConfig invalid; invalid.flow.regularized_inlet=true;
    bool rejected=false;
    try {lbm::Solver s(6,6,invalid);} catch (const std::invalid_argument&) {rejected=true;}
    check(rejected,"Regularized legacy combination accepted");
}

template<class Solver> double evolve_channel(Solver& solver,const lbm::FoamSnapshot& s,double speed) {
    solver.initialize_fields(s);
    const double mass=solver.diagnostics().mass;
    double exchange=0;
    for (int t=0; t<4000; ++t) {
        solver.step_masked_flow(speed);
        const auto& d=solver.boundary_diagnostics(); exchange+=d.mass_exchange+d.wall_mass_exchange;
    }
    const auto current=solver.openfoam_snapshot();
    double error=0,norm=0;
    for (std::size_t i=0; i<s.cells.size(); ++i) if (!s.cells[i].solid) {
        const auto& cell=current.cells[i];
        check(std::isfinite(cell.rho) && cell.rho>0,"Open channel density invalid");
        if (s.cells[i].boundary==1)
            check(std::abs(cell.velocity[0]-speed*s.cells[i].inlet_scale)<1e-12 &&
                  std::abs(cell.velocity[1])<1e-12,"Inlet velocity not enforced");
        if (i%s.nx==static_cast<std::size_t>(s.nx/2)) {
            const double exact=s.cells[i].velocity[0];
            error+=std::pow(cell.velocity[0]-exact,2); norm+=exact*exact;
        }
    }
    const double relative=std::sqrt(error/norm);
    check(relative<0.03,"Open channel profile differs by more than 3 percent");
    check(std::abs(solver.diagnostics().mass-mass-exchange)<2e-8,"Boundary mass accounting failed");
    return relative;
}
void channels() {
    constexpr int h=8; constexpr double speed=0.01;
    for (int lattice:{9,19,27}) for (auto collision:{lbm::CollisionModel::MRT,lbm::CollisionModel::BGK}) {
        lbm::FoamSnapshot s; s.nx=32; s.ny=h+2; s.nz=lattice==9?1:4; s.two_dimensional=lattice==9;
        s.cells.resize(s.nx*s.ny*s.nz);
        for (int z=0; z<s.nz; ++z) for (int y=0; y<s.ny; ++y) for (int x=0; x<s.nx; ++x) {
            auto& cell=s.cells[(z*s.ny+y)*s.nx+x]; cell.solid=y==0 || y==s.ny-1;
            if (cell.solid) continue;
            const double eta=(y-0.5)/h;
            cell.inlet_scale=6*eta*(1-eta); cell.velocity[0]=speed*cell.inlet_scale;
            cell.boundary=x==0?1:(x==s.nx-1?2:0);
        }
        auto run=[&](bool regularized) {
            if (lattice==9) {
                lbm::SolverConfig c; c.tau=0.8; c.collision_model=collision;
                c.flow.open_boundary=lbm::OpenBoundaryModel::VelocityPressure; c.flow.regularized_inlet=regularized;
                lbm::Solver solver(s.nx,s.ny,c); return evolve_channel(solver,s,speed);
            } else {
                lbm::Solver3DConfig c; c.tau=0.8; c.collision_model=collision;
                c.lattice_model=lattice==19?lbm::Lattice3DModel::D3Q19:lbm::Lattice3DModel::D3Q27;
                c.flow.open_boundary=lbm::OpenBoundaryModel::VelocityPressure; c.flow.regularized_inlet=regularized;
                c.flow.periodic_z=true;
                lbm::Solver3D solver(s.nx,s.ny,s.nz,c); return evolve_channel(solver,s,speed);
            }
        };
        const double plain=run(false),filtered=run(true);
        std::cout << "Open channel Q=" << lattice << " collision=" << (collision==lbm::CollisionModel::MRT?"MRT":"BGK")
                  << " relativeL2(zouHe,regularized)=" << plain << ',' << filtered << '\n';
        check(filtered<=plain+1e-3,"Regularization degraded smooth-channel accuracy excessively");
    }
}

void pressure_diagnostics(bool three_d) {
    lbm::FoamCase c; c.steps=0; auto& s=c.initial;
    s.nx=s.ny=6; s.nz=three_d?4:1; s.two_dimensional=!three_d;
    s.units.si=true; s.units.density_scale=1000; s.units.length_step=0.1; s.units.time_step=0.01;
    s.units.reference_pressure=101325; s.units.kinematic_viscosity=0.01;
    s.spacing={0.1,0.1,0.1}; s.cells.resize(s.nx*s.ny*s.nz);
    for (int z=0; z<s.nz; ++z) for (int y=0; y<s.ny; ++y) for (int x=0; x<s.nx; ++x) {
        auto& cell=s.cells[(z*s.ny+y)*s.nx+x]; cell.boundary=x==0?1:(x==s.nx-1?2:0);
        if (x==0) cell.rho=1+(y%2?1:-1)*0.0001;
    }
    const auto r=lbm::run_foam_case(c,three_d?"inlet_diagnostic_test_3d":"inlet_diagnostic_test_2d");
    check(r.inlet_pressure_stencils==static_cast<std::size_t>(three_d?28:4),"Inlet stencil count incorrect");
    check(std::abs(r.inlet_pressure_second_difference-1000*100*0.0004/3)<1e-9,"Pressure second difference scaling incorrect");
    check(std::abs(r.pressure_min-s.units.pressure(0.9999))<1e-9 &&
          std::abs(r.pressure_max-s.units.pressure(1.0001))<1e-9,"Pressure extrema incorrect");
    for (int z=0; z<s.nz; ++z) {
        auto& gap=s.cells[(z*s.ny+2)*s.nx]; gap.solid=true; gap.boundary=0;
    }
    const auto gap=lbm::run_foam_case(c,three_d?"inlet_diagnostic_test_3d":"inlet_diagnostic_test_2d");
    check(gap.inlet_pressure_stencils==static_cast<std::size_t>(three_d?14:1),"Pressure stencil crossed solid gap");
    for (auto& cell:s.cells) {cell.boundary=0; cell.rho=1;}
    const auto no_inlet=lbm::run_foam_case(c,three_d?"inlet_diagnostic_test_3d":"inlet_diagnostic_test_2d");
    check(no_inlet.inlet_pressure_stencils==0,"No-inlet diagnostics fabricated stencils");
}
} // namespace

int main() {
    try {
        projection(); channels(); pressure_diagnostics(false); pressure_diagnostics(true);
        std::cout << "Regularized inlet moments, forcing, channels and pressure diagnostics passed\n";
        return 0;
    } catch (const std::exception& e) {std::cerr << e.what() << '\n'; return 1;}
}
