#include "lbm/foam_case.hpp"
#include "lbm/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace lbm;
void check(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Expected a solver error");
}

void compare(const FoamSnapshot& a,const FoamSnapshot& b) {
    check(a.cells.size()==b.cells.size() && a.nu_t==b.nu_t,"Grid or SGS mismatch");
    for (std::size_t i=0;i<a.cells.size();++i) {
        const auto& x=a.cells[i];
        const auto& y=b.cells[i];
        check(x.velocity==y.velocity && x.rho==y.rho && x.rho_a==y.rho_a && x.rho_b==y.rho_b,
              "Serial and parallel cell values differ");
    }
}

template<class S> void single(const S& a,const S& b) {
    check(a.grid().f==b.grid().f,"Populations differ");
    compare(a.openfoam_snapshot(),b.openfoam_snapshot());
    const auto& x=a.boundary_diagnostics();
    const auto& y=b.boundary_diagnostics();
    check(x.obstacle_force==y.obstacle_force && x.wall_force==y.wall_force &&
          x.mass_exchange==y.mass_exchange && x.wall_mass_exchange==y.wall_mass_exchange &&
          x.interpolation_fallbacks==y.interpolation_fallbacks && x.surface_links==y.surface_links,
          "Non-deterministic wall or flux diagnostics");
}

void periodic(int threads) {
    SolverConfig c;
    c.flow.acceleration[0]=1.e-6;
    c.cpu_kernel=CpuKernel::Scalar;
    Solver a(31,19,c);
    c.cpu_kernel=CpuKernel::Auto;
    c.threads=threads;
    Solver b(31,19,c);
    for (auto* s:{&a,&b}) s->initialize_shear_wave(.02,1);
    // 串行实例保留可写引用，始终重算宏观场；并行实例复用上一步结果。
    auto& writable=a.grid();
    for (int i=0;i<35;++i) { a.step(); b.step(); }
    single(a,b);
    writable.f[0]+=.001;
    b.grid().f[0]+=.001;
    a.step(); b.step();
    single(a,b);
    const double mass=a.diagnostics().mass;
    writable.f[0]+=.002;
    a.step();
    check(std::abs(a.diagnostics().mass-mass-.002)<1.e-10,"Mutable grid not refreshed");
    for (auto lattice:{Lattice3DModel::D3Q19,Lattice3DModel::D3Q27}) {
        Solver3DConfig d;
        d.lattice_model=lattice;
        d.cpu_kernel=CpuKernel::Scalar;
        Solver3D x(17,15,9,d);
        d.cpu_kernel=CpuKernel::Auto;
        d.threads=threads;
        Solver3D y(17,15,9,d);
        x.grid();
        for (auto* s:{&x,&y}) {
            s->initialize_shear_wave(.03,1);
            s->run(23);
        }
        single(x,y);
        auto& g=y.grid();
        g.f[g.f.size()-1]=std::numeric_limits<double>::quiet_NaN();
        rejects([&]{y.step();});
    }
}

void single_boundaries(int threads) {
    SolverConfig c;
    c.flow.open_boundary=OpenBoundaryModel::VelocityPressure;
    c.flow.outlet=OutletBoundary::Characteristic;
    c.flow.sponge_cells=3;
    c.flow.les=LesModel::DynamicSmagorinsky;
    c.flow.wall_damping=true;
    c.cpu_kernel=CpuKernel::Scalar;
    Solver a(32,18,c);
    c.cpu_kernel=CpuKernel::Auto;
    c.threads=threads;
    Solver b(32,18,c);
    FoamSnapshot f;
    f.nx=32; f.ny=18; f.cells.resize(32*18);
    for (int j=0;j<f.ny;++j) for (int i=0;i<f.nx;++i) {
        auto& cell=f.cells[j*f.nx+i];
        cell.obstacle=i==13 && j>5 && j<12;
        cell.solid=j==0 || j==17 || cell.obstacle;
        if (!cell.solid) cell.boundary=i==0?1:(i==31?2:0);
    }
    for (auto* s:{&a,&b}) s->initialize_fields(f);
    a.grid();
    for (int i=0;i<35;++i) { a.step_masked_flow(.01); b.step_masked_flow(.01); }
    single(a,b);
    for (auto* s:{&a,&b}) {
        s->initialize_lid_driven_cavity(.01);
        s->run_lid_driven_cavity(8,.01);
        s->step_lid_driven_cavity(.025);
    }
    single(a,b);

    Solver3DConfig d;
    d.lattice_model=Lattice3DModel::D3Q27;
    d.collision_model=CollisionModel::Cumulant;
    d.flow.les=LesModel::WALE;
    d.cpu_kernel=CpuKernel::Scalar;
    Solver3D x(23,13,11,d);
    d.cpu_kernel=CpuKernel::Auto;
    d.threads=threads;
    Solver3D y(23,13,11,d);
    x.grid();
    for (auto* s:{&x,&y}) {
        s->initialize_lid_driven_cavity(.03);
        s->run_lid_driven_cavity(18,.03);
    }
    single(x,y);
}

void interpolated_obstacle(int threads) {
    FoamSnapshot f;
    f.nx=20; f.ny=11; f.nz=10;
    f.two_dimensional=false;
    f.cells.resize(f.nx*f.ny*f.nz);
    for (int z=0;z<f.nz;++z) for (int y=0;y<f.ny;++y) for (int x=0;x<f.nx;++x) {
        const auto i=static_cast<std::size_t>((z*f.ny+y)*f.nx+x);
        auto& cell=f.cells[i];
        const bool aligned=y>=4 && y<=6 && z>=3 && z<=6;
        cell.obstacle=x==7 && aligned;
        cell.solid=cell.obstacle || !y || !z || y==f.ny-1 || z==f.nz-1;
        if (cell.solid) continue;
        cell.boundary=x==0?1:(x==f.nx-1?2:0);
        if (aligned && (x==6 || x==8))
            f.wall_links.push_back({i, x==6 ? 1 : 2, x==6 ? .4 : .6});
    }
    Solver3DConfig d;
    d.lattice_model=Lattice3DModel::D3Q19;
    d.flow.interpolated_walls=true;
    d.flow.open_boundary=OpenBoundaryModel::VelocityPressure;
    d.cpu_kernel=CpuKernel::Scalar;
    Solver3D a(f.nx,f.ny,f.nz,d);
    d.cpu_kernel=CpuKernel::Auto;
    d.threads=threads;
    Solver3D b(f.nx,f.ny,f.nz,d);
    for (auto* s:{&a,&b}) {
        s->initialize_fields(f);
        for (int i=0;i<32;++i) s->step_masked_flow(.01);
        const auto& stats=s->boundary_diagnostics();
        check(stats.surface_links==f.wall_links.size() && stats.obstacle_force[0]!=0,
              "BFL links or obstacle force missing");
    }
    single(a,b);
}

// 初始静止流体经一次顶盖反弹，仅最上层流体获得 U_lid/3 的水平速度。
void cavity_first_step(int threads) {
    constexpr double lid=.03;
    const auto check_lid=[lid](const FoamSnapshot& f) {
        for (std::size_t i=0;i<f.cells.size();++i) {
            const auto& c=f.cells[i];
            if (c.solid) continue;
            const bool top=(i/f.nx)%f.ny==static_cast<std::size_t>(f.ny-2);
            check(std::abs(c.rho-1)<1.e-13 && std::abs(c.velocity[0]-(top?lid/3:0))<1.e-13 &&
                  std::abs(c.velocity[1])+std::abs(c.velocity[2])<1.e-13,"Invalid moving wall bounce-back");
        }
    };
    SolverConfig c;
    c.threads=threads;
    Solver a(13,8,c);
    a.initialize_lid_driven_cavity(lid);
    a.step_lid_driven_cavity(lid);
    check_lid(a.openfoam_snapshot());
    for (auto lattice:{Lattice3DModel::D3Q19,Lattice3DModel::D3Q27}) {
        Solver3DConfig d;
        d.lattice_model=lattice;
        d.threads=threads;
        Solver3D b(13,8,7,d);
        b.initialize_lid_driven_cavity(lid);
        b.step_lid_driven_cavity(lid);
        check_lid(b.openfoam_snapshot());
    }
}

// 短行、刚好四格和跨周期的尾块，逐方向与原标量碰撞对照。
void vector_tails() {
    for (auto model:{CollisionModel::MRT,CollisionModel::BGK,CollisionModel::Regularized,
                     CollisionModel::CentralMoment,CollisionModel::Cumulant}) {
        for (int width:{3,4,5,6,7,8,9}) {
            if (model!=CollisionModel::Cumulant) {
                SolverConfig c;
                c.collision_model=model;
                c.flow.force_density={2.e-6,-1.e-6,0};
                c.tau=.61;
                c.cpu_kernel=CpuKernel::Scalar;
                Solver a(width,11,c);
                c.cpu_kernel=CpuKernel::Auto;
                Solver b(width,11,c);
                for (auto* solver:{&a,&b}) {
                    solver->initialize_shear_wave(.02,1);
                    solver->run(5);
                }
                single(a,b);
            }
            for (auto lattice:{Lattice3DModel::D3Q19,Lattice3DModel::D3Q27}) {
                if (model==CollisionModel::Cumulant && lattice!=Lattice3DModel::D3Q27) continue;
                Solver3DConfig c;
                c.lattice_model=lattice;
                c.collision_model=model;
                c.tau=.59;
                c.flow.acceleration={1.e-6,-2.e-6,3.e-6};
                c.flow.les=LesModel::Smagorinsky;
                c.cpu_kernel=CpuKernel::Scalar;
                Solver3D a(width,9,6,c);
                c.cpu_kernel=avx2_available()?CpuKernel::AVX2:CpuKernel::Auto;
                Solver3D b(width,9,6,c);
                for (auto* solver:{&a,&b}) {
                    solver->initialize_shear_wave(.02,1);
                    solver->run(5);
                }
                single(a,b);
            }
        }
    }
}

void phases(int threads) {
    for (auto model:{TwoPhaseModel::ShanChen,TwoPhaseModel::ColorGradient}) {
        TwoPhaseConfig c;
        c.tau_a=.91; c.tau_b=1.07;
        c.phase_model=model;
        c.recoloring_strength=.3;
        c.cpu_kernel=CpuKernel::Scalar;
        TwoPhaseSolver a(52,22,c);
        c.cpu_kernel=CpuKernel::Auto;
        c.threads=threads;
        TwoPhaseSolver b(52,22,c);
        for (auto* s:{&a,&b}) {
            s->initialize_capillary_displacement();
            s->run(26);
        }
        compare(a.openfoam_snapshot(),b.openfoam_snapshot());
        check(a.diagnostics().phase.limited_cells==b.diagnostics().phase.limited_cells,"Limiter mismatch");

        TwoPhaseConfig3D d;
        d.tau_a=.93; d.tau_b=1.05;
        d.phase_model=model;
        d.cpu_kernel=CpuKernel::Scalar;
        TwoPhaseSolver3D x(20,18,16,d);
        d.cpu_kernel=CpuKernel::Auto;
        d.threads=threads;
        TwoPhaseSolver3D y(20,18,16,d);
        for (auto* s:{&x,&y}) {
            s->initialize_droplet_impact(10,9,8,4,0,-.005,0);
            s->run_closed(10);
        }
        compare(x.openfoam_snapshot(),y.openfoam_snapshot());
        check(x.diagnostics().phase.limited_cells==y.diagnostics().phase.limited_cells,"3D limiter mismatch");
    }
}
} // namespace

int main() {
    try {
        SolverConfig c;
        c.threads=0;
        rejects([&]{Solver invalid(6,6,c);});
        c.threads=257;
        rejects([&]{Solver invalid(6,6,c);});
        if (!openmp_enabled()) {
            c.threads=2;
            rejects([&]{Solver invalid(6,6,c);});
        }
        const int threads=openmp_enabled()?4:1;
        check(resolve_cpu_kernel(CpuKernel::Auto)==(avx2_available()?CpuKernel::AVX2:CpuKernel::Scalar),
              "Wrong automatic CPU kernel");
        if (!avx2_available()) rejects([]{resolve_cpu_kernel(CpuKernel::AVX2);});
        rejects([]{parse_cpu_kernel("invalid");});
        vector_tails();
        cavity_first_step(threads);
        periodic(threads);
        single_boundaries(threads);
        interpolated_obstacle(threads);
        phases(threads);
        std::cout << "Exact single/two-phase field comparisons passed, threads=" << threads << " kernel=" << cpu_kernel_name(CpuKernel::Auto) << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
