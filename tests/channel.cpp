#include "channel.hpp"
#include "lbm/foam_case.hpp"
#include "lbm/parallel.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
using namespace lbm;
namespace fs=std::filesystem;
void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Invalid channel settings accepted");
}

void wall_law() {
    check(detail::spalding_friction_velocity(0,.5,.01)==0,"Nonzero friction at rest");
    rejects([]{ detail::spalding_friction_velocity(.1,0,.01); });
    for (double up:{.01,1.,8.,15.,22.}) {
        const double a=.41*up,yp=up+(std::exp(a)-1-a-a*a/2-a*a*a/6)/9.8;
        const double ut=.003;
        const double recovered=detail::spalding_friction_velocity(up*ut,.5,.5*ut/yp);
        check(std::abs(recovered/ut-1)<1.e-8,"Spalding inversion failed");
    }
}

std::array<double,4> totals(const Grid3D& g) {
    std::array<double,4> sum{};
    for (std::size_t i=0;i<g.rho.size();++i) if (!g.solid[i]) {
        sum[0]+=g.rho[i]; sum[1]+=g.rho[i]*g.ux[i];
        sum[2]+=g.rho[i]*g.uy[i]; sum[3]+=g.rho[i]*g.uz[i];
    }
    return sum;
}

void balance(Lattice3DModel lattice,int layer) {
    FoamSnapshot field;
    field.two_dimensional=false;
    field.nx=7; field.ny=8; field.nz=5;
    field.cells.resize(field.nx*field.ny*field.nz);
    for (std::size_t i=0;i<field.cells.size();++i) {
        auto& c=field.cells[i];
        const int y=static_cast<int>((i/field.nx)%field.ny);
        c.solid=y==0 || y==field.ny-1;
        if (!c.solid) c.velocity={.03,0,-.02};
    }
    Solver3DConfig config;
    config.lattice_model=lattice;
    config.tau=.503;
    config.flow.periodic_x=config.flow.periodic_z=true;
    config.flow.les=LesModel::WALE;
    config.flow.wall_model=WallModel::Spalding;
    config.flow.wall_sample_layer=layer;
    config.flow.acceleration[0]=1.e-6;
    config.flow.force_density[2]=-2.e-6;
    Solver3D solver(7,8,5,config);
    solver.initialize_fields(field);
    const auto init=totals(solver.grid());
    auto old=init;
    for (int t=1;t<=50;++t) {
        solver.step_masked_flow(0);
        const auto now=totals(solver.grid());
        const auto& force=solver.boundary_diagnostics().wall_force;
        check(std::abs(now[0]-init[0])<1.e-10,"Wall mass drift");
        check(force[0]>0 && force[2]<0,"Wall force sign");
        if (t==1) {
            const double speed=std::hypot(.03,.02);
            const double ut=detail::spalding_friction_velocity(speed,layer-.5,.001);
            check(std::abs(force[0]-70*ut*ut*.03/speed)<1.e-12,"Wall stress not applied");
        }
        for (int a=0;a<3;++a) {
            const double applied=old[0]*config.flow.acceleration[a]+210*config.flow.force_density[a];
            check(std::abs(now[a+1]-old[a+1]+force[a]-applied)<1.e-11,"Channel momentum imbalance");
        }
        old=now;
    }
    rejects([&]{solver.step();});
    field.cells[40].solid=true;
    rejects([&]{solver.initialize_fields(field);});
    config.flow.wall_sample_layer=4;
    rejects([&]{Solver3D bad(7,8,5,config);});
    config.flow.wall_sample_layer=layer;
    config.flow.wall_damping=true;
    rejects([&]{Solver3D bad(7,8,5,config);});
    config.flow.wall_damping=false;
    config.flow.periodic_z=false;
    rejects([&]{Solver3D bad(7,8,5,config);});
}

void statistics() {
    // 两层均值相同，脉动关于时间反号；已知摩擦速度为 0.01。
    Grid3D grid(4,6,3,Lattice3DModel::D3Q19);
    Solver3DConfig config;
    BoundaryDiagnostics d;
    d.wall_force[0]=.0024;
    detail::ChannelStatistics stats;
    stats.begin(grid);
    for (int sign:{1,-1}) {
        for (std::size_t i=0;i<grid.rho.size();++i) {
            grid.rho[i]=1;
            grid.ux[i]=.05+sign*.02;
            grid.uy[i]=-sign*.01;
            grid.uz[i]=sign*.03;
        }
        stats.observe(grid,config,d);
    }
    std::ostringstream out;
    stats.report(out,.503);
    const auto lines=out.str();
    const auto pos=lines.find("channelPlane ");
    check(pos!=std::string::npos,"Missing channel plane statistics");
    std::istringstream values(lines.substr(pos+13));
    for (double target:{.25,5.,5.,2.,1.,3.,2.}) {
        double value=0;
        check(bool(values>>value) && std::abs(value-target)<1.e-8,"Incorrect normalized profile");
    }
}

void input() {
    auto root=fs::current_path()/"channel_input_tests";
    int n=0;
    while (fs::exists(root/std::to_string(n))) ++n;
    root/=std::to_string(n);
    fs::create_directories(root);
    for (const auto* dir:{"0","system"})
        fs::copy(fs::path(LBM_CASES_DIR)/"channelWall3d"/dir,root/dir,fs::copy_options::recursive);
    block_mesh_case(root);
    set_fields_case(root);
    const auto c=read_foam_case(root);
    const auto& f=c.initial;
    check(f.nx==40 && f.ny==18 && f.nz==20 && f.periodic==std::array<bool,3>{true,false,true},
          "Wrong channel padding");
    check(c.single3d.flow.wall_model==WallModel::Spalding && c.channel_start==6001,
          "Channel controls lost");
    check(f.cells[40].velocity[1]!=0 && f.cells[40].velocity[0]!=f.cells[8*40].velocity[0],
          "setFields did not initialize the channel");
    const auto file=root/"system"/"lbmDict";
    std::ifstream in(file);
    std::ostringstream content;
    content<<in.rdbuf(); in.close();
    check(c.single3d.threads==1,"Default case should use the serial path");
    const int threads=openmp_enabled()?4:1;
    std::ofstream(file)<<content.str()<<"\nthreads "<<threads<<";\ncpuKernel scalar;\n";
    const auto parallel=read_foam_case(root);
    check(parallel.single3d.threads==threads,"Thread count lost in case input");
    check(parallel.single3d.cpu_kernel==CpuKernel::Scalar,"cpuKernel lost in case input");
    Solver3D a(f.nx,f.ny,f.nz,c.single3d),b(f.nx,f.ny,f.nz,parallel.single3d);
    for (auto* solver:{&a,&b}) {
        solver->initialize_fields(f);
        for (int i=0;i<6;++i) solver->step_masked_flow(0);
    }
    check(a.grid().f==b.grid().f && a.boundary_diagnostics().wall_force==b.boundary_diagnostics().wall_force,
          "Parallel channel momentum exchange differs");
    for (const auto* invalid:{"wallDamping vanDriest;","lateralBoundary slip;","openBoundary velocityPressure;",
                              "wallSampleLayer 9;","wallSampleLayer 0;","threads 1.5;","threads 257;","threads 0;",
                              "cpuKernel bad;"}) {
        std::ofstream(file)<<content.str()<<'\n'<<invalid<<'\n';
        rejects([&]{read_foam_case(root);});
    }
}
} // namespace

int main() {
    try {
        wall_law();
        for (int layer:{1,2}) {
            balance(Lattice3DModel::D3Q19,layer);
            balance(Lattice3DModel::D3Q27,layer);
        }
        statistics();
        input();
        std::cout<<"Channel stress, momentum, statistics and case input passed\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
