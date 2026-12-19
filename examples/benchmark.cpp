#include "lbm/solver.hpp"
#include "lbm/parallel.hpp"
#include "lbm/solver3d.hpp"
#include "lbm/two_phase_solver3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <psapi.h>
#elif defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace {
double peak_mib() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS counters{};
    if (GetProcessMemoryInfo(GetCurrentProcess(),&counters,sizeof(counters)))
        return counters.PeakWorkingSetSize/1048576.;
#elif defined(__linux__) || defined(__APPLE__)
    rusage info{};
    if (!getrusage(RUSAGE_SELF,&info)) {
#ifdef __APPLE__
        return info.ru_maxrss/1048576.;
#else
        return info.ru_maxrss/1024.;
#endif
    }
#endif
    return -1;
}

template<class Step>
double measure(Step step,int cells,int steps) {
    for (int t=0;t<4;++t) step();
    const auto start=std::chrono::steady_clock::now();
    for (int t=0;t<steps;++t) step();
    const auto dt=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return cells*double(steps)/(dt*1.e6);
}

// 每个进程只运行一个算例；峰值工作集在创建结果快照之前采集。
void report(double mlups,double memory,const lbm::FoamSnapshot& s) {
    double mass=0,energy=0,signature=0;
    for (std::size_t i=0;i<s.cells.size();++i) {
        const auto& c=s.cells[i];
        if (c.solid) continue;
        mass+=c.rho;
        const auto& u=c.velocity;
        energy+=.5*c.rho*(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]);
        signature+=(1+i%17)*(c.rho_a+u[0]+2*u[1]+3*u[2]);
    }
    if (!std::isfinite(mass+energy+signature)) throw std::runtime_error("Non-finite result");
    std::cout << std::setprecision(7) << " MLUPS=" << mlups << " peakMiB=" << memory
              << std::setprecision(17) << " mass=" << mass << " energy=" << energy
              << " signature=" << signature << '\n';
}

void benchmark(const std::string& name,int steps,int threads,lbm::CpuKernel kernel) {
    kernel=lbm::resolve_cpu_kernel(kernel);
    std::cout << "case=" << name << " steps=" << steps << " threads=" << threads
              << " openmp=" << lbm::openmp_enabled() << " cpuKernel=" << lbm::cpu_kernel_name(kernel);
    if (name=="d2") {
        lbm::SolverConfig config;
        config.cpu_kernel=kernel;
        config.threads=threads;
        lbm::Solver solver(384,192,config);
        solver.initialize_shear_wave(.03,2);
        const double rate=measure([&]{solver.step();},384*192,steps);
        const double memory=peak_mib();
        report(rate,memory,solver.openfoam_snapshot());
    } else if (name=="mrt" || name=="les" || name=="dynamic") {
        lbm::Solver3DConfig config;
        config.cpu_kernel=kernel;
        config.threads=threads;
        const bool periodic=name=="mrt";
        if (!periodic) {
            config.lattice_model=lbm::Lattice3DModel::D3Q27;
            config.collision_model=lbm::CollisionModel::Cumulant;
            config.flow.les=name=="les"?lbm::LesModel::WALE:lbm::LesModel::DynamicSmagorinsky;
            config.flow.wall_damping=name=="dynamic";
        }
        lbm::Solver3D solver(64,40,32,config);
        if (periodic) solver.initialize_shear_wave(.03,2);
        else solver.initialize_lid_driven_cavity(.03);
        const double rate=measure([&]{
            if (periodic) solver.step();
            else solver.step_lid_driven_cavity(.03);
        },periodic?64*40*32:62*38*30,steps);
        const double memory=peak_mib();
        report(rate,memory,solver.openfoam_snapshot());
    } else if (name=="color" || name=="shan") {
        lbm::TwoPhaseConfig3D config;
        config.cpu_kernel=kernel;
        config.threads=threads;
        if (name=="color") config.phase_model=lbm::TwoPhaseModel::ColorGradient;
        lbm::TwoPhaseSolver3D solver(40,32,28,config);
        solver.initialize_droplet_impact(20,17,14,6,0,-.005,0);
        const auto initial=solver.openfoam_snapshot();
        const int count=static_cast<int>(std::count_if(initial.cells.begin(),initial.cells.end(),
            [](const auto& c){return !c.solid;}));
        const double rate=measure([&]{solver.step_closed();},count,steps);
        const double memory=peak_mib();
        report(rate,memory,solver.openfoam_snapshot());
    } else throw std::invalid_argument("Unknown benchmark");
}
} // namespace

int main(int argc,char** argv) {
    try {
        if (argc<3 || argc>5)
            throw std::invalid_argument("Usage: lbm_benchmark d2|mrt|les|dynamic|color|shan steps [threads [auto|scalar|avx2]]");
        const auto positive=[](const std::string& arg) {
            std::size_t used=0;
            const int n=std::stoi(arg,&used);
            if (n<1 || used!=arg.size()) throw std::invalid_argument("Expected a positive integer");
            return n;
        };
        benchmark(argv[1],positive(argv[2]),argc>=4?positive(argv[3]):1,
                  argc==5?lbm::parse_cpu_kernel(argv[4]):lbm::CpuKernel::Auto);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
