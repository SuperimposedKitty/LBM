#include "lbm/foam_case.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
lbm::FoamRunSummary simulate(int diameter, int length, double end_time,
                           bool parabolic=false, bool regularized=false) {
    if (diameter<8 || diameter>32 || diameter%4!=0 || length<6 || length>12 ||
        !std::isfinite(end_time) || end_time<1 || end_time>30)
        throw std::invalid_argument("Use diameter 8..32 (multiple of 4), length 6..12, end-time 1..30 s.");
    // 与 cylinder2d_si 使用相同物理几何/流体/均匀入口；细化时按扩散尺度同步减小 dt。
    lbm::FoamCase c;
    auto& s=c.initial;
    const double dx=0.004/diameter, dt=0.00025*64/(diameter*diameter);
    s.nx=length*diameter; s.ny=3*diameter+2;
    s.origin={0.5*dx,-0.5*dx,0.0005}; s.spacing={dx,dx,0.001};
    s.units.si=true; s.units.length_step=dx; s.units.time_step=dt;
    s.units.density_scale=1000; s.units.kinematic_viscosity=6.666666666666667e-6;
    s.units.reference_length=0.004;
    s.cells.resize(static_cast<std::size_t>(s.nx)*s.ny);
    for (int y=0; y<s.ny; ++y)
        for (int x=0; x<s.nx; ++x) {
            auto& cell=s.cells[y*s.nx+x];
            const double px=(x+0.5)*dx, py=(y-0.5)*dx;
            cell.wall_distance=std::hypot(px-0.008,py-0.006)-0.002;
            cell.wall_distance_known=true;
            cell.obstacle=cell.wall_distance<=0;
            cell.solid=y==0 || y==s.ny-1 || cell.obstacle;
            if (!cell.solid) cell.boundary=x==0?1:(x==s.nx-1?2:0);
            if (cell.boundary==1 && parabolic) {
                const double eta=py/0.012;
                cell.inlet_scale=6*eta*(1-eta);
            }
        }
    c.single.tau=0.5+3*s.units.kinematic_viscosity*dt/(dx*dx);
    c.single.flow.open_boundary=lbm::OpenBoundaryModel::VelocityPressure;
    c.single.flow.interpolated_walls=true;
    c.single.flow.regularized_inlet=regularized;
    c.inlet_velocity=0.03*dt/dx;
    c.inlet_ramp_steps=0.15/dt;
    c.reference_length=diameter;
    // 固定物理流体点，不是圆柱表面压力；各档网格都在同一位置插值。
    c.pressure_probes={{{0.004,0.006,0.0005}},{{0.012,0.006,0.0005}}};
    c.max_mach=0.1;
    c.steps=static_cast<int>(std::lround(end_time/dt));
    c.write_interval=static_cast<int>(std::lround(0.4/dt));
    c.convergence.enabled=true;
    c.convergence.interval=static_cast<int>(std::lround(0.1/dt));
    c.convergence.minimum_steps=static_cast<int>(std::lround(2.0/dt));
    c.convergence.velocity_tolerance=1e-4;
    c.convergence.density_tolerance=1e-6;
    c.convergence.force_tolerance=1e-3;
    const auto name="cylinder_validation_d"+std::to_string(diameter)+"_l"+std::to_string(length)+
        (parabolic?"_parabolic":"")+(regularized?"_regularized":"");
    std::cout << "Validation run " << name << " dx=" << dx << " dt=" << dt << '\n';
    const auto result=lbm::run_foam_case(c,name.c_str());
    std::cout << "VALIDATION D=" << diameter << " L/D=" << length << " Re=18 tau=" << c.single.tau
              << " profile=" << (parabolic?"parabolic":"uniform")
              << " inletBoundary=" << (regularized?"regularized":"zouHe")
              << " sampledMeanU=" << 0.03*(parabolic?1+1.0/(2*9*diameter*diameter):1)
              << " time=" << result.steps*dt << " converged=" << result.converged
              << " Cd=" << result.drag << " Cl=" << result.lift
              << " deltaP=" << result.pressures.at(0)-result.pressures.at(1)
              << " deltaCp=" << (result.pressures.at(0)-result.pressures.at(1))/(0.5*1000*0.03*0.03)
              << " dU=" << result.velocity_change << " dRho=" << result.density_change
              << " forceRange=" << result.force_range << " maxMach=" << result.maximum_mach
              << " pRange=[" << result.pressure_min << ',' << result.pressure_max << ']'
              << " inletD2p=" << result.inlet_pressure_second_difference
              << " inletStencils=" << result.inlet_pressure_stencils << '\n';
    return result;
}

void study(double end_time, bool finer, bool parabolic, bool regularized) {
    const int dc=finer?12:8, dm=finer?16:12, df=finer?24:16;
    const auto coarse=simulate(dc,6,end_time,parabolic,regularized);
    const auto medium=simulate(dm,6,end_time,parabolic,regularized);
    const auto fine=simulate(df,6,end_time,parabolic,regularized);
    const auto longer=simulate(dm,9,end_time,parabolic,regularized);
    if (!coarse.converged || !medium.converged || !fine.converged || !longer.converged)
        throw std::runtime_error("Study not steady: increase end-time; do not report transient values as converged.");
    auto compare=[&](const char* quantity,double c,double m,double f,double l) {
        const double a=c-m, b=m-f;
        std::cout << "STUDY D=" << dc << ',' << dm << ',' << df << ' ' << quantity << '=' << c << ',' << m << ',' << f;
        if (std::abs(f)>1e-14 && std::abs(m)>1e-14)
            std::cout << " mediumFineRelative=" << std::abs(b/f) << " outletLengthRelative=" << std::abs(l/m-1);
        else std::cout << " relativeDifference=unresolved";
        // 非等比加密须使用各自格距比；无正的单调阶数时不伪造 Richardson 外推。
        auto ratio=[&](double p) {
            const double r1=static_cast<double>(df)/dc, r2=static_cast<double>(df)/dm;
            return (std::pow(r1,p)-std::pow(r2,p))/(std::pow(r2,p)-1);
        };
        if (a*b>0 && a/b>ratio(0.1) && a/b<ratio(8)) {
            double lo=0.1, hi=8;
            for (int i=0; i<60; ++i) {
                const double p=(lo+hi)/2;
                if (ratio(p)<a/b) lo=p; else hi=p;
            }
            std::cout << " observedOrder=" << (lo+hi)/2;
        } else std::cout << " observedOrder=unresolved";
        std::cout << " (same velocity/pressure BC; not DFG do-nothing)\n";
    };
    compare("Cd",coarse.drag,medium.drag,fine.drag,longer.drag);
    auto dp=[](const lbm::FoamRunSummary& r) {return r.pressures.at(0)-r.pressures.at(1);};
    compare("deltaP_Pa",dp(coarse),dp(medium),dp(fine),dp(longer));
}

void boundary_study(double end_time) {
    std::array<lbm::FoamRunSummary,4> runs;
    for (int profile=0; profile<2; ++profile)
        for (int boundary=0; boundary<2; ++boundary)
            runs[2*profile+boundary]=simulate(16,6,end_time,profile!=0,boundary!=0);
    const auto longer=simulate(16,9,end_time,true,true);
    if (!longer.converged || std::any_of(runs.begin(),runs.end(),
        [](const lbm::FoamRunSummary& r){return !r.converged;}))
        throw std::runtime_error("Boundary study not steady: increase end-time");
    for (int profile=0; profile<2; ++profile) {
        const auto& base=runs[2*profile]; const auto& filtered=runs[2*profile+1];
        std::cout << "BOUNDARY_STUDY profile=" << (profile?"parabolic":"uniform")
                  << " CdChange=" << filtered.drag-base.drag
                  << " deltaPChange=" << (filtered.pressures[0]-filtered.pressures[1])-(base.pressures[0]-base.pressures[1])
                  << " inletD2pBefore=" << base.inlet_pressure_second_difference
                  << " inletD2pAfter=" << filtered.inlet_pressure_second_difference << '\n';
    }
    const auto& base=runs[3];
    std::cout << "BOUNDARY_OUTLET_STUDY profile=parabolic inletBoundary=regularized CdRelative="
              << std::abs(longer.drag/base.drag-1)
              << " deltaPRelative=" << std::abs((longer.pressures[0]-longer.pressures[1])/
                  (base.pressures[0]-base.pressures[1])-1) << '\n';
}
} // namespace

int main(int argc,char** argv) {
    try {
        std::cout << std::unitbuf << std::setprecision(12);
        int diameter=16, length=6; double end_time=12;
        bool all=false, finer=false, boundary_study_mode=false, geometry_option=false;
        bool parabolic=false, regularized=false, boundary_option=false;
        for (int i=1; i<argc; ++i) {
            const std::string arg=argv[i];
            if (arg=="--study" || arg=="--fine-study" || arg=="--boundary-study") {
                if (all) throw std::invalid_argument("Choose only one study mode");
                all=true; finer=arg=="--fine-study"; boundary_study_mode=arg=="--boundary-study"; continue;
            }
            if ((arg!="--diameter" && arg!="--length" && arg!="--end-time" &&
                 arg!="--inlet-profile" && arg!="--inlet-boundary") || i+1>=argc)
                throw std::invalid_argument("Usage: lbm_cylinder_validation [--study | --fine-study | --boundary-study] [--diameter N] [--length N] [--end-time seconds] [--inlet-profile uniform|parabolic] [--inlet-boundary zouHe|regularized]");
            const std::string value=argv[++i]; std::size_t used=0;
            if (arg=="--inlet-profile" || arg=="--inlet-boundary") {
                if (arg=="--inlet-profile") {
                    if (value!="uniform" && value!="parabolic") throw std::invalid_argument("Unknown inlet profile");
                    parabolic=value=="parabolic";
                } else {
                    if (value!="zouHe" && value!="regularized") throw std::invalid_argument("Unknown inlet boundary");
                    regularized=value=="regularized";
                }
                boundary_option=true; continue;
            }
            if (arg=="--end-time") end_time=std::stod(value,&used);
            else {
                const int n=std::stoi(value,&used); (arg=="--diameter"?diameter:length)=n;
                geometry_option=true;
            }
            if (used!=value.size()) throw std::invalid_argument("Invalid numerical argument");
        }
        if (all && geometry_option) throw std::invalid_argument("Study modes use fixed diameter/length levels; omit --diameter and --length.");
        if (boundary_study_mode && boundary_option) throw std::invalid_argument("--boundary-study uses fixed inlet combinations");
        if (boundary_study_mode) boundary_study(end_time);
        else if (all) study(end_time,finer,parabolic,regularized);
        else if (!simulate(diameter,length,end_time,parabolic,regularized).converged)
            throw std::runtime_error("Validation not steady: increase end-time");
        return 0;
    } catch (const std::exception& e) {std::cerr << e.what() << '\n'; return 1;}
}
