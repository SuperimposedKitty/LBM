#pragma once

#include "lbm/solver3d.hpp"

#include <iosfwd>

namespace lbm::detail {

// x/z 周期，y 两端各一层静止固壁。应力模型与统计只适用于这种几何。
void validate_channel(const FoamSnapshot& field);
double spalding_friction_velocity(double speed,double distance,double viscosity);
void apply_channel_stress(Grid3D& grid,double tau,int layer,BoundaryDiagnostics& diagnostics);

// 以格子单位累计，输出时用实际壁面力和平均密度归一化。
class ChannelStatistics {
public:
    void begin(const Grid3D& grid);
    void observe(const Grid3D& grid,const Solver3DConfig& config,
                 const BoundaryDiagnostics& boundary);
    void report(std::ostream& out,double tau) const;
private:
    struct Plane {
        double u=0,uu=0,v=0,vv=0,uv=0,w=0,ww=0;
    };
    std::vector<Plane> planes_;
    double mass_sum_=0,drive_sum_=0,wall_sum_=0,first_bulk_=0,last_bulk_=0;
    double start_momentum_=0,last_momentum_=0,max_balance_error_=0;
    int steps_=0,area_=0;
};

} // namespace lbm::detail
