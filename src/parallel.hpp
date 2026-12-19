#pragma once

#include "lbm/parallel.hpp"
#include "lbm/single_phase.hpp"

#include <algorithm>
#include <exception>

namespace lbm::detail {

void validate_threads(int threads);

// 每个任务独占一行、一层或一段连续格点。所有线程退出并行区后再向调用方传播异常。
template<class Function>
void parallel_for(int count,int threads,const Function& body) {
#ifdef LBM_OPENMP
    if (threads>1 && count>1) {
        const int workers=std::min(count,threads);
        std::exception_ptr error;
        int first=count;
#pragma omp parallel for schedule(static) num_threads(workers)
        for (int i=0;i<count;++i) {
            try {
                body(i);
            } catch (...) {
#pragma omp critical(lbm_kernel_error)
                {
                    if (i<first) { first=i; error=std::current_exception(); }
                }
            }
        }
        if (error) std::rethrow_exception(error);
        return;
    }
#else
    (void)threads;
#endif
    for (int i=0;i<count;++i) body(i);
}

// 按固定空间顺序归并，与线程调度无关。
inline void merge_boundary(BoundaryDiagnostics& result,const BoundaryDiagnostics& part) {
    result.mass_exchange+=part.mass_exchange;
    result.wall_mass_exchange+=part.wall_mass_exchange;
    result.surface_links+=part.surface_links;
    result.interpolation_fallbacks+=part.interpolation_fallbacks;
    for (int d=0;d<3;++d) {
        result.wall_force[d]+=part.wall_force[d];
        result.obstacle_force[d]+=part.obstacle_force[d];
    }
}
} // namespace lbm::detail
