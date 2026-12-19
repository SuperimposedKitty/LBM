#include "parallel.hpp"

#include <stdexcept>
#if defined(LBM_AVX2) && defined(_MSC_VER)
#include <intrin.h>
#endif

namespace lbm {
bool openmp_enabled() noexcept {
#ifdef LBM_OPENMP
    return true;
#else
    return false;
#endif
}

bool avx2_available() noexcept {
    static const bool supported=[] {
#ifndef LBM_AVX2
        return false;
#elif defined(_MSC_VER)
        int regs[4]{};
        __cpuid(regs,0);
        if (regs[0]<7) return false;
        __cpuidex(regs,1,0);
        constexpr int avx_osxsave=(1<<28)|(1<<27);
        if ((regs[2]&avx_osxsave)!=avx_osxsave || (_xgetbv(0)&6)!=6) return false;
        __cpuidex(regs,7,0);
        return (regs[1]&(1<<5))!=0;
#else
        return __builtin_cpu_supports("avx2")!=0;
#endif
    }();
    return supported;
}

CpuKernel parse_cpu_kernel(const std::string& name) {
    if (name=="auto") return CpuKernel::Auto;
    if (name=="scalar") return CpuKernel::Scalar;
    if (name=="avx2") return CpuKernel::AVX2;
    throw std::invalid_argument("cpuKernel must be auto, scalar or avx2");
}

CpuKernel resolve_cpu_kernel(CpuKernel requested) {
    switch (requested) {
    case CpuKernel::Auto: return avx2_available()?CpuKernel::AVX2:CpuKernel::Scalar;
    case CpuKernel::Scalar: return requested;
    case CpuKernel::AVX2:
        if (avx2_available()) return requested;
        throw std::invalid_argument("AVX2 not available in this build or on this CPU; use cpuKernel auto");
    }
    throw std::invalid_argument("Unknown CPU kernel");
}

const char* cpu_kernel_name(CpuKernel kernel) {
    return resolve_cpu_kernel(kernel)==CpuKernel::AVX2?"avx2":"scalar";
}

void detail::validate_threads(int threads) {
    if (threads<1 || threads>256)
        throw std::invalid_argument("threads must be an integer in [1,256]");
    if (threads>1 && !openmp_enabled())
        throw std::invalid_argument("Multiple threads require an OpenMP build; use threads 1");
}
} // namespace lbm
