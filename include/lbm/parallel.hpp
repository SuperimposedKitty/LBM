#pragma once

#include <string>

namespace lbm {
// 是否在构建时启用 OpenMP。求解器默认 1 线程，不更改进程全局选项。
bool openmp_enabled() noexcept;

enum class CpuKernel { Auto, Scalar, AVX2 };
CpuKernel parse_cpu_kernel(const std::string& name);
// 同时检查构建选项、CPU 指令集和操作系统的向量寄存器支持。
bool avx2_available() noexcept;
CpuKernel resolve_cpu_kernel(CpuKernel requested);
const char* cpu_kernel_name(CpuKernel kernel);
} // namespace lbm
