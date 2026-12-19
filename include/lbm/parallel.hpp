#pragma once

namespace lbm {
// 是否在构建时启用 OpenMP。求解器默认 1 线程，不更改进程全局选项。
bool openmp_enabled() noexcept;
} // namespace lbm
