#include "parallel.hpp"

#include <stdexcept>

namespace lbm {
bool openmp_enabled() noexcept {
#ifdef LBM_OPENMP
    return true;
#else
    return false;
#endif
}

void detail::validate_threads(int threads) {
    if (threads<1 || threads>256)
        throw std::invalid_argument("threads must be an integer in [1,256]");
    if (threads>1 && !openmp_enabled())
        throw std::invalid_argument("Multiple threads require an OpenMP build; use threads 1");
}
} // namespace lbm
