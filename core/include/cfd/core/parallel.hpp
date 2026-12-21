#pragma once
/// @file
/// @brief Shared-memory parallel loops (OpenMP). The only place that uses OpenMP.
///
/// Results do not depend on the number of threads: parallel_for() bodies write
/// only to their own index, and parallel_sum() adds fixed blocks in a fixed order.
/// Without OpenMP the loops run on one thread and give the same results.

#include <algorithm>
#include <cstddef>
#include <exception>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace cfd {

/// @brief Loops shorter than this run on the calling thread: starting the
///        threads would cost more than it saves.
inline constexpr std::size_t kParallelThreshold = 2048;

/// @brief Largest number of threads the parallel loops use (1 without OpenMP).
inline int thread_count() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

/// @brief Set the number of threads of later parallel loops. No effect without OpenMP.
/// @param threads Number of threads (values below 1 count as 1).
inline void set_thread_count([[maybe_unused]] int threads) {
#ifdef _OPENMP
    omp_set_num_threads(std::max(threads, 1));
#endif
}

/// @brief Call `body(i)` for i = 0 .. n−1, split into one contiguous range per thread.
///
/// `body(i)` must not write anything that another index reads or writes. An
/// exception ends the loop and is rethrown; if several indices throw, the one
/// with the lowest index wins, as in a serial loop.
/// @param n Number of iterations.
/// @param body Callable taking a std::size_t.
/// @param threshold Smallest n that runs in parallel.
template <class Body>
void parallel_for(std::size_t n, const Body& body, [[maybe_unused]] std::size_t threshold = kParallelThreshold) {
#ifdef _OPENMP
    if (n >= threshold && n > 1 && omp_get_max_threads() > 1 && !omp_in_parallel()) {
        std::exception_ptr error;
        std::size_t error_thread = 0;
#pragma omp parallel
        {
            const auto thread = static_cast<std::size_t>(omp_get_thread_num());
            const auto threads = static_cast<std::size_t>(omp_get_num_threads());
            const std::size_t begin = n * thread / threads, end = n * (thread + 1) / threads;
            try {
                for (std::size_t i = begin; i < end; ++i) body(i);
            } catch (...) {
#pragma omp critical(cfd_parallel_for_error)
                if (!error || thread < error_thread) {
                    error = std::current_exception();
                    error_thread = thread;
                }
            }
        }
        if (error) std::rethrow_exception(error);
        return;
    }
#endif
    for (std::size_t i = 0; i < n; ++i) body(i);
}

/// @brief Σ_i term(i) for i = 0 .. n−1.
///
/// The terms are added in blocks of 1024 and the block sums in order, so the
/// rounding is the same for every number of threads.
/// @param n Number of terms.
/// @param term Callable taking a std::size_t and returning a double.
template <class Term>
double parallel_sum(std::size_t n, const Term& term) {
    constexpr std::size_t kBlock = 1024;
    const auto block_sum = [&](std::size_t b) {
        double s = 0.0;
        for (std::size_t i = b * kBlock, end = std::min(n, i + kBlock); i < end; ++i) s += term(i);
        return s;
    };
    const std::size_t blocks = (n + kBlock - 1) / kBlock;
    double sum = 0.0;
    if (n < kParallelThreshold || thread_count() == 1) {
        for (std::size_t b = 0; b < blocks; ++b) sum += block_sum(b);
        return sum;
    }
    std::vector<double> partial(blocks);
    parallel_for(blocks, [&](std::size_t b) { partial[b] = block_sum(b); }, 2);
    for (double s : partial) sum += s;
    return sum;
}

}  // namespace cfd
