#pragma once
// Minimal test harness: checks count failures instead of aborting, and remain
// active in release builds.

#include <cmath>
#include <cstdio>
#include <exception>
#include <string>

namespace cfd_test {

/// @brief Number of failed checks in this executable.
inline int& failure_count() {
    static int n = 0;
    return n;
}

/// @brief Print a failure with its location and count it.
inline void fail(const char* file, int line, const std::string& msg) {
    std::fprintf(stderr, "%s:%d: FAILED: %s\n", file, line, msg.c_str());
    ++failure_count();
}

/// @brief Run one test function; an escaping exception counts as a failure.
template <class Fn>
void run(const char* name, Fn&& fn) {
    try {
        fn();
    } catch (const std::exception& e) {
        fail(name, 0, std::string("unexpected exception: ") + e.what());
    }
}

/// @brief Print the result and return the process exit code (0 if all passed).
inline int summary(const char* suite) {
    if (failure_count() == 0) {
        std::printf("%s: all checks passed\n", suite);
        return 0;
    }
    std::fprintf(stderr, "%s: %d check(s) failed\n", suite, failure_count());
    return 1;
}

}  // namespace cfd_test

/// @brief Fail if the condition is false.
#define CHECK(...)                                                                    \
    do {                                                                              \
        if (!(__VA_ARGS__)) cfd_test::fail(__FILE__, __LINE__, "CHECK(" #__VA_ARGS__ ")"); \
    } while (0)

/// @brief Fail unless `|a - b| <= tol`.
#define CHECK_NEAR(a, b, tol)                                                                       \
    do {                                                                                            \
        const double va_ = (a), vb_ = (b), tol_ = (tol);                                            \
        if (!(std::fabs(va_ - vb_) <= tol_)) {                                                      \
            char buf_[512];                                                                         \
            std::snprintf(buf_, sizeof buf_, "%s = %.17g, expected %s = %.17g (tol %g)", #a, va_, #b, vb_, tol_); \
            cfd_test::fail(__FILE__, __LINE__, buf_);                                               \
        }                                                                                           \
    } while (0)

/// @brief Passes if the expression throws a std::exception whose what() contains `substr`.
#define CHECK_THROWS_WITH(substr, ...)                                                          \
    do {                                                                                        \
        bool thrown_ = false;                                                                   \
        try {                                                                                   \
            (void)(__VA_ARGS__);                                                                \
        } catch (const std::exception& e_) {                                                    \
            thrown_ = true;                                                                     \
            if (std::string(e_.what()).find(substr) == std::string::npos)                       \
                cfd_test::fail(__FILE__, __LINE__,                                              \
                               std::string("wrong message for " #__VA_ARGS__ ": ") + e_.what()); \
        }                                                                                       \
        if (!thrown_) cfd_test::fail(__FILE__, __LINE__, "expected exception from " #__VA_ARGS__); \
    } while (0)

/// @brief Passes if the expression throws any std::exception.
#define CHECK_THROWS(...) CHECK_THROWS_WITH("", __VA_ARGS__)
