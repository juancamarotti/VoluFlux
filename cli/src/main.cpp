/// @file
/// @brief `cfd_playground` command-line entry point.

#include <algorithm>
#include <charconv>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <string>
#include <system_error>

#include "cfd/core/parallel.hpp"
#include "cfd/io/config_loader.hpp"
#include "simulation.hpp"

namespace {

/// @brief Threads used unless --threads or OMP_NUM_THREADS says otherwise (at most
///        the number of processors); more rarely help on the grids of the examples.
constexpr int kDefaultThreads = 8;

/// @brief Print the usage text.
void usage(std::ostream& out) {
    out << "usage: cfd_playground run <config.json> [--output-dir <dir>] [--threads <n>] [--continue]\n"
           "       cfd_playground --help\n\n"
           "Runs a 2D compressible Euler or incompressible Navier-Stokes simulation\n"
           "described by a JSON configuration (schema_version 1; see examples/). Writes .vtu snapshots, run.pvd and\n"
           "diagnostics.csv to the configured output directory, which is resolved\n"
           "against the configuration file's directory. --output-dir overrides it\n"
           "(relative to the current directory). --threads sets the number of threads;\n"
           "(default: OMP_NUM_THREADS, or up to 8); it changes the speed, not the results.\n"
           "--continue resumes a stopped run from checkpoint.bin in its output directory.\n"
           "Ctrl+C stops after the current step and saves the state.\n\n"
           "Exit status: 0 success, 1 invalid configuration or failed run, 2 usage error.\n";
}

/// @brief First signal: finish the step and save. A second one ends the program at once.
extern "C" void stop(int signal) {
    std::signal(signal, SIG_DFL);
    cfd::cli::request_stop();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
        usage(std::cout);
        return 0;
    }
    std::optional<std::filesystem::path> output_override;
    std::optional<int> threads;
    bool resume = false;
    bool ok = argc >= 3 && std::strcmp(argv[1], "run") == 0;
    for (int k = 3; ok && k < argc; ++k) {
        if (std::strcmp(argv[k], "--continue") == 0 && !resume) {
            resume = true;
            continue;
        }
        if (k + 1 == argc) {  // the other options need a value
            ok = false;
        } else if (std::strcmp(argv[k], "--output-dir") == 0 && !output_override) {
            output_override = std::filesystem::absolute(argv[k + 1]);
        } else if (std::strcmp(argv[k], "--threads") == 0 && !threads) {
            int n = 0;
            const char* end = argv[k + 1] + std::strlen(argv[k + 1]);
            const auto [stop, error] = std::from_chars(argv[k + 1], end, n);
            ok = error == std::errc{} && stop == end && n >= 1 && n <= 1024;
            threads = n;
        } else {
            ok = false;
        }
        ++k;  // skip the value
    }
    if (!ok) {
        usage(std::cerr);
        return 2;
    }
    if (threads)
        cfd::set_thread_count(*threads);
    else if (!std::getenv("OMP_NUM_THREADS"))
        cfd::set_thread_count(std::min(cfd::thread_count(), kDefaultThreads));
    std::cout << std::unitbuf;  // show progress at once, also through a pipe
    std::signal(SIGINT, stop);
    std::signal(SIGTERM, stop);
    try {
        cfd::io::RunConfig config = cfd::io::load_run_config(argv[2]);
        if (output_override) config.output.directory = *output_override;
        cfd::cli::run_simulation(config, std::cout, resume);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
}
