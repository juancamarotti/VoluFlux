/// @file
/// @brief `cfd_playground` command-line entry point.

#include <cstring>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
#include <string>

#include "cfd/io/config_loader.hpp"
#include "simulation.hpp"

namespace {

/// @brief Print the usage text.
void usage(std::ostream& out) {
    out << "usage: cfd_playground run <config.json> [--output-dir <dir>]\n"
           "       cfd_playground --help\n\n"
           "Runs a 2D compressible Euler or incompressible Navier-Stokes simulation\n"
           "described by a JSON configuration (schema_version 1; see examples/). Writes .vtu snapshots, run.pvd and\n"
           "diagnostics.csv to the configured output directory, which is resolved\n"
           "against the configuration file's directory. --output-dir overrides it\n"
           "(relative to the current directory).\n\n"
           "Exit status: 0 success, 1 invalid configuration or failed run, 2 usage error.\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc == 2 && (std::strcmp(argv[1], "--help") == 0 || std::strcmp(argv[1], "-h") == 0)) {
        usage(std::cout);
        return 0;
    }
    std::optional<std::filesystem::path> output_override;
    const bool run = argc >= 3 && std::strcmp(argv[1], "run") == 0;
    bool ok = run && (argc == 3 || (argc == 5 && std::strcmp(argv[3], "--output-dir") == 0));
    if (ok && argc == 5) output_override = std::filesystem::absolute(argv[4]);
    if (!ok) {
        usage(std::cerr);
        return 2;
    }
    try {
        cfd::io::RunConfig config = cfd::io::load_run_config(argv[2]);
        if (output_override) config.output.directory = *output_override;
        cfd::cli::run_simulation(config, std::cout);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
}
