#include "cfd/io/resume_log.hpp"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace cfd::io {

void trim_log(const std::filesystem::path& file, std::size_t last_step) {
    std::ifstream in(file);
    std::string line;
    std::ostringstream kept;
    if (!std::getline(in, line)) throw std::runtime_error(file.string() + ": cannot read the log of the run to continue");
    kept << line << '\n';
    while (std::getline(in, line)) {
        std::istringstream row(line);
        std::size_t step = 0;
        if (!(row >> step) || step > last_step || in.eof()) break;  // eof: a line that was cut off
        kept << line << '\n';
    }
    in.close();
    std::ofstream out(file);
    out << kept.str();
    if (!out) throw std::runtime_error(file.string() + ": cannot open for writing");
}

}  // namespace cfd::io
