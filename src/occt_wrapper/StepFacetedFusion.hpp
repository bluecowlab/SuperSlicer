#pragma once
#include "StepToolpaths.hpp"
#include <filesystem>

namespace Slic3r {
// Writes only the temporary file. The caller publishes it after a cancellation check.
bool write_faceted_step(const std::filesystem::path &file, const std::vector<StepBead> &beads,
                        const StepToolpathOptions &options, const StepExportProgress &progress,
                        std::string &warnings);
}
