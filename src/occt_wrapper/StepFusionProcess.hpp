#ifndef slic3r_StepFusionProcess_hpp_
#define slic3r_StepFusionProcess_hpp_

#include <TopoDS_Shape.hxx>

#include <chrono>
#include <filesystem>
#include <functional>
#include <string>

namespace Slic3r {

constexpr std::chrono::seconds step_fusion_stall_limit(bool stacked_layers)
{
    return std::chrono::seconds(stacked_layers ? 60 : 45);
}

enum class StepFusionStatus { Complete, Invalid, TimedOut, Cancelled };

struct StepFusionResult
{
    StepFusionStatus status;
    TopoDS_Shape shape;
    std::string diagnostic;
};

StepFusionResult fuse_step_in_worker(const TopoDS_Shape &operands, const std::filesystem::path &directory,
                                    bool stacked_layers, const std::function<bool(double)> &progress);

} // namespace Slic3r

#endif
