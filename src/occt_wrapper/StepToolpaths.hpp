#ifndef slic3r_StepToolpaths_hpp_
#define slic3r_StepToolpaths_hpp_

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace Slic3r {

struct StepBeadSegment
{
    std::array<double, 3> end;
    double width;
    double height;
};

struct StepBead
{
    std::array<double, 3> start;
    uint16_t layer_id;
    bool bridge;
    std::vector<StepBeadSegment> segments;
    uint16_t object_id = 0;
};

enum class StepToolpathGrouping {
    SeparateSegments, FuseByLayer, GroupByObject, FuseByObject, RectangularByLayer, RectangularByObject
};

inline bool rectangular_profile(StepToolpathGrouping mode)
{
    return mode == StepToolpathGrouping::RectangularByLayer || mode == StepToolpathGrouping::RectangularByObject;
}

inline bool fuse_by_object(StepToolpathGrouping mode)
{
    return mode == StepToolpathGrouping::FuseByObject || mode == StepToolpathGrouping::RectangularByObject;
}

struct StepToolpathOptions
{
    StepToolpathGrouping grouping = StepToolpathGrouping::SeparateSegments;
    std::vector<std::string> object_names;
    // Rectangular profiles only: size each rectangle to the cross-section
    // area of the nominal bead instead of its full width. For an ordinary
    // bead this is the extrusion spacing, so adjacent beads just touch.
    bool equivalent_width = false;
};

enum class StepExportPhase { Build, FuseLayers, FuseObjects, Assemble, Transfer, Write, Publish };
enum class StepExportEvent { Update, Begin, KeepSeparate };

struct StepExportUpdate
{
    StepExportPhase phase;
    size_t completed = 0;
    size_t total = 1;
    double active_fraction = 0.0;
    StepExportEvent event = StepExportEvent::Update;
    std::string group;
};

// Return false to cancel. Publish is reported before replacing the destination.
using StepExportProgress = std::function<bool(const StepExportUpdate &)>;
using WriteToolpathsStepFn = bool (*)(const std::string &, const std::vector<StepBead> &,
                                      const StepToolpathOptions &,
                                      const StepExportProgress &, std::string &);

} // namespace Slic3r

#endif
