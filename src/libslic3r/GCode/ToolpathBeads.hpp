#ifndef slic3r_ToolpathBeads_hpp_
#define slic3r_ToolpathBeads_hpp_

#include "GCodeProcessor.hpp"

namespace Slic3r {

struct ToolpathBeadSegment
{
    Vec3f end;
    float width;
    float height;
};

struct ToolpathBead
{
    Vec3f start;
    GCodeExtrusionRole role;
    uint16_t layer_id;
    uint16_t object_id;
    uint8_t extruder_id;
    std::vector<ToolpathBeadSegment> segments;
};

bool is_toolpath_bead_role(GCodeExtrusionRole role);

// Pass a nonzero processor object ID on a labeled plate. The caller may omit
// the ID only when it has established that exactly one instance was sliced.
// Throws for ambiguous selection or invalid geometry on the selected instance.
std::vector<ToolpathBead> extract_toolpath_beads(
    const GCodeProcessorResult &result, std::optional<uint16_t> object_id);

// Extract all instances from an unambiguously labeled plate in one pass.
std::vector<ToolpathBead> extract_labeled_toolpath_beads(const GCodeProcessorResult &result);

} // namespace Slic3r

#endif
