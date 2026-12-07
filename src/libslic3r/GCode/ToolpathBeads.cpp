#include "ToolpathBeads.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace Slic3r {

bool is_toolpath_bead_role(GCodeExtrusionRole role)
{
    switch (role) {
    case GCodeExtrusionRole::Perimeter:
    case GCodeExtrusionRole::ExternalPerimeter:
    case GCodeExtrusionRole::OverhangPerimeter:
    case GCodeExtrusionRole::InternalInfill:
    case GCodeExtrusionRole::InternalBridgeInfill:
    case GCodeExtrusionRole::SolidInfill:
    case GCodeExtrusionRole::TopSolidInfill:
    case GCodeExtrusionRole::BridgeInfill:
    case GCodeExtrusionRole::ThinWall:
    case GCodeExtrusionRole::GapFill:
        return true;
    default:
        return false;
    }
}

static std::vector<ToolpathBead> extract_beads(
    const GCodeProcessorResult &result, std::optional<uint16_t> object_id, bool all_labeled)
{
    if (object_id == 0)
        throw std::invalid_argument("A labeled toolpath object ID must be nonzero.");

    std::vector<ToolpathBead> beads;
    if (result.moves.empty())
        return beads;

    // The processor starts its move stream with a dummy move. All subsequent
    // positions are endpoints, including those of discretized G2/G3 moves.
    Vec3f start = result.moves.front().position;
    bool continuing = false;
    uint16_t detected_object_id = 0;
    for (size_t i = 1; i < result.moves.size(); ++i) {
        const auto &move = result.moves[i];
        if (move.type == EMoveType::Seam)
            continue; // Synthetic marker with a possibly displaced position.

        const Vec3f segment_start = start;
        start = move.position;
        if (move.type != EMoveType::Extrude || !is_toolpath_bead_role(move.extrusion_role)) {
            continuing = false;
            continue;
        }

        if (object_id.has_value() || all_labeled) {
            if (move.object_id == 0 || (all_labeled && move.object_id >= result.object_names.size()))
                throw std::runtime_error("Some part extrusions lack an object label.");
            if (object_id && move.object_id != *object_id) {
                continuing = false;
                continue;
            }
        } else if (move.object_id != 0) {
            if (detected_object_id != 0 && move.object_id != detected_object_id)
                throw std::runtime_error("More than one labeled object is present in the toolpaths.");
            detected_object_id = move.object_id;
        }

        if (!segment_start.allFinite() || !move.position.allFinite() ||
            !std::isfinite(move.width) || move.width <= 0 ||
            !std::isfinite(move.height) || move.height <= 0) {
            throw std::runtime_error(
                "Invalid extrusion geometry at layer " + std::to_string(move.layer_id) +
                ", G-code line " + std::to_string(move.gcode_id) + ".");
        }
        if ((move.position - segment_start).isZero(0.f))
            continue;

        if (!continuing || beads.back().role != move.extrusion_role ||
            beads.back().layer_id != move.layer_id ||
            beads.back().object_id != move.object_id ||
            beads.back().extruder_id != move.extruder_id) {
            beads.push_back({segment_start, move.extrusion_role, move.layer_id,
                             move.object_id, move.extruder_id, {}});
        }
        beads.back().segments.push_back({move.position, move.width, move.height});
        continuing = true;
    }

    // The unlabeled selection is only valid for a single sliced instance.
    if (!object_id && !all_labeled && detected_object_id != 0)
        for (ToolpathBead &bead : beads)
            bead.object_id = detected_object_id;
    return beads;
}

std::vector<ToolpathBead> extract_toolpath_beads(
    const GCodeProcessorResult &result, std::optional<uint16_t> object_id)
{
    return extract_beads(result, object_id, false);
}

std::vector<ToolpathBead> extract_labeled_toolpath_beads(const GCodeProcessorResult &result)
{
    return extract_beads(result, std::nullopt, true);
}

} // namespace Slic3r
