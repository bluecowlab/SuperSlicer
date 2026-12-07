#include <catch2/catch.hpp>

#include "libslic3r/GCode/ToolpathBeads.hpp"

#include "test_data.hpp"

#include <boost/filesystem.hpp>

#include <algorithm>
#include <stdexcept>

using namespace Slic3r;

namespace {

GCodeProcessorResult::MoveVertex move(EMoveType type, float x, float y,
    GCodeExtrusionRole role = GCodeExtrusionRole::InternalInfill, uint16_t object_id = 0)
{
    GCodeProcessorResult::MoveVertex result;
    result.type = type;
    result.position = Vec3f(x, y, 0.2f);
    result.extrusion_role = role;
    result.object_id = object_id;
    result.layer_id = 1;
    result.width = 0.45f;
    result.height = 0.2f;
    return result;
}

} // namespace

TEST_CASE("Toolpath beads keep arc segments and omit travel and seam markers", "[toolpath_beads]")
{
    GCodeProcessorResult result;
    result.moves = {
        move(EMoveType::Noop, 0, 0),
        move(EMoveType::Travel, 4, 0),
        move(EMoveType::Extrude, 5, 1),
        move(EMoveType::Seam, 99, 99),
        move(EMoveType::Extrude, 6, 0),
        move(EMoveType::Retract, 6, 0),
        move(EMoveType::Travel, 9, 0),
        move(EMoveType::Extrude, 10, 0)
    };
    result.moves[2].internal_only = result.moves[4].internal_only = true;
    result.moves[4].width = 0.5f;

    const auto beads = extract_toolpath_beads(result, std::nullopt);
    REQUIRE(beads.size() == 2);
    REQUIRE(beads[0].segments.size() == 2);
    CHECK(beads[0].start.x() == 4.f);
    CHECK(beads[0].segments[0].end.y() == 1.f);
    CHECK(beads[0].segments[1].end.x() == 6.f);
    CHECK(beads[0].segments[1].width == 0.5f);
    CHECK(beads[1].start.x() == 9.f);
}

TEST_CASE("Toolpath bead selection requires a reliable object label", "[toolpath_beads]")
{
    GCodeProcessorResult result;
    result.moves = {
        move(EMoveType::Noop, 0, 0),
        move(EMoveType::Extrude, 1, 0, GCodeExtrusionRole::ExternalPerimeter, 1),
        move(EMoveType::Extrude, 2, 0, GCodeExtrusionRole::Skirt),
        move(EMoveType::Extrude, 3, 0, GCodeExtrusionRole::SupportMaterial),
        move(EMoveType::Extrude, 4, 0, GCodeExtrusionRole::InternalInfill, 2)
    };

    const auto beads = extract_toolpath_beads(result, 2);
    REQUIRE(beads.size() == 1);
    CHECK(beads.front().object_id == 2);
    CHECK(beads.front().start.x() == 3.f);
    CHECK_THROWS_AS(extract_toolpath_beads(result, std::nullopt), std::runtime_error);
    CHECK_THROWS_AS(extract_toolpath_beads(result, 0), std::invalid_argument);

    result.moves.back().object_id = 0;
    CHECK_THROWS_AS(extract_toolpath_beads(result, 1), std::runtime_error);
    result.object_names = {"", "Part"};
    CHECK_THROWS_AS(extract_labeled_toolpath_beads(result), std::runtime_error);
    const auto single = extract_toolpath_beads(result, std::nullopt);
    REQUIRE(single.size() == 2);
    CHECK(single[0].object_id == 1);
    CHECK(single[1].object_id == 1);
}

TEST_CASE("Toolpath beads split on layer, extruder, or extrusion role changes", "[toolpath_beads]")
{
    GCodeProcessorResult result;
    result.moves = {
        move(EMoveType::Noop, 0, 0),
        move(EMoveType::Extrude, 1, 0),
        move(EMoveType::Extrude, 2, 0),
        move(EMoveType::Extrude, 3, 0),
        move(EMoveType::Extrude, 4, 0, GCodeExtrusionRole::BridgeInfill)
    };
    result.moves[2].layer_id = result.moves[3].layer_id = result.moves[4].layer_id = 2;
    result.moves[3].extruder_id = result.moves[4].extruder_id = 1;

    const auto beads = extract_toolpath_beads(result, std::nullopt);
    REQUIRE(beads.size() == 4);
    CHECK(beads[1].layer_id == 2);
    CHECK(beads[2].extruder_id == 1);
    CHECK(beads[3].role == GCodeExtrusionRole::BridgeInfill);
}

TEST_CASE("Toolpath beads identify two instances from actual sliced G-code", "[toolpath_beads]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"gcode_label_objects", "octoprint"},
        {"layer_height", "0.3"},
        {"fill_density", "20%"},
        {"skirts", "1"}
    });
    Print print;
    Model model;
    Test::init_print({Test::TestMesh::cube_20x20x20}, print, model, config, true, 2);
    struct TempGcode {
        boost::filesystem::path path = boost::filesystem::temp_directory_path() /
            boost::filesystem::unique_path("step-toolpaths-%%%%-%%%%.gcode");
        ~TempGcode() {
            boost::system::error_code ignored;
            boost::filesystem::remove(path, ignored);
        }
    } scratch;
    GCodeProcessorResult result;
    print.process();
    print.export_gcode(scratch.path.string(), &result);
    REQUIRE_FALSE(result.moves.empty());
    result.reset();
    print.export_gcode(scratch.path.string(), &result);
    REQUIRE_FALSE(result.moves.empty());
    REQUIRE(result.object_names.size() == 3);
    CHECK(result.object_names[1] != result.object_names[2]);
    CHECK_THROWS_AS(extract_toolpath_beads(result, std::nullopt), std::runtime_error);
    const auto all_beads = extract_labeled_toolpath_beads(result);
    for (uint16_t id : {1, 2}) {
        const auto beads = extract_toolpath_beads(result, id);
        REQUIRE_FALSE(beads.empty());
        CHECK(std::count_if(all_beads.begin(), all_beads.end(), [id](const ToolpathBead &bead) {
            return bead.object_id == id;
        }) == beads.size());
        CHECK(std::all_of(beads.begin(), beads.end(), [id](const ToolpathBead &bead) {
            return bead.object_id == id && bead.role != GCodeExtrusionRole::Skirt;
        }));
        CHECK(std::any_of(beads.begin(), beads.end(), [](const ToolpathBead &bead) {
            return bead.role == GCodeExtrusionRole::InternalInfill;
        }));
    }
}
