#define CATCH_CONFIG_MAIN
#include <catch2/catch.hpp>

#include "StepToolpaths.hpp"
#include "StepLayerJoin.hpp"
#include "StepObjectFusion.hpp"

#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepBndLib.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <STEPCAFControl_Reader.hxx>
#include <TDataStd_Name.hxx>
#include <TDocStd_Document.hxx>
#include <TopExp_Explorer.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <random>

namespace Slic3r {
extern "C" bool write_toolpaths_step_with_progress(const std::string &, const std::vector<StepBead> &,
    const StepToolpathOptions &, const StepExportProgress &, std::string &);
}

namespace {

namespace fs = std::filesystem;
using Slic3r::StepBead;
using Slic3r::StepExportEvent;
using Slic3r::StepExportPhase;
using Slic3r::StepExportUpdate;
using Slic3r::StepToolpathGrouping;
using Slic3r::StepToolpathOptions;
constexpr double pi = 3.14159265358979323846;

struct TestDirectory
{
    TestDirectory()
    {
        std::random_device random;
        const auto root = fs::temp_directory_path();
        for (int attempt = 0; attempt < 20; ++attempt) {
            path = root / fs::u8path("Slic3r-STEP-\xc3\xa9-" + std::to_string(random()));
            if (fs::create_directory(path))
                return;
        }
        throw std::runtime_error("Cannot create STEP test directory");
    }

    ~TestDirectory()
    {
        std::error_code ignored;
        fs::remove(path / "geometry.step", ignored);
        fs::remove(path, ignored);
    }

    fs::path path;
};

std::string utf8_path(const fs::path &path)
{
    const auto text = path.u8string();
    return {reinterpret_cast<const char *>(text.data()), text.size()};
}

bool write_step(const fs::path &path, const std::vector<StepBead> &beads,
                const Slic3r::StepExportProgress &progress, std::string &error,
                const StepToolpathOptions &options = {})
{
    return Slic3r::write_toolpaths_step_with_progress(utf8_path(path), beads, options, progress, error);
}

StepBead line_at(double x, uint16_t layer = 1, bool bridge = false)
{
    return {{x, 0.0, 0.2}, layer, bridge, {{{x + 10, 0.0, 0.2}, 0.45, 0.20}}};
}

struct StepReader
{
    explicit StepReader(const fs::path &file)
    {
        STEPCAFControl_Reader reader;
        REQUIRE(reader.ReadFile(utf8_path(file).c_str()) == IFSelect_RetDone);
        REQUIRE(reader.Transfer(document));
        tool = XCAFDoc_DocumentTool::ShapeTool(document->Main());
        tool->GetFreeShapes(roots);
        REQUIRE(roots.Length() == 1);
    }

    Handle(TDocStd_Document) document = new TDocStd_Document("BinXCAF");
    Handle(XCAFDoc_ShapeTool) tool;
    TDF_LabelSequence roots;
};

std::vector<TopoDS_Shape> solids(const TopoDS_Shape &shape)
{
    std::vector<TopoDS_Shape> result;
    for (TopExp_Explorer explorer(shape, TopAbs_SOLID); explorer.More(); explorer.Next()) {
        result.push_back(explorer.Current());
        CHECK(BRepCheck_Analyzer(result.back()).IsValid());
    }
    return result;
}

std::vector<StepBead> read_layer_segments(const char *fixture, uint16_t layer)
{
    std::ifstream input(fs::path(SLIC3R_STEP_TOOLPATH_TEST_DATA) / fixture);
    REQUIRE(input.is_open());
    std::vector<StepBead> beads;
    float x, y, z, end_x, end_y, end_z, width, height;
    bool bridge;
    while (input >> x >> y >> z >> end_x >> end_y >> end_z >> width >> height >> bridge)
        beads.push_back({{x, y, z}, layer, bridge, {{{end_x, end_y, end_z}, width, height}}});
    REQUIRE(input.eof());
    return beads;
}

} // namespace

TEST_CASE("Object fusion finds another stack partition after a rejected join", "[step_toolpaths]")
{
    std::vector<TopoDS_Shape> layers;
    for (int z = 0; z < 4; ++z)
        layers.push_back(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, z), 1, 1, 1).Shape());

    bool rejected_balanced_join = false;
    const bool cancelled = false;
    const auto join = [&](const TopoDS_Shape &lower, const TopoDS_Shape &upper,
                          size_t first, size_t last) -> TopoDS_Shape {
        GProp_GProps properties;
        BRepGProp::VolumeProperties(lower, properties);
        if (first == 0 && last == layers.size() && properties.Mass() == Approx(2.0)) {
            rejected_balanced_join = true;
            return {};
        }
        return BRepAlgoAPI_Fuse(lower, upper).Shape();
    };
    const auto joined = Slic3r::fuse_object_layers(layers, join, cancelled);
    REQUIRE(rejected_balanced_join);
    REQUIRE_FALSE(joined.shape.IsNull());
    CHECK(joined.separate_at.empty());
    CHECK(solids(joined.shape).size() == 1);
    GProp_GProps properties;
    BRepGProp::VolumeProperties(joined.shape, properties);
    CHECK(properties.Mass() == Approx(4.0));
}

TEST_CASE("Object fusion retains only intervals that do not overlap", "[step_toolpaths]")
{
    const bool cancelled = false;
    const auto join = [](const TopoDS_Shape &lower, const TopoDS_Shape &upper,
                         size_t first, size_t last) -> TopoDS_Shape {
        if (first == 0 && last == 2)
            return BRepAlgoAPI_Fuse(lower, upper).Shape();
        return {};
    };
    std::vector<TopoDS_Shape> layers;
    for (int z = 0; z < 4; ++z)
        layers.push_back(BRepPrimAPI_MakeBox(gp_Pnt(0, 0, z), 1, 1, 1).Shape());
    auto result = Slic3r::fuse_object_layers(layers, join, cancelled);
    REQUIRE_FALSE(result.shape.IsNull());
    const std::vector<size_t> expected_boundaries{2, 3};
    CHECK(result.separate_at == expected_boundaries);
    CHECK(solids(result.shape).size() == 3);
    GProp_GProps properties;
    BRepGProp::VolumeProperties(result.shape, properties);
    CHECK(properties.Mass() == Approx(4.0));

    layers.back() = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 2.5), 1, 1, 1).Shape();
    result = Slic3r::fuse_object_layers(layers, join, cancelled);
    CHECK(result.shape.IsNull());
}

TEST_CASE("Honeycomb cube layer exports valid solids in full fusion", "[step_toolpaths]")
{
    // Layer 10 of a sliced 20 × 20 × 3.5 mm cube with five perimeters and 42% honeycomb infill.
    const auto beads = read_layer_segments("honeycomb-layer-10.txt", 10);
    REQUIRE(beads.size() == 98);

    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    StepToolpathOptions options;
    options.grouping = StepToolpathGrouping::FuseByObject;
    std::string error;
    const bool saved = write_step(file, beads, {}, error, options);
    INFO(error);
    REQUIRE(saved);
    // The 98 mid-plane rectangles form 34 disconnected components.
    REQUIRE(error == "Object 1 (34)");

    const StepReader reader(file);
    const auto shape = reader.tool->GetShape(reader.roots.Value(1));
    const auto bodies = solids(shape);
    REQUIRE_FALSE(bodies.empty());
    CHECK(bodies.size() == 34);
    CHECK(BRepCheck_Analyzer(shape).IsValid());
}

TEST_CASE("Forme-Box layer 7 survives the full fusion export", "[step_toolpaths]")
{
    // Taken from the in-memory G-code result for the 15-layer Forme-Box.3mf project.
    const auto beads = read_layer_segments("forme-box-layer-7.txt", 7);
    REQUIRE(beads.size() == 798);
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    StepToolpathOptions options;
    options.grouping = StepToolpathGrouping::FuseByObject;
    std::string error;
    const bool saved = write_step(file, beads, {}, error, options);
    INFO(error);
    REQUIRE(saved);
    REQUIRE(error.empty());

    const StepReader reader(file);
    const auto shape = reader.tool->GetShape(reader.roots.Value(1));
    REQUIRE(BRepCheck_Analyzer(shape).IsValid());
    const auto bodies = solids(shape);
    REQUIRE_FALSE(bodies.empty());
    CHECK(bodies.size() < beads.size());
    Bnd_Box bounds;
    BRepBndLib::AddOptimal(shape, bounds, false, false);
    CHECK(bounds.CornerMax().X() - bounds.CornerMin().X() == Approx(39.866).margin(0.002));
    CHECK(bounds.CornerMax().Y() - bounds.CornerMin().Y() == Approx(39.866).margin(0.002));
    CHECK(bounds.CornerMin().Z() == Approx(1.3).margin(1e-5));
    CHECK(bounds.CornerMax().Z() == Approx(1.5).margin(1e-5));
    GProp_GProps properties;
    BRepGProp::VolumeProperties(shape, properties);
    // Independent XY slice integral gives 172.029 to 172.059 mm^3.
    CHECK(bodies.size() == 1);
    CHECK(properties.Mass() == Approx(172.044).margin(.05));

    // The many flat patches of this layer can share their support plane.
    // Integer REALs still need a decimal point in Part 21, even for zero.
    std::ifstream input(file);
    size_t planes = 0, faces = 0;
    bool compact_normal = false;
    for (std::string row; std::getline(input, row);) {
        planes += row.find("=PLANE(") != std::string::npos;
        faces += row.find("=FACE_SURFACE(") != std::string::npos;
        if (row.find("=DIRECTION(") != std::string::npos &&
            row.find("0.,") != std::string::npos && row.find("1.))") != std::string::npos)
            compact_normal = true;
    }
    CHECK(planes > 0);
    CHECK(planes < faces);
    CHECK(compact_normal);
}

TEST_CASE("Horizontal layer join preserves an enclosed cavity", "[step_toolpaths]")
{
    const TopoDS_Shape left = BRepPrimAPI_MakeBox(2, 4, 1).Shape();
    const TopoDS_Shape right = BRepPrimAPI_MakeBox(gp_Pnt(2, 0, 0), 2, 4, 1).Shape();
    const TopoDS_Shape base = BRepAlgoAPI_Fuse(left, right).Shape();
    const TopoDS_Shape wall_block = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 1), 4, 4, 2).Shape();
    const TopoDS_Shape hole = BRepPrimAPI_MakeBox(gp_Pnt(1, 1, 1), 2, 2, 2).Shape();
    const TopoDS_Shape walls = BRepAlgoAPI_Cut(wall_block, hole).Shape();
    const TopoDS_Shape lower = Slic3r::join_step_layers(base, walls, 1, 1, {});
    REQUIRE_FALSE(lower.IsNull());
    const TopoDS_Shape roof = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 3), 4, 4, 1).Shape();
    const TopoDS_Shape joined = Slic3r::join_step_layers(lower, roof, 3, 3, {});
    REQUIRE_FALSE(joined.IsNull());
    CHECK(solids(joined).size() == 1);
    GProp_GProps properties;
    BRepGProp::VolumeProperties(joined, properties);
    CHECK(properties.Mass() == Approx(56.0));
}

TEST_CASE("Object fusion handles a bridge overlap before stacking layers", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto at_height = [](uint16_t layer, double z, bool bridge) {
        return StepBead{{0, 0, z}, layer, bridge, {{{10, 0, z}, 0.3, 0.2}}};
    };
    const std::vector<StepBead> beads{at_height(1, 0.2, false), at_height(2, 0.4, false), at_height(3, 0.6, true)};
    StepToolpathOptions options;
    options.grouping = StepToolpathGrouping::FuseByObject;
    std::string error;
    const auto file = folder.path / "geometry.step";
    REQUIRE(write_step(file, beads, {}, error, options));
    const StepReader reader(file);
    const auto shape = reader.tool->GetShape(reader.roots.Value(1));
    CHECK(solids(shape).size() == 1);
    GProp_GProps properties;
    BRepGProp::VolumeProperties(shape, properties);
    // The bridge overlaps the second layer. Its full volume cannot be added.
    CHECK(properties.Mass() > 1.1);
    CHECK(properties.Mass() < 1.73);
    CHECK(error.empty());
}

TEST_CASE("STEP toolpaths contain named layers and closed solids", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    std::string error;
    REQUIRE(write_step(file, {line_at(0), line_at(15, 2)}, {}, error));
    REQUIRE(error.empty());

    const StepReader reader(file);
    TDF_LabelSequence layers;
    REQUIRE(reader.tool->GetComponents(reader.roots.Value(1), layers));
    REQUIRE(layers.Length() == 2);
    for (int i = 1; i <= 2; ++i) {
        TDF_Label referred;
        Handle(TDataStd_Name) name;
        REQUIRE(reader.tool->GetReferredShape(layers.Value(i), referred));
        REQUIRE(referred.FindAttribute(TDataStd_Name::GetID(), name));
        CHECK(name->Get().IsEqual(TCollection_ExtendedString(("Layer " + std::to_string(i)).c_str())));
    }

    const auto parts = solids(reader.tool->GetShape(reader.roots.Value(1)));
    REQUIRE(parts.size() == 2);
    Bnd_Box bounds;
    BRepBndLib::AddOptimal(parts.front(), bounds, false, false);
    double xmin, ymin, zmin, xmax, ymax, zmax;
    bounds.Get(xmin, ymin, zmin, xmax, ymax, zmax);
    CHECK(xmin == Approx(0.0).margin(1e-5));
    CHECK(xmax == Approx(10.0).margin(1e-5));
    CHECK(ymax - ymin == Approx(0.45).margin(1e-5));
    CHECK(zmin == Approx(0.0).margin(1e-5));
    CHECK(zmax == Approx(0.2).margin(1e-5));
    GProp_GProps volume;
    BRepGProp::VolumeProperties(parts.front(), volume);
    CHECK(volume.Mass() == Approx(0.814159265).epsilon(0.005));
    CHECK(xmax < 15);
}

TEST_CASE("STEP toolpaths round-trip loops, turns, variable widths, arcs and bridges", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    const StepBead loop{{0, 0, .2}, 1, false,
        {{{4, 0, .2}, .45, .2}, {{4, 4, .2}, .45, .2}, {{0, 4, .2}, .45, .2}, {{0, 0, .2}, .45, .2}}};
    const StepBead turn{{10, 0, .2}, 2, false, {{{15, 0, .2}, .4, .2}, {{15, 5, .2}, .6, .2}}};
    StepBead arc{{25, 0, .2}, 3, false, {}};
    for (int i = 1; i <= 16; ++i) {
        const double angle = i * pi / 16;
        arc.segments.push_back({{22 + 3 * std::cos(angle), 3 * std::sin(angle), .2}, .45, .2});
    }
    std::string error;
    INFO(error);
    REQUIRE(write_step(file, {loop, turn, arc, line_at(35, 4, true)}, {}, error, {StepToolpathGrouping::FuseByLayer, {}}));
    const StepReader reader(file);
    const auto parts = solids(reader.tool->GetShape(reader.roots.Value(1)));
    REQUIRE(parts.size() == 4);
    GProp_GProps volume;
    BRepGProp::VolumeProperties(parts[3], volume);
    CHECK(volume.Mass() == Approx(10 * pi * .45 * .45 / 4).epsilon(.005));
    Bnd_Box turn_bounds;
    BRepBndLib::AddOptimal(parts[1], turn_bounds, false, false);
    double xmin, ymin, zmin, xmax, ymax, zmax;
    turn_bounds.Get(xmin, ymin, zmin, xmax, ymax, zmax);
    CHECK(xmax == Approx(15.3).margin(1e-4));
    Bnd_Box arc_bounds;
    BRepBndLib::AddOptimal(parts[2], arc_bounds, false, false);
    arc_bounds.Get(xmin, ymin, zmin, xmax, ymax, zmax);
    CHECK(ymax == Approx(3.225).margin(.01));
}

TEST_CASE("STEP export separates G-code segments and fuses only within the chosen group", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    StepBead base = line_at(0);
    base.segments[0].end[0] = 5;
    base.segments.push_back({{10, 0, .2}, .45, .2});
    StepBead overlap = line_at(5);
    StepBead stacked = line_at(0, 2);
    stacked.start[2] = stacked.segments[0].end[2] = .4;
    StepBead isolated = line_at(30);
    StepBead second_object = line_at(60);
    base.object_id = overlap.object_id = stacked.object_id = isolated.object_id = 1;
    second_object.object_id = 2;
    const std::vector<StepBead> beads{base, overlap, stacked, isolated, second_object};
    std::string error;

    REQUIRE(write_step(file, beads, {}, error));
    {
        const StepReader reader(file);
        CHECK(solids(reader.tool->GetShape(reader.roots.Value(1))).size() == 6);
    }

    REQUIRE(write_step(file, beads, {}, error, {StepToolpathGrouping::FuseByLayer, {}}));
    {
        const StepReader reader(file);
        TDF_LabelSequence groups;
        REQUIRE(reader.tool->GetComponents(reader.roots.Value(1), groups));
        REQUIRE(groups.Length() == 3);
        const auto first_layer = solids(reader.tool->GetShape(groups.Value(1)));
        REQUIRE(first_layer.size() == 2);
        GProp_GProps volume;
        BRepGProp::VolumeProperties(reader.tool->GetShape(groups.Value(1)), volume);
        CHECK(volume.Mass() == Approx(2.03539816).epsilon(0.005));
    }

    const StepToolpathOptions options{StepToolpathGrouping::FuseByObject, {"", "Cube A", "Cube B"}};
    REQUIRE(write_step(file, beads, {}, error, options));
    {
        const StepReader reader(file);
        TDF_LabelSequence groups;
        REQUIRE(reader.tool->GetComponents(reader.roots.Value(1), groups));
        REQUIRE(groups.Length() == 2);
        const auto first_object = reader.tool->GetShape(groups.Value(1));
        CHECK(solids(first_object).size() == 2);
        CHECK(solids(reader.tool->GetShape(groups.Value(2))).size() == 1);
        GProp_GProps volume;
        BRepGProp::VolumeProperties(first_object, volume);
        CHECK(volume.Mass() == Approx(2.84955743).epsilon(0.005));
        TDF_Label part;
        Handle(TDataStd_Name) name;
        REQUIRE(reader.tool->GetReferredShape(groups.Value(2), part));
        REQUIRE(part.FindAttribute(TDataStd_Name::GetID(), name));
        CHECK(name->Get().IsEqual(TCollection_ExtendedString("Cube B")));
    }

    std::vector<StepExportPhase> phases;
    auto grouped = options;
    grouped.grouping = StepToolpathGrouping::GroupByObject;
    REQUIRE(write_step(file, beads, [&phases](const StepExportUpdate &update) {
        if (phases.empty() || phases.back() != update.phase)
            phases.push_back(update.phase);
        return true;
    }, error, grouped));
    CHECK(error.empty());
    CHECK(phases == std::vector<StepExportPhase>{StepExportPhase::Build, StepExportPhase::Assemble,
        StepExportPhase::Transfer, StepExportPhase::Write, StepExportPhase::Publish});
    {
        const StepReader reader(file);
        TDF_LabelSequence groups;
        REQUIRE(reader.tool->GetComponents(reader.roots.Value(1), groups));
        REQUIRE(groups.Length() == 2);
        CHECK(solids(reader.tool->GetShape(groups.Value(1))).size() == 4);
        CHECK(solids(reader.tool->GetShape(groups.Value(2))).size() == 1);
    }
}

TEST_CASE("STEP export keeps the previous file on failure and cancellation", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    {
        std::ofstream previous(file);
        previous << "previous";
    }
    std::string error;
    StepBead invalid = line_at(0, 2);
    invalid.segments.front().height = 0;
    CHECK_FALSE(write_step(file, {line_at(0), invalid}, {}, error));
    CHECK(error.find("Layer 2, bead 2") != std::string::npos);
    CHECK_FALSE(write_step(file, {line_at(0)},
        [](const StepExportUpdate &update) { return update.phase != StepExportPhase::Publish; }, error));
    CHECK(error.empty());
    size_t transfer_checks = 0;
    CHECK_FALSE(write_step(file, {line_at(0), line_at(15, 2)},
        [&transfer_checks](const StepExportUpdate &update) {
            return update.phase != StepExportPhase::Transfer || ++transfer_checks < 2;
        }, error));
    CHECK(transfer_checks == 2);
    CHECK(error.empty());
    CHECK_FALSE(write_step(file, {line_at(0), line_at(5)},
        [](const StepExportUpdate &update) { return update.phase != StepExportPhase::FuseLayers; }, error,
        {StepToolpathGrouping::FuseByLayer, {}}));
    CHECK(error.empty());
    bool stopped_worker = false;
    CHECK_FALSE(write_step(file, {line_at(0), line_at(5)},
        [&](const StepExportUpdate &update) {
            stopped_worker = update.phase == StepExportPhase::FuseLayers && update.event == Slic3r::StepExportEvent::Update;
            return !stopped_worker;
        }, error, {StepToolpathGrouping::FuseByLayer, {}}));
    CHECK(stopped_worker);
    CHECK(error.empty());
    std::ifstream previous(file);
    CHECK(std::string(std::istreambuf_iterator<char>(previous), {}) == "previous");
    previous.close();
    REQUIRE(write_step(file, {line_at(0)}, {}, error));
    CHECK(std::distance(fs::directory_iterator(folder.path), fs::directory_iterator()) == 1);
}

TEST_CASE("Forme-Box parallel fill conserves material under translation and permutation", "[step_toolpaths]")
{
    auto beads = read_layer_segments("forme-box-3-97-120.txt", 3);
    REQUIRE(beads.size() == 24);
    TestDirectory folder;
    StepToolpathOptions options{StepToolpathGrouping::FuseByLayer, {}};
    std::string error;
    const auto file = folder.path / "fill.step";
    for (int variant = 0; variant < 2; ++variant) {
        REQUIRE(write_step(file, beads, {}, error, options));
        REQUIRE(error.empty());
        const StepReader reader(file);
        const auto shape = reader.tool->GetShape(reader.roots.Value(1));
        REQUIRE(solids(shape).size() == 1);
        GProp_GProps properties;
        BRepGProp::VolumeProperties(shape, properties);
        CHECK(properties.Mass() == Approx(31.108).margin(.015));
        std::reverse(beads.begin(), beads.end());
        for (auto &bead : beads) {
            bead.start[2] += 1.8;
            bead.segments.front().end[2] += 1.8;
        }
    }
}

TEST_CASE("Faceted object exports an enclosed cavity with inward orientation", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "cavity.step";
    const auto cap = [](double z, uint16_t layer) {
        return StepBead{{-2.5, 0., z}, layer, false, {{{2.5, 0., z}, 5., .2}}};
    };
    StepBead wall{{-1., -1., .4}, 2, false, {
        {{1., -1., .4}, .6, .2}, {{1., 1., .4}, .6, .2},
        {{-1., 1., .4}, .6, .2}, {{-1., -1., .4}, .6, .2}}};
    std::string error;
    auto saved = write_step(file, {cap(.2, 1), wall, cap(.6, 3)}, {}, error,
                            {StepToolpathGrouping::FuseByObject, {}});
    INFO(error);
    REQUIRE(saved);
    REQUIRE(error.empty());
    const StepReader reader(file);
    const auto bodies = solids(reader.tool->GetShape(reader.roots.Value(1)));
    REQUIRE(bodies.size() == 1);
    int shells = 0;
    for (TopExp_Explorer shell(bodies.front(), TopAbs_SHELL); shell.More(); shell.Next())
        ++shells;
    CHECK(shells == 2);
    CHECK(BRepClass3d_SolidClassifier(bodies.front(), gp_Pnt(0., 0., .3), 1e-6).State() == TopAbs_OUT);
    CHECK(BRepClass3d_SolidClassifier(bodies.front(), gp_Pnt(1., 0., .3), 1e-6).State() == TopAbs_IN);
}

TEST_CASE("Rectangular STEP unions footprints and uses the print planes for bridges", "[step_toolpaths]")
{
    TestDirectory folder;
    const auto file = folder.path / "geometry.step";
    StepBead first = line_at(0), bridge = line_at(0, 2, true);
    first.start[2] = first.segments.front().end[2] = .30;
    first.segments.front().height = .30;
    bridge.start[2] = bridge.segments.front().end[2] = .45;
    bridge.segments.front().height = .45;
    // Both layers cover 10 x .45 mm. A duplicate footprint must add no material.
    for (auto mode : {StepToolpathGrouping::RectangularByLayer, StepToolpathGrouping::RectangularByObject}) {
        std::string error;
        bool saved = write_step(file, {first, first, bridge}, {}, error, {mode, {}});
        INFO(error);
        REQUIRE(saved);
        REQUIRE(error.empty());
        const StepReader reader(file);
        const auto shape = reader.tool->GetShape(reader.roots.Value(1));
        REQUIRE(solids(shape).size() == (mode == StepToolpathGrouping::RectangularByLayer ? 2 : 1));
        GProp_GProps properties;
        BRepGProp::VolumeProperties(shape, properties);
        CHECK(properties.Mass() == Approx(10 * .45 * .45).margin(1e-6));
        // A section corner which would lie outside the rounded bead.
        CHECK(BRepClass3d_SolidClassifier(shape, gp_Pnt(5., .22, .448), 1e-7).State() == TopAbs_IN);
    }
}
