#include "StepToolpaths.hpp"
#include "StepFacetedFusion.hpp"
#include "occtwrapper_export.h"

#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFill.hxx>
#include <BRepLib.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Precision.hxx>
#include <STEPCAFControl_Writer.hxx>
#include <Standard_Failure.hxx>
#include <TCollection_ExtendedString.hxx>
#include <TDataStd_Name.hxx>
#include <TDocStd_Document.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Wire.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>
#include <gp_Circ.hxx>
#include <gp_Elips.hxx>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <map>
#include <random>
#include <stdexcept>
#include <tuple>

namespace Slic3r {
namespace {

namespace fs = std::filesystem;
constexpr double pi = 3.14159265358979323846;
constexpr double tolerance = 1e-6;

struct Profile
{
    double width;
    double height;

    bool stadium() const { return width > height + tolerance; }
};

struct BeadSections
{
    std::vector<gp_Pnt> points;
    std::vector<Profile> profiles;
    std::vector<gp_Vec> tangents;
    std::vector<double> lengths;
};

gp_Pnt as_point(const std::array<double, 3> &xyz)
{
    if (!std::all_of(xyz.begin(), xyz.end(), [](double value) { return std::isfinite(value); }))
        throw std::invalid_argument("Non-finite point");
    return {xyz[0], xyz[1], xyz[2]};
}

BeadSections make_sections(const StepBead &bead)
{
    BeadSections sections;
    sections.points.push_back(as_point(bead.start));
    for (const StepBeadSegment &segment : bead.segments) {
        const double height = bead.bridge ? segment.width : segment.height;
        if (!std::isfinite(segment.width) || segment.width <= tolerance ||
            !std::isfinite(height) || height <= tolerance)
            throw std::invalid_argument("Invalid width or height");
        const gp_Pnt end = as_point(segment.end);
        const gp_Pnt &start = sections.points.back();
        gp_Vec tangent(end.X() - start.X(), end.Y() - start.Y(), 0.0);
        const double length = tangent.Magnitude();
        if (length <= tolerance)
            throw std::invalid_argument("Extrusion has no horizontal length");
        sections.points.push_back(end);
        sections.profiles.push_back({segment.width, height});
        sections.tangents.push_back(tangent / length);
        sections.lengths.push_back(length);
    }
    return sections;
}

TopoDS_Edge conic_edge(const gp_Ax2 &axis, double major, double minor, double start, double end)
{
    if (major == minor)
        return BRepBuilderAPI_MakeEdge(gp_Circ(axis, major), start, end);
    return BRepBuilderAPI_MakeEdge(gp_Elips(axis, major, minor), start, end);
}

TopoDS_Wire section_wire(const gp_Pnt &top, Profile profile, const gp_Vec &tangent, double stretch = 1.0)
{
    const gp_Vec lateral(-tangent.Y(), tangent.X(), 0.0);
    const gp_Vec up(0.0, 0.0, 1.0);
    const gp_Dir normal(lateral.Crossed(up));
    const gp_Pnt center = top.Translated(up * (-0.5 * profile.height));
    const double half_height = profile.height * 0.5;
    const double half_width = profile.width * 0.5 * stretch;
    BRepBuilderAPI_MakeWire wire;

    if (profile.stadium()) {
        const double half_flat = (profile.width - profile.height) * 0.5 * stretch;
        const gp_Pnt right = center.Translated(lateral * half_flat);
        const gp_Pnt left = center.Translated(lateral * -half_flat);
        const gp_Dir lateral_dir(lateral);
        wire.Add(BRepBuilderAPI_MakeEdge(left.Translated(up * -half_height), right.Translated(up * -half_height)));
        wire.Add(conic_edge(gp_Ax2(right, normal, lateral_dir), half_height * stretch, half_height, -pi / 2, pi / 2));
        wire.Add(BRepBuilderAPI_MakeEdge(right.Translated(up * half_height), left.Translated(up * half_height)));
        wire.Add(conic_edge(gp_Ax2(left, normal, lateral_dir), half_height * stretch, half_height, pi / 2, 3 * pi / 2));
    } else {
        // A circular bridge or an elliptical bead when the requested width
        // is smaller than the layer height.
        const bool horizontal_major = half_width >= half_height;
        const gp_Ax2 axis(center, normal, gp_Dir(horizontal_major ? lateral : up));
        const double major = std::max(half_width, half_height);
        const double minor = std::min(half_width, half_height);
        const double start = horizontal_major ? -pi / 2 : -pi;
        for (int quadrant = 0; quadrant < 4; ++quadrant)
            wire.Add(conic_edge(axis, major, minor, start + quadrant * pi / 2, start + (quadrant + 1) * pi / 2));
    }
    return wire.Wire();
}

bool can_miter(const BeadSections &s, size_t before, size_t after)
{
    const double cosine = std::clamp(s.tangents[before].Dot(s.tangents[after]), -1.0, 1.0);
    if (cosine < -0.75 || s.profiles[before].stadium() != s.profiles[after].stadium())
        return false;
    const double offset = 0.5 * s.profiles[before].width * std::sqrt((1 - cosine) / (1 + cosine));
    return offset < 0.45 * std::min(s.lengths[before], s.lengths[after]);
}

TopoDS_Wire corner_wire(const BeadSections &s, size_t before, size_t after, size_t point)
{
    gp_Vec bisector = s.tangents[before] + s.tangents[after];
    bisector.Normalize();
    return section_wire(s.points[point], s.profiles[before], bisector, 1.0 / bisector.Dot(s.tangents[after]));
}

TopoDS_Shape sewn_solid(BRepBuilderAPI_Sewing &sewing)
{
    sewing.Perform();
    const TopoDS_Shape &shell = sewing.SewedShape();
    if (shell.IsNull() || shell.ShapeType() != TopAbs_SHELL || sewing.NbFreeEdges() != 0)
        throw std::runtime_error("Profile sweep did not form a closed shell");
    TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(TopoDS::Shell(shell));
    if (!BRepLib::OrientClosedSolid(solid) || !BRepCheck_Analyzer(solid).IsValid())
        throw std::runtime_error("Profile sweep produced an invalid solid");
    return solid;
}

TopoDS_Shape make_prism(const BeadSections &s, size_t index)
{
    const TopoDS_Wire profile = section_wire(s.points[index], s.profiles[index], s.tangents[index]);
    const TopoDS_Face face = BRepBuilderAPI_MakeFace(profile);
    return BRepPrimAPI_MakePrism(face, gp_Vec(s.points[index], s.points[index + 1])).Shape();
}

void add_swept_segments(std::vector<TopoDS_Shape> &solids, const BeadSections &s,
                        size_t begin, size_t end, bool closed, bool separate)
{
    const TopoDS_Wire first = closed ? corner_wire(s, end - 1, begin, begin) :
        section_wire(s.points[begin], s.profiles[begin], s.tangents[begin]);
    TopoDS_Wire previous = first;
    BRepBuilderAPI_Sewing sweep(tolerance);
    for (size_t i = begin + 1; i <= end; ++i) {
        const TopoDS_Wire next = i < end ? corner_wire(s, i - 1, i, i) :
            (closed ? first : section_wire(s.points[i], s.profiles[i - 1], s.tangents[i - 1]));
        const TopoDS_Shape side = BRepFill::Shell(previous, next);
        if (separate) {
            BRepBuilderAPI_Sewing segment(tolerance);
            segment.Add(side);
            segment.Add(BRepBuilderAPI_MakeFace(previous).Face());
            segment.Add(BRepBuilderAPI_MakeFace(next).Face());
            solids.push_back(sewn_solid(segment));
        } else {
            sweep.Add(side);
        }
        previous = next;
    }
    if (!separate) {
        if (!closed) {
            sweep.Add(BRepBuilderAPI_MakeFace(first).Face());
            sweep.Add(BRepBuilderAPI_MakeFace(previous).Face());
        }
        solids.push_back(sewn_solid(sweep));
    }
}

std::vector<TopoDS_Shape> bead_solids(const StepBead &bead, StepToolpathGrouping grouping)
{
    const BeadSections s = make_sections(bead);
    const size_t count = s.profiles.size();
    std::vector<TopoDS_Shape> solids;
    if (count == 0)
        throw std::invalid_argument("Empty extrusion");

    for (size_t begin = 0; begin < count;) {
        size_t end = begin + 1;
        while (end < count && can_miter(s, end - 1, end))
            ++end;
        const bool closed = begin == 0 && end == count && count > 2 &&
            s.points.front().Distance(s.points.back()) <= tolerance && can_miter(s, count - 1, 0);
        const size_t saved_count = solids.size();
        // A run can have sections too close together for a valid ruled
        // surface. At those locations use capped segments with exact sizes.
        if (end == begin + 1) {
            solids.push_back(make_prism(s, begin));
        } else {
            try {
                add_swept_segments(solids, s, begin, end, closed, grouping == StepToolpathGrouping::SeparateSegments);
            } catch (const Standard_Failure &) {
                solids.resize(saved_count);
            } catch (const std::runtime_error &) {
                solids.resize(saved_count);
            }
            if (solids.size() == saved_count)
                for (size_t i = begin; i < end; ++i)
                    solids.push_back(make_prism(s, i));
        }
        begin = end;
    }
    return solids;
}

struct TemporaryDirectory
{
    explicit TemporaryDirectory(const fs::path &parent)
    {
        std::random_device random;
        for (int attempt = 0; attempt < 20; ++attempt) {
            path = parent / (".superslicer-step-" + std::to_string(random()));
            if (fs::create_directory(path))
                return;
        }
        throw std::runtime_error("Cannot reserve a temporary directory for the STEP file");
    }

    ~TemporaryDirectory()
    {
        std::error_code ignored;
        fs::remove(path / "toolpaths.step", ignored);
        fs::remove(path, ignored);
    }

    fs::path path;
};

class StepOperationProgress : public Message_ProgressIndicator
{
public:
    StepOperationProgress(const StepExportProgress &progress, StepExportPhase phase, size_t completed = 0, size_t total = 1)
        : m_progress(progress), m_update{phase, completed, total} {}

    bool cancelled() const { return m_cancelled.load(); }

private:
    Standard_Boolean UserBreak() override { return cancelled(); }

    void Show(const Message_ProgressScope &, const Standard_Boolean) override
    {
        m_update.active_fraction = GetPosition();
        if (!cancelled() && !m_progress(m_update))
            m_cancelled = true;
    }

    const StepExportProgress &m_progress;
    StepExportUpdate m_update;
    std::atomic<bool> m_cancelled{false};
};

TopoDS_Compound make_compound(const std::vector<TopoDS_Shape> &shapes)
{
    BRep_Builder builder;
    TopoDS_Compound compound;
    builder.MakeCompound(compound);
    for (const TopoDS_Shape &shape : shapes)
        builder.Add(compound, shape);
    return compound;
}

TDF_Label add_component(const Handle(XCAFDoc_ShapeTool) &tool, const TDF_Label &parent,
                        TDF_Label part, const std::string &name)
{
    TDataStd_Name::Set(part, TCollection_ExtendedString(name.c_str(), true));
    tool->AddComponent(parent, part, TopLoc_Location());
    return part;
}

} // namespace

extern "C" OCCTWRAPPER_EXPORT bool write_toolpaths_step_with_progress(
    const std::string &filename, const std::vector<StepBead> &beads,
    const StepToolpathOptions &options,
    const StepExportProgress &progress, std::string &error)
{
    error.clear();
    size_t index = 0;
    try {
        if (beads.empty())
            throw std::invalid_argument("No extrusions to export");
        const bool separate = options.grouping == StepToolpathGrouping::SeparateSegments;
        const bool by_layer = options.grouping == StepToolpathGrouping::FuseByLayer ||
                              options.grouping == StepToolpathGrouping::RectangularByLayer;
        const bool group_only = options.grouping == StepToolpathGrouping::GroupByObject;
        const bool full_fusion = fuse_by_object(options.grouping);
        const fs::path destination = fs::absolute(fs::u8path(filename));
        const TemporaryDirectory temp(destination.parent_path());
        const auto report = [&](const StepExportUpdate &update) { return !progress || progress(update); };
        if (by_layer || full_fusion) {
            index = beads.size(); // The fusion engine reports its own layer and bead context.
            const fs::path file = temp.path / "toolpaths.step";
            std::string warnings;
            if (!write_faceted_step(file, beads, options, progress, warnings) ||
                !report({StepExportPhase::Publish, 0, 1, 0.0, StepExportEvent::Begin}))
                return false;
            fs::rename(file, destination);
            error = std::move(warnings);
            return true;
        }
        if (!separate && !group_only)
            throw std::invalid_argument("Unknown STEP grouping mode");
        std::map<uint16_t, std::vector<TopoDS_Shape>> objects;
        const Handle(TDocStd_Document) document = new TDocStd_Document("BinXCAF");
        const Handle(XCAFDoc_ShapeTool) tool = XCAFDoc_DocumentTool::ShapeTool(document->Main());
        const TDF_Label assembly = tool->NewShape();
        TDataStd_Name::Set(assembly, "Extrusion toolpaths");
        std::map<uint16_t, TDF_Label> layers;
        size_t segment = 0;
        if (!report({StepExportPhase::Build, 0, beads.size(), 0.0, StepExportEvent::Begin}))
            return false;

        // Build independent geometry in bounded batches. Keep document changes
        // and progress callbacks on the calling thread, in original bead order.
        struct BeadGeometry {
            std::vector<TopoDS_Shape> solids;
            std::exception_ptr error;
        };
        constexpr size_t batch_size = 32;
        tbb::task_arena arena(std::min(8, tbb::this_task_arena::max_concurrency()));
        while (index < beads.size()) {
            const size_t first = index;
            std::vector<BeadGeometry> batch(std::min(batch_size, beads.size() - first));
            arena.execute([&] {
                tbb::parallel_for(size_t{0}, batch.size(), [&](size_t offset) {
                    try {
                        batch[offset].solids = bead_solids(beads[first + offset], options.grouping);
                    } catch (...) {
                        batch[offset].error = std::current_exception();
                    }
                });
            });
            for (const BeadGeometry &geometry : batch) {
                if (geometry.error)
                    std::rethrow_exception(geometry.error);
                const StepBead &bead = beads[index];
                if (separate) {
                    auto [entry, added] = layers.try_emplace(bead.layer_id);
                    if (added)
                        entry->second = add_component(tool, assembly, tool->NewShape(), "Layer " + std::to_string(bead.layer_id));
                    for (const TopoDS_Shape &shape : geometry.solids)
                        add_component(tool, entry->second, tool->AddShape(shape, false), "Segment " + std::to_string(++segment));
                } else {
                    auto &shapes = objects[bead.object_id];
                    shapes.insert(shapes.end(), geometry.solids.begin(), geometry.solids.end());
                }
                ++index;
                if (!report({StepExportPhase::Build, index, beads.size()}))
                    return false;
            }
        }
        const auto object_name = [&](uint16_t object) -> std::string {
            if (object > 0 && object < options.object_names.size() && !options.object_names[object].empty())
                return options.object_names[object];
            return "Object " + std::to_string(object == 0 ? 1 : object);
        };
        size_t completed_objects = 0;
        for (auto &[object, data] : objects) {
            const std::string name = object_name(object);
            if (!report({StepExportPhase::Assemble, completed_objects, objects.size() + 1, 0.0, StepExportEvent::Begin, name}))
                return false;
            const TopoDS_Shape shape = data.size() == 1 ? data.front() : make_compound(data);
            add_component(tool, assembly, tool->AddShape(shape, false), name);
            data.clear();
            ++completed_objects;
        }
        if (!report({StepExportPhase::Assemble, completed_objects, objects.size() + 1, 0.0, StepExportEvent::Begin}))
            return false;
        tool->UpdateAssemblies();
        if (!report({StepExportPhase::Transfer, 0, 1, 0.0, StepExportEvent::Begin}))
            return false;
        const fs::path file = temp.path / "toolpaths.step";
        const auto utf8 = file.u8string();
        STEPCAFControl_Writer writer;
        writer.SetNameMode(true);
        writer.SetColorMode(false);
        writer.SetLayerMode(false);
        writer.SetPropsMode(false);
        const Handle(StepOperationProgress) transfer_progress = progress ? new StepOperationProgress(progress, StepExportPhase::Transfer) : nullptr;
        const Message_ProgressRange transfer_range = Message_ProgressIndicator::Start(transfer_progress);
        const bool transferred = writer.Transfer(document, STEPControl_AsIs, nullptr, transfer_range);
        if ((!transfer_progress.IsNull() && transfer_progress->cancelled()) ||
            !report({StepExportPhase::Write, 0, 1, 0.0, StepExportEvent::Begin}))
            return false;
        if (!transferred || writer.Write(reinterpret_cast<const char *>(utf8.c_str())) != IFSelect_RetDone)
            throw std::runtime_error("Open CASCADE could not write the STEP assembly");
        if (!report({StepExportPhase::Publish, 0, 1, 0.0, StepExportEvent::Begin}))
            return false;
        fs::rename(file, destination);
        return true;
    } catch (const Standard_Failure &failure) {
        error = failure.GetMessageString() ? failure.GetMessageString() : "Open CASCADE error";
    } catch (const std::exception &failure) {
        error = failure.what();
    }
    if (index < beads.size())
        error = "Layer " + std::to_string(beads[index].layer_id) + ", bead " +
            std::to_string(index + 1) + ": " + error;
    return false;
}

} // namespace Slic3r
