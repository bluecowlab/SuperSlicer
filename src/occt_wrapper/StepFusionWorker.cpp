#include "StepLayerJoin.hpp"

#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBndLib.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepCheck_Result.hxx>
#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <BRep_Builder.hxx>
#include <BinTools.hxx>
#include <Bnd_Box.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Message_ProgressScope.hxx>
#include <ShapeFix_Edge.hxx>
#include <ShapeFix_Shape.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopTools_MapIteratorOfMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Vertex.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string_view>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;
constexpr double tolerance = 1e-6;
constexpr double bounds_tolerance = 10 * tolerance;
constexpr double bounds_check_tolerance = 1e-4;
constexpr double vertex_repair_limit = 5e-4;

class FileProgress : public Message_ProgressIndicator
{
public:
    explicit FileProgress(const fs::path &path) : m_path(path) {}

private:
    void Show(const Message_ProgressScope &, const Standard_Boolean) override
    {
        const double position = GetPosition();
        if (position - m_last >= 1e-4) {
            m_last = position;
            std::ofstream(m_path, std::ios::binary).put(static_cast<char>(int(position * 100)));
        }
    }

    const fs::path m_path;
    double m_last = 0;
};

std::array<double, 6> bounds(const TopoDS_Shape &shape)
{
    Bnd_Box box;
    BRepBndLib::AddOptimal(shape, box, false, false);
    std::array<double, 6> values;
    box.Get(values[0], values[1], values[2], values[3], values[4], values[5]);
    return values;
}

double volume(const TopoDS_Shape &shape)
{
    GProp_GProps properties;
    BRepGProp::VolumeProperties(shape, properties);
    return properties.Mass();
}

TopoDS_Shape repair_vertex_tolerances(const TopoDS_Shape &shape, const BRepCheck_Analyzer &check)
{
    TopTools_IndexedMapOfShape vertices;
    TopExp::MapShapes(shape, TopAbs_VERTEX, vertices);
    TopTools_MapOfShape edges;
    for (int i = 1; i <= vertices.Extent(); ++i) {
        const auto &result = check.Result(vertices(i));
        if (result.IsNull())
            continue;
        for (result->InitContextIterator(); result->MoreShapeInContext(); result->NextShapeInContext()) {
            const TopoDS_Shape &edge = result->ContextualShape();
            const auto &statuses = result->StatusOnShape();
            if (edge.ShapeType() == TopAbs_EDGE &&
                std::find(statuses.begin(), statuses.end(), BRepCheck_InvalidPointOnCurve) != statuses.end())
                edges.Add(edge);
        }
    }
    if (edges.IsEmpty())
        return {};

    BRepBuilderAPI_Copy copy(shape, false);
    ShapeFix_Edge repair;
    for (TopTools_MapIteratorOfMapOfShape edge(edges); edge.More(); edge.Next())
        repair.FixVertexTolerance(TopoDS::Edge(copy.ModifiedShape(edge.Key())));
    for (int i = 1; i <= vertices.Extent(); ++i) {
        const double original = BRep_Tool::Tolerance(TopoDS::Vertex(vertices(i)));
        const double repaired = BRep_Tool::Tolerance(TopoDS::Vertex(copy.ModifiedShape(vertices(i))));
        if (repaired > std::max(original, vertex_repair_limit))
            return {};
    }
    return copy.Shape();
}

TopoDS_Shape validated_union(TopoDS_Shape shape, const std::array<double, 6> &extent,
                            double expected_volume, const Message_ProgressRange &range, std::string &diagnostic)
{
    if (shape.IsNull())
        return {};
    Message_ProgressScope progress(range, nullptr, 4);
    const BRepCheck_Analyzer check(shape, true, true);
    bool valid = check.IsValid();
    progress.Next().Close();
    if (!valid) {
        TopoDS_Shape repaired = repair_vertex_tolerances(shape, check);
        if (!repaired.IsNull() && BRepCheck_Analyzer(repaired, true, true).IsValid()) {
            shape = std::move(repaired);
            valid = true;
        }
    }
    if (!valid) {
        // A non-destructive Boolean can still share topology with its operands.
        BRepBuilderAPI_Copy copy(shape, false);
        ShapeFix_Shape healer(copy.Shape());
        healer.SetPrecision(tolerance);
        healer.SetMaxTolerance(bounds_tolerance);
        healer.Perform(progress.Next(2));
        shape = healer.Shape();
        valid = !shape.IsNull() && BRepCheck_Analyzer(shape, true, true).IsValid();
    } else {
        progress.Next(2).Close();
    }
    TopExp_Explorer solids(shape, TopAbs_SOLID);
    if (!solids.More() || !valid) {
        diagnostic = "the union did not produce valid closed solids";
        return {};
    }
    const auto fused_bounds = bounds(shape);
    double bounds_change = 0;
    for (size_t i = 0; i < extent.size(); ++i)
        bounds_change = std::max(bounds_change, std::abs(extent[i] - fused_bounds[i]));
    if (bounds_change > bounds_check_tolerance) {
        std::ostringstream message;
        message << "the union changed the geometry bounds by " << std::setprecision(4) << bounds_change << " mm";
        diagnostic = message.str();
        return {};
    }

    if (expected_volume > 0) {
        if (std::abs(volume(shape) - expected_volume) > std::max(tolerance, expected_volume * 1e-4)) {
            diagnostic = "the union did not preserve the volume of the layers";
            return {};
        }
    }

    const TopoDS_Shape first = solids.Current();
    solids.Next();
    return solids.More() ? shape : first;
}

TopoDS_Shape fuse(const TopoDS_Shape &input, const std::vector<TopoDS_Shape> &shapes,
                  bool stacked_layers, bool use_glue, double fuzzy, const Message_ProgressRange &range,
                  std::string &diagnostic)
{
    auto extent = bounds(shapes.front());
    bool disjoint_in_z = stacked_layers;
    bool separated = false;
    for (size_t i = 1; i < shapes.size(); ++i) {
        const auto next = bounds(shapes[i]);
        disjoint_in_z &= next[2] >= extent[5] - tolerance;
        if (shapes.size() == 2) {
            for (size_t axis = 0; axis < 3; ++axis)
                separated |= next[axis] > extent[axis + 3] + tolerance || extent[axis] > next[axis + 3] + tolerance;
        }
        for (size_t axis = 0; axis < 3; ++axis) {
            extent[axis] = std::min(extent[axis], next[axis]);
            extent[axis + 3] = std::max(extent[axis + 3], next[axis + 3]);
        }
    }
    if (separated)
        return input;

    TopTools_ListOfShape arguments;
    arguments.Append(shapes.front());
    TopTools_ListOfShape tools;
    for (size_t i = 1; i < shapes.size(); ++i)
        tools.Append(shapes[i]);
    BRepAlgoAPI_Fuse fusion;
    fusion.SetArguments(arguments);
    fusion.SetTools(tools);
    fusion.SetNonDestructive(true);
    fusion.SetToFillHistory(false);
    fusion.SetFuzzyValue(fuzzy);
    fusion.SetRunParallel(shapes.size() > 2 || (stacked_layers && !disjoint_in_z));
    // At a horizontal interface the operands only share part of a plane.
    if (disjoint_in_z && use_glue)
        fusion.SetGlue(BOPAlgo_GlueShift);
    Message_ProgressScope progress(range, nullptr, 5);
    fusion.Build(progress.Next(4));
    if (!fusion.IsDone() || fusion.HasErrors() || fusion.Shape().IsNull()) {
        diagnostic = "the geometry kernel did not complete the Boolean union";
        return {};
    }

    double expected_volume = 0;
    if (disjoint_in_z)
        for (const TopoDS_Shape &layer : shapes)
            expected_volume += volume(layer);
    return validated_union(fusion.Shape(), extent, expected_volume, progress.Next(), diagnostic);
}

TopoDS_Shape fuse_layer_batches(const std::vector<TopoDS_Shape> &shapes, size_t batch_size,
                               const Message_ProgressRange &range, std::string &diagnostic);

std::vector<TopoDS_Shape> order_by_minimum_x(const std::vector<TopoDS_Shape> &shapes)
{
    std::vector<std::pair<double, TopoDS_Shape>> ordered;
    ordered.reserve(shapes.size());
    for (const TopoDS_Shape &shape : shapes)
        ordered.emplace_back(bounds(shape)[0], shape);
    std::stable_sort(ordered.begin(), ordered.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
    std::vector<TopoDS_Shape> result;
    result.reserve(ordered.size());
    for (auto &entry : ordered)
        result.push_back(std::move(entry.second));
    return result;
}

TopoDS_Shape fuse_stacked_solids(const std::vector<TopoDS_Shape> &shapes, bool overlap,
                                const Message_ProgressRange &range, std::string &diagnostic)
{
    std::vector<TopoDS_Shape> operands;
    for (const TopoDS_Shape &shape : shapes)
        for (TopExp_Explorer solid(shape, TopAbs_SOLID); solid.More(); solid.Next())
            operands.push_back(solid.Current());
    if (operands.size() <= 2)
        return {};

    // Merge neighboring pieces before giving the kernel the entire interface.
    Message_ProgressScope progress(range, nullptr, 5);
    TopoDS_Shape result = fuse_layer_batches(order_by_minimum_x(operands), 2, progress.Next(4), diagnostic);
    if (result.IsNull())
        return {};

    const double lower_volume = volume(shapes[0]);
    const double upper_volume = volume(shapes[1]);
    const double combined_volume = lower_volume + upper_volume;
    const double minimum_volume = overlap ? std::max(lower_volume, upper_volume) : combined_volume;
    const double volume_tolerance = std::max(tolerance, combined_volume * 1e-4);
    const double result_volume = volume(result);
    if (result_volume < minimum_volume - volume_tolerance || result_volume > combined_volume + volume_tolerance) {
        diagnostic = "the union did not preserve the volume of the layers";
        return {};
    }
    return result;
}

TopoDS_Shape fuse_operands(const std::vector<TopoDS_Shape> &shapes, bool stacked, const Message_ProgressRange &range,
                           std::string &diagnostic)
{
    if (shapes.size() == 1)
        return shapes.front();
    BRep_Builder builder;
    TopoDS_Compound input;
    builder.MakeCompound(input);
    for (const TopoDS_Shape &shape : shapes)
        builder.Add(input, shape);
    Message_ProgressScope progress(range, nullptr, stacked ? 4 : 2);
    bool overlap = false;
    if (stacked && shapes.size() == 2) {
        const auto lower = bounds(shapes[0]);
        const auto upper = bounds(shapes[1]);
        overlap = upper[2] < lower[5] - Slic3r::step_layer_contact_tolerance;
        Message_ProgressScope planar(progress.Next(), nullptr, 4);
        TopoDS_Shape joined;
        if (std::abs(lower[5] - upper[2]) <= Slic3r::step_layer_contact_tolerance) {
            try {
                joined = Slic3r::join_step_layers(shapes[0], shapes[1], lower[5], upper[2], planar.Next(2));
                std::array<double, 6> extent;
                for (size_t axis = 0; axis < 3; ++axis) {
                    extent[axis] = std::min(lower[axis], upper[axis]);
                    extent[axis + 3] = std::max(lower[axis + 3], upper[axis + 3]);
                }
                if (!joined.IsNull()) {
                    const double expected_volume = volume(shapes[0]) + volume(shapes[1]);
                    planar.Next().Close();
                    joined = validated_union(joined, extent, expected_volume, planar.Next(), diagnostic);
                }
            } catch (const Standard_Failure &) {
                joined.Nullify();
            }
        }
        if (!joined.IsNull())
            return joined;
    }
    if (stacked && shapes.size() == 2) {
        TopoDS_Shape joined = fuse_stacked_solids(shapes, overlap, progress.Next(), diagnostic);
        if (!joined.IsNull())
            return joined;
    }
    TopoDS_Shape result = fuse(input, shapes, stacked, true, tolerance, progress.Next(), diagnostic);
    if (result.IsNull())
        result = fuse(input, shapes, stacked, false, stacked && !overlap ? tolerance : bounds_tolerance,
                      progress.Next(), diagnostic);
    return result;
}

TopoDS_Shape fuse_layer_batches(const std::vector<TopoDS_Shape> &shapes, size_t batch_size,
                               const Message_ProgressRange &range, std::string &diagnostic)
{
    const size_t batches = (shapes.size() + batch_size - 1) / batch_size;
    Message_ProgressScope progress(range, nullptr, double(2 * batches - 1));
    std::vector<TopoDS_Shape> joined;
    for (size_t begin = 0; begin < shapes.size(); begin += batch_size) {
        const auto first = shapes.begin() + begin;
        const auto last = shapes.begin() + std::min(begin + batch_size, shapes.size());
        TopoDS_Shape result = fuse_operands(std::vector<TopoDS_Shape>(first, last), false, progress.Next(), diagnostic);
        if (result.IsNull())
            return {};
        joined.push_back(std::move(result));
    }
    while (joined.size() > 1) {
        std::vector<TopoDS_Shape> next;
        for (size_t i = 0; i + 1 < joined.size(); i += 2) {
            TopoDS_Shape result = fuse_operands({joined[i], joined[i + 1]}, false, progress.Next(), diagnostic);
            if (result.IsNull())
                return {};
            next.push_back(std::move(result));
        }
        if (joined.size() % 2 != 0)
            next.push_back(std::move(joined.back()));
        joined = std::move(next);
    }
    return joined.front();
}

TopoDS_Shape fuse_layer(const std::vector<TopoDS_Shape> &shapes, const Message_ProgressRange &range, std::string &diagnostic)
{
    constexpr size_t normal_batch_size = 24;
    Message_ProgressScope progress(range, nullptr, 8);
    TopoDS_Shape result = shapes.size() <= 4 * normal_batch_size ?
        fuse_operands(shapes, false, progress.Next(3), diagnostic) :
        fuse_layer_batches(shapes, normal_batch_size, progress.Next(3), diagnostic);
    if (!result.IsNull() || shapes.size() <= 2)
        return result;

    // At touching infill junctions a batch can produce a disconnected shell.
    // First group nearby prisms so the Boolean sees different junctions in each batch.
    const size_t retry_size = std::min<size_t>(16, (shapes.size() + 1) / 2);
    result = fuse_layer_batches(order_by_minimum_x(shapes), retry_size, progress.Next(2), diagnostic);
    if (!result.IsNull())
        return result;

    // Keep the original path order available for geometries that benefit from it.
    result = fuse_layer_batches(shapes, retry_size, progress.Next(2), diagnostic);
    if (result.IsNull() && retry_size > 2)
        result = fuse_layer_batches(shapes, std::max<size_t>(2, retry_size / 2), progress.Next(), diagnostic);
    return result;
}

int run_fusion(const fs::path &directory, bool stacked_layers)
{
    std::ifstream input_file(directory / "operands.bin", std::ios::binary);
    if (!input_file)
        return 2;
    TopoDS_Shape input;
    BinTools::Read(input, input_file);
    if (input.IsNull())
        return 2;
    std::vector<TopoDS_Shape> shapes;
    for (TopoDS_Iterator child(input); child.More(); child.Next())
        shapes.push_back(child.Value());
    if (shapes.size() < 2)
        return 2;

    const Handle(FileProgress) progress = new FileProgress(directory / "fusion-progress");
    std::string diagnostic;
    const TopoDS_Shape result = stacked_layers ? fuse_operands(shapes, true, progress->Start(), diagnostic) :
                                                fuse_layer(shapes, progress->Start(), diagnostic);
    if (result.IsNull()) {
        std::ofstream(directory / "fusion-error") << diagnostic << '\n';
        return 3;
    }
    std::ofstream output(directory / "fused.bin", std::ios::binary);
    if (!output)
        return 2;
    BinTools::Write(result, output);
    output.close();
    return output ? 0 : 2;
}

} // namespace

int main(int argc, char **argv)
{
    if (argc != 2)
        return 2;
    try {
        return run_fusion(fs::current_path(), std::string_view(argv[1]) == "stacked");
    } catch (const Standard_Failure &) {
        return 3;
    } catch (...) {
        return 2;
    }
}
