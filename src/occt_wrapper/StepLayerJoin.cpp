#include "StepLayerJoin.hpp"

#include <BOPAlgo_PaveFiller.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <BRepGProp.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Message_ProgressScope.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopLoc_Location.hxx>
#include <gp_Pln.hxx>
#include <gp_Trsf.hxx>

#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace Slic3r {
namespace {

constexpr double sewing_tolerance = step_layer_contact_tolerance;
constexpr double boolean_tolerance = 1e-6;

struct BoundaryFaces
{
    TopTools_ListOfShape contact;
    TopTools_ListOfShape exterior;
};

BoundaryFaces split_boundary(const TopoDS_Shape &solid, double plane_z)
{
    BoundaryFaces result;
    for (TopExp_Explorer it(solid, TopAbs_FACE); it.More(); it.Next()) {
        const TopoDS_Face face = TopoDS::Face(it.Current());
        const BRepAdaptor_Surface surface(face);
        if (surface.GetType() == GeomAbs_Plane) {
            const gp_Pln plane = surface.Plane();
            const gp_Dir normal = plane.Axis().Direction();
            if (std::abs(normal.Z()) > 1 - 1e-10 && std::abs(plane.Location().Z() - plane_z) <= sewing_tolerance) {
                result.contact.Append(face);
                continue;
            }
        }
        result.exterior.Append(face);
    }
    return result;
}

void unify_contact_faces(TopTools_ListOfShape &faces)
{
    if (faces.Extent() <= 1)
        return;
    BRep_Builder builder;
    TopoDS_Compound contact;
    builder.MakeCompound(contact);
    for (const TopoDS_Shape &face : faces)
        builder.Add(contact, face);
    // Drop the seams between coplanar faces, keeping the exterior edges for sewing.
    ShapeUpgrade_UnifySameDomain simplify(contact, false, true, false);
    simplify.History().Nullify();
    simplify.Build();
    TopTools_ListOfShape simplified;
    for (TopExp_Explorer it(simplify.Shape(), TopAbs_FACE); it.More(); it.Next())
        simplified.Append(it.Current());
    if (!simplified.IsEmpty())
        faces = std::move(simplified);
}

bool add_trimmed_faces(BRepBuilderAPI_Sewing &sewing, const TopTools_ListOfShape &outside,
                       const TopTools_ListOfShape &tools, const BOPAlgo_PaveFiller &intersections,
                       const Message_ProgressRange &progress)
{
    BRepAlgoAPI_Cut cut(intersections);
    cut.SetArguments(outside);
    cut.SetTools(tools);
    cut.SetToFillHistory(false);
    cut.SetNonDestructive(true);
    cut.Build(progress);
    if (!cut.IsDone() || cut.HasErrors())
        return false;
    for (TopExp_Explorer it(cut.Shape(), TopAbs_FACE); it.More(); it.Next())
        sewing.Add(it.Current());
    return true;
}

std::vector<TopoDS_Shell> orient_sewn_shells(const TopoDS_Shell &shell)
{
    struct Incidence {
        size_t first;
        TopAbs_Orientation first_direction;
        size_t second = 0;
        TopAbs_Orientation second_direction = TopAbs_FORWARD;
        size_t count = 1;
    };
    struct Neighbor {
        size_t face;
        bool opposite_flip;
    };
    std::vector<TopoDS_Shape> faces;
    for (TopoDS_Iterator face(shell, false); face.More(); face.Next())
        faces.push_back(face.Value());
    if (faces.empty())
        return {shell};

    TopTools_IndexedMapOfShape edge_ids;
    std::vector<Incidence> edges;
    std::vector<std::vector<Neighbor>> neighbors(faces.size());
    for (size_t face = 0; face < faces.size(); ++face) {
        for (TopExp_Explorer it(faces[face], TopAbs_EDGE); it.More(); it.Next()) {
            const TopoDS_Shape &edge = it.Current();
            const TopAbs_Orientation direction = edge.Orientation();
            if ((direction != TopAbs_FORWARD && direction != TopAbs_REVERSED) ||
                BRep_Tool::Degenerated(TopoDS::Edge(edge)))
                continue;
            const size_t index = size_t(edge_ids.Add(edge) - 1);
            if (index == edges.size()) {
                edges.push_back({face, direction});
                continue;
            }
            Incidence &pair = edges[index];
            if (++pair.count == 2) {
                pair.second = face;
                pair.second_direction = direction;
            }
        }
    }

    // Shared edges must run in opposite directions on their two incident faces.
    for (const Incidence &edge : edges) {
        // A seam can occur twice on the same periodic face and does not connect two faces.
        if (edge.count != 2 || edge.first == edge.second)
            continue;
        const bool opposite_flip = edge.first_direction == edge.second_direction;
        neighbors[edge.first].push_back({edge.second, opposite_flip});
        neighbors[edge.second].push_back({edge.first, opposite_flip});
    }
    std::vector<int> flip(faces.size(), -1);
    std::vector<size_t> component;
    std::vector<TopoDS_Shell> result;
    BRep_Builder builder;
    for (size_t first = 0; first < faces.size(); ++first) {
        if (flip[first] >= 0)
            continue;
        flip[first] = 0;
        component.assign(1, first);
        size_t flipped = 0;
        for (size_t current = 0; current < component.size(); ++current) {
            const size_t face = component[current];
            flipped += flip[face];
            for (const Neighbor &neighbor : neighbors[face]) {
                const int required = flip[face] ^ int(neighbor.opposite_flip);
                if (flip[neighbor.face] == -1) {
                    flip[neighbor.face] = required;
                    component.push_back(neighbor.face);
                } else if (flip[neighbor.face] != required) {
                    return {shell};
                }
            }
        }
        if (flipped == 0 && component.size() == faces.size())
            return {shell};
        // Keep the outside or cavity orientation already used by most faces.
        const bool reverse_component = flipped > component.size() - flipped;
        TopoDS_Shell part;
        builder.MakeShell(part);
        for (size_t face : component)
            builder.Add(part, bool(flip[face]) != reverse_component ? faces[face].Reversed() : faces[face]);
        part.Closed(BRep_Tool::IsClosed(part));
        part.Orientation(shell.Orientation());
        // Sewing can put shells that meet only at a vertex into one container.
        result.push_back(std::move(part));
    }
    return result;
}

TopoDS_Shape make_closed_bodies(const TopoDS_Shape &sewn)
{
    struct Outer {
        TopoDS_Solid solid;
        double mass;
    };
    std::vector<Outer> exteriors;
    std::vector<TopoDS_Shell> cavities;
    for (TopExp_Explorer it(sewn, TopAbs_SHELL); it.More(); it.Next()) {
        for (const TopoDS_Shell &shell : orient_sewn_shells(TopoDS::Shell(it.Current()))) {
            if (!BRep_Tool::IsClosed(shell))
                return {};
            const TopoDS_Solid solid = BRepBuilderAPI_MakeSolid(shell);
            GProp_GProps properties;
            BRepGProp::VolumeProperties(solid, properties);
            const double mass = properties.Mass();
            if (std::abs(mass) <= sewing_tolerance * sewing_tolerance * sewing_tolerance)
                return {};
            if (mass > 0)
                exteriors.push_back({solid, mass});
            else
                cavities.push_back(shell);
        }
    }
    if (exteriors.empty())
        return {};

    BRep_Builder builder;
    for (const TopoDS_Shell &cavity : cavities) {
        const TopExp_Explorer vertices(cavity, TopAbs_VERTEX);
        if (!vertices.More())
            return {};
        const gp_Pnt point = BRep_Tool::Pnt(TopoDS::Vertex(vertices.Current()));
        size_t parent = exteriors.size();
        double smallest = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < exteriors.size(); ++i) {
            if (exteriors[i].mass >= smallest)
                continue;
            BRepClass3d_SolidClassifier classifier(exteriors[i].solid, point, sewing_tolerance);
            if (classifier.State() == TopAbs_IN) {
                smallest = exteriors[i].mass;
                parent = i;
            }
        }
        if (parent == exteriors.size())
            return {};
        builder.Add(exteriors[parent].solid, cavity);
    }
    if (exteriors.size() == 1)
        return exteriors.front().solid;
    TopoDS_Compound result;
    builder.MakeCompound(result);
    for (const Outer &outer : exteriors)
        builder.Add(result, outer.solid);
    return result;
}

} // namespace

TopoDS_Shape join_step_layers(const TopoDS_Shape &lower, const TopoDS_Shape &upper,
                            double lower_top, double upper_bottom, const Message_ProgressRange &range)
{
    const double gap = upper_bottom - lower_top;
    if (std::abs(gap) > sewing_tolerance)
        return {};
    gp_Trsf alignment;
    alignment.SetTranslation(gp_Vec(0, 0, -gap));
    BoundaryFaces bottom = split_boundary(lower, lower_top);
    BoundaryFaces top = split_boundary(upper.Moved(TopLoc_Location(alignment)), lower_top);
    if (bottom.contact.IsEmpty() || top.contact.IsEmpty())
        return {};
    Message_ProgressScope progress(range, nullptr, 6);
    unify_contact_faces(bottom.contact);
    unify_contact_faces(top.contact);
    progress.Next().Close();

    TopTools_ListOfShape contacts = bottom.contact;
    for (const TopoDS_Shape &face : top.contact)
        contacts.Append(face);
    BOPAlgo_PaveFiller intersections;
    intersections.SetArguments(contacts);
    intersections.SetNonDestructive(true);
    intersections.SetGlue(BOPAlgo_GlueShift);
    intersections.SetFuzzyValue(boolean_tolerance);
    intersections.SetRunParallel(true);
    intersections.Perform(progress.Next(2));
    if (intersections.HasErrors())
        return {};

    BRepBuilderAPI_Sewing sewing(sewing_tolerance);
    sewing.SetMaxTolerance(sewing_tolerance);
    for (const TopoDS_Shape &face : bottom.exterior)
        sewing.Add(face);
    for (const TopoDS_Shape &face : top.exterior)
        sewing.Add(face);
    if (!add_trimmed_faces(sewing, bottom.contact, top.contact, intersections, progress.Next()) ||
        !add_trimmed_faces(sewing, top.contact, bottom.contact, intersections, progress.Next()))
        return {};
    sewing.Perform(progress.Next());
    if (sewing.NbFreeEdges() != 0 || sewing.NbMultipleEdges() != 0)
        return {};
    return make_closed_bodies(sewing.SewedShape());
}

} // namespace Slic3r
