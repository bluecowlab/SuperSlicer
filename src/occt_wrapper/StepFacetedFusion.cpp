#include "StepFacetedFusion.hpp"
#include <clipper/clipper_z.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <codecvt>
#include <ctime>
#include <fstream>
#include <future>
#include <iomanip>
#include <limits>
#include <locale>
#include <manifold/manifold.h>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <tbb/parallel_for.h>
#include <tbb/task_arena.h>
#include <unordered_map>
#include <vector>

namespace Slic3r
{
namespace
{
struct Cancelled {};
using Meter = std::function<void(double)>;
using M = manifold::Manifold;
using V = manifold::vec3;
constexpr double PI = 3.14159265358979323846;
struct Seg {
    double a, b, c, x, y, z, w, h;
    int bridge;
    // The previous segment of the same layer ends where this one starts,
    // with no travel in between: the rectangular profile joins both.
    bool continues = false;
};
double snap(double v)
{
    return std::round(v * 1e5) * 1e-5;
}
M prism(Seg s)
{
    const double h = s.bridge ? s.w : s.h;
    const double r = h / 2, rx = std::min(s.w, h) / 2, flat = s.w / 2 - rx;
    // Give round bridges a narrow contact strip instead of a tangent line.
    const double flat_tip = flat < 1e-5 ? std::min(0.05, 0.015 / r) : 0.;
    int n = std::max(3, int(std::ceil(PI / 4 * std::sqrt(r / .012))));
    // Keep the axial extrema fixed and adjust the inner points to preserve area.
    const double da = PI / (2 * n);
    const double A = (n - 2) * std::sin(da), B = 2 * std::sin(da) - flat_tip * std::cos(da);
    const double rho = (-B + std::sqrt(B * B + 4 * A * (PI / 2 - flat_tip))) / (2 * A);
    // Bound the profile error: each normalized chord has its greatest
    // radius at an endpoint and its smallest at the projection of zero.
    double prev_x = 1, prev_y = 0;
    for (int j = 1; j <= n; ++j) {
        const double x = j == n ? flat_tip : rho * std::cos(da * j);
        const double y = j == n ? 1 : rho * std::sin(da * j);
        const double dx = x - prev_x, dy = y - prev_y;
        const double t = std::clamp(-(prev_x * dx + prev_y * dy) / (dx * dx + dy * dy), 0., 1.);
        if (r * std::max(std::hypot(x, y) - 1, 1 - std::hypot(prev_x + t * dx, prev_y + t * dy)) > 0.0099)
            throw std::runtime_error("Segment profile exceeds 0.01 mm tolerance");
        prev_x = x;
        prev_y = y;
    }
    double l = std::hypot(s.x - s.a, s.y - s.b);
    if (l < 1e-6)
        throw std::runtime_error("Vertical extrusion");
    double nx = (s.b - s.y) / l, ny = (s.x - s.a) / l;
    std::vector<V> pts;
    for (int side : {-1, 1})
        for (int up : {-1, 1})
            for (int j = 0; j <= n; j++) {
                double x = j == 0 ? 1 : j == n ? flat_tip : rho * std::cos(da * j);
                double y = j == 0 ? 0 : j == n ? 1 : rho * std::sin(da * j);
                double off = side * (flat + x * rx);
                for (auto p : {V(s.a, s.b, s.c), V(s.x, s.y, s.z)}) {
                    double bottom = snap(p.z - h), top = snap(p.z);
                    pts.emplace_back(p.x + nx * off, p.y + ny * off, bottom + (1 + up * y) * .5 * (top - bottom));
                }
            }
    auto solid = M::Hull(pts);
    const double expected = l * (2 * flat * h + PI * rx * r);
    if (solid.Status() != M::Error::NoError || !(solid.Volume() > 0) ||
        std::abs(solid.Volume() - expected) > expected * 0.002)
        throw std::runtime_error("Invalid segment volume");
    return solid;
}

using Loop = std::vector<unsigned>;
// A planar face: its outer loop first, counter-clockwise seen from outside,
// then its holes, clockwise.
struct Panel {
    std::vector<Loop> loops;
    V normal;
};
double dot3(V a, V b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
V cross3(V a, V b)
{
    return V(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
double len(V a)
{
    return std::sqrt(dot3(a, a));
}
uint64_t key(unsigned a, unsigned b)
{
    return (uint64_t(a) << 32) | b;
}
// Gather each maximal edge-connected region of coplanar triangles into one
// face bounded by its outer loop and its holes. A region with many holes, or
// whose boundary passes twice through a vertex, is split into simple panels.
// A prismatic solid, made of extruded layers, only has horizontal and
// vertical faces: its coplanarity test may be tolerant.
std::vector<Panel> panels(const manifold::MeshGL64 &m, bool prismatic, const std::function<void(double)> &report)
{
    const size_t nt = m.triVerts.size() / 3;
    std::unordered_map<uint64_t, unsigned> edge;
    edge.reserve(nt * 3);
    std::vector<double> areas(nt);
    std::vector<V> normals(nt);
    auto pos = [&](unsigned i) { return m.GetVertPos(i); };
    auto corners = m.triVerts;
    auto vertex = [&](size_t t, int j) { return unsigned(corners[3 * t + j % 3]); };
    if (prismatic) {
        // Where a vertex lies on the straight side of a face, the mesh holds a
        // needle: a triangle of no width between that side and the vertex. A
        // face which kept one alone, or crossed one, would have a part of no
        // width. Turn the edge the needle shares with the triangle across its
        // longest side: both then end at the vertex, and neither is flat.
        // A sliver with a side of a few nanometres is no such needle: its
        // short side vanishes when the points are written on their grid.
        constexpr double flat = 2e-6, apart = 2e-5;
        std::unordered_map<uint64_t, unsigned> half;
        half.reserve(nt * 3);
        for (unsigned i = 0; i < nt; ++i)
            for (unsigned j = 0; j < 3; ++j)
                half.emplace(key(vertex(i, j), vertex(i, j + 1)), 3 * i + j);
        // The longest side of a triangle if its third vertex lies on it, else 3.
        auto base = [&](unsigned t, bool away) {
            double side[3];
            for (int j = 0; j < 3; ++j)
                side[j] = len(pos(vertex(t, j + 1)) - pos(vertex(t, j)));
            const int j = int(std::max_element(side, side + 3) - side);
            const V a = pos(vertex(t, j)), b = pos(vertex(t, j + 1)), c = pos(vertex(t, j + 2));
            if (!(len(cross3(b - a, c - a)) < flat * side[j]))
                return 3;
            return !away || (len(c - a) > apart && len(c - b) > apart) ? j : 3;
        };
        for (int sweep = 0, turned = 1; sweep < 8 && turned; ++sweep) {
            turned = 0;
            for (unsigned t = 0; t < nt; ++t) {
                const int j = base(t, true);
                if (j == 3)
                    continue;
                const unsigned a = vertex(t, j), b = vertex(t, j + 1), c = vertex(t, j + 2);
                const auto across = half.find(key(b, a));
                if (across == half.end())
                    continue;
                const unsigned u = across->second / 3, d = vertex(u, across->second % 3 + 2);
                // A flat neighbour waits for its own turn. The new edge must not exist yet.
                if (u == t || d == c || base(u, false) != 3 || half.count(key(c, d)) || half.count(key(d, c)))
                    continue;
                half.erase(key(a, b));
                half.erase(key(b, a));
                corners[3 * t] = b, corners[3 * t + 1] = c, corners[3 * t + 2] = d;
                corners[3 * u] = c, corners[3 * u + 1] = a, corners[3 * u + 2] = d;
                half[key(b, c)] = 3 * t, half[key(c, d)] = 3 * t + 1, half[key(d, b)] = 3 * t + 2;
                half[key(c, a)] = 3 * u, half[key(a, d)] = 3 * u + 1, half[key(d, c)] = 3 * u + 2;
                ++turned;
            }
        }
    }
    for (unsigned i = 0; i < nt; ++i) {
        if (i % 4096 == 0)
            report(0.25 * i / nt);
        V n = cross3(pos(vertex(i, 1)) - pos(vertex(i, 0)), pos(vertex(i, 2)) - pos(vertex(i, 0)));
        if (!(len(n) > 0)) {
            std::ostringstream message;
            message << std::setprecision(16) << "Zero-area STEP triangle";
            for (int j = 0; j < 3; ++j) {
                V p = pos(vertex(i, j));
                message << " (" << p.x << ", " << p.y << ", " << p.z << ')';
            }
            throw std::runtime_error(message.str());
        }
        areas[i] = len(n);
        normals[i] = n / len(n);
        for (unsigned j = 0; j < 3; ++j) {
            if (!edge.emplace(key(vertex(i, j), vertex(i, j + 1)), 3 * i + j).second)
                throw std::runtime_error("Duplicate STEP edge");
        }
    }
    // Half-edge h runs from vertex h % 3 to the next one of triangle h / 3.
    auto twin = [&](unsigned h) {
        return edge.at(key(vertex(h / 3, h % 3 + 1), vertex(h / 3, h % 3)));
    };
    // Grow every region from its largest triangle, whose plane is the most
    // accurate. Each added vertex must lie on that plane within 1e-9 mm.
    // In a prismatic solid, the union of the layers is simplified within
    // 10 nm: an exact test would leave a wall in two triangles, or apart from
    // the same wall one layer up. Accept 20 nm and 0.25 degree there. The
    // facets of a rounded bead are too close to each other for that.
    const double flatness = prismatic ? 2e-5 : 1e-9, alignment = prismatic ? 1 - 1e-5 : 1 - 1e-10;
    // A needle, flatter than 2 nm, has no reliable normal. It joins a face
    // only across an edge on which its third vertex lies: that vertex then
    // adds a point to a straight boundary. Across another edge it would draw
    // a spike of no width.
    constexpr double needle_height = 2e-6;
    std::vector<bool> needle(nt);
    for (unsigned i = 0; prismatic && i < nt; ++i) {
        double longest = 0.;
        for (int j = 0; j < 3; ++j)
            longest = std::max(longest, len(pos(vertex(i, j + 1)) - pos(vertex(i, j))));
        needle[i] = areas[i] < needle_height * longest;
    }
    // Whether the vertex facing half-edge h lies on it.
    auto closes = [&](unsigned h) {
        const V a = pos(vertex(h / 3, h % 3)), b = pos(vertex(h / 3, h % 3 + 1)), c = pos(vertex(h / 3, h % 3 + 2));
        const double along = dot3(c - a, b - a) / dot3(b - a, b - a);
        return len(c - (a + (b - a) * std::clamp(along, 0., 1.))) < needle_height;
    };
    std::vector<unsigned> order(nt);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
        return needle[a] != needle[b] ? needle[b] : areas[a] > areas[b];
    });
    constexpr unsigned none = std::numeric_limits<unsigned>::max();
    std::vector<unsigned> region(nt, none);
    std::vector<V> region_normal;
    std::vector<unsigned> stack;
    for (size_t k = 0; k < nt; ++k) {
        if (k % 4096 == 0)
            report(0.25 + 0.3 * k / nt);
        const unsigned seed = order[k];
        if (region[seed] != none)
            continue;
        // A needle only starts a face when no neighbour took it: it comes last.
        const unsigned r = unsigned(region_normal.size());
        const V normal = normals[seed], origin = pos(vertex(seed, 0));
        region_normal.push_back(normal);
        region[seed] = r;
        stack.assign(1, seed);
        while (!stack.empty()) {
            const unsigned t = stack.back();
            stack.pop_back();
            for (unsigned j = 0; j < 3; ++j) {
                const unsigned across = twin(3 * t + j), u = across / 3;
                if (region[u] == none && (needle[u] ? closes(across) : dot3(normal, normals[u]) > alignment) &&
                    std::abs(dot3(normal, pos(vertex(u, across % 3 + 2)) - origin)) < flatness) {
                    region[u] = r;
                    stack.push_back(u);
                }
            }
        }
    }
    // Follow the boundary: from the end of a boundary half-edge, turn around
    // its vertex through the region until the next half-edge leaves it.
    auto next_boundary = [&](unsigned h) {
        unsigned g = 3 * (h / 3) + (h % 3 + 1) % 3;
        for (unsigned turns = 0; region[twin(g) / 3] == region[g / 3]; ++turns) {
            if (turns > nt)
                throw std::runtime_error("Open STEP face boundary");
            const unsigned back = twin(g);
            g = 3 * (back / 3) + (back % 3 + 1) % 3;
        }
        return g;
    };
    std::vector<std::vector<Loop>> loops(region_normal.size());
    std::vector<bool> traced(3 * nt);
    for (unsigned h = 0; h < 3 * nt; ++h) {
        if (h % 16384 == 0)
            report(0.55 + 0.25 * h / (3 * nt));
        if (traced[h] || region[twin(h) / 3] == region[h / 3])
            continue;
        Loop loop;
        for (unsigned g = h; !traced[g]; g = next_boundary(g)) {
            traced[g] = true;
            loop.push_back(vertex(g / 3, g % 3));
        }
        loops[region[h / 3]].push_back(std::move(loop));
    }
    // Keep a region whole when its boundary is one counter-clockwise loop and
    // at most a few clockwise holes, with no vertex repeated. Otherwise split it.
    std::vector<Panel> result;
    std::vector<std::vector<unsigned>> members(region_normal.size());
    for (unsigned t : order) // Largest triangles first
        members[region[t]].push_back(t);
    std::vector<unsigned> seen;
    std::vector<unsigned> triangle_owner(nt);
    std::vector<bool> used(nt);
    // OCCT reads a face with hundreds of holes far more slowly than the same
    // area split into panels: a honeycomb layer of Forme-Box took twice as long
    // to open. Such regions are split like any other.
    constexpr size_t max_holes = 4;
    for (unsigned r = 0; r < region_normal.size(); ++r) {
        auto &bounds = loops[r];
        const V normal = region_normal[r];
        size_t outer = bounds.size();
        bool simple = !bounds.empty() && bounds.size() <= max_holes + 1;
        seen.clear();
        for (size_t i = 0; i < bounds.size() && simple; ++i) {
            V twice_area(0., 0., 0.);
            for (size_t j = 0; j < bounds[i].size(); ++j)
                twice_area += cross3(pos(bounds[i][j]), pos(bounds[i][(j + 1) % bounds[i].size()]));
            if (dot3(twice_area, normal) > 0) {
                simple = outer == bounds.size(); // A single outer loop.
                outer = i;
            }
            seen.insert(seen.end(), bounds[i].begin(), bounds[i].end());
        }
        std::sort(seen.begin(), seen.end());
        simple = simple && outer < bounds.size() && std::adjacent_find(seen.begin(), seen.end()) == seen.end();
        if (simple) {
            std::swap(bounds[0], bounds[outer]);
            for (unsigned t : members[r])
                triangle_owner[t] = unsigned(result.size());
            result.push_back({std::move(bounds), normal});
            continue;
        }
        // Split into simple panels of at most 32 vertices, each grown across
        // single edges from the largest remaining triangle of the region.
        // A needle joins a panel as it joins a face: only across the edge on
        // which its third vertex lies, whatever the size of the panel. Across
        // another edge it would link two parts of the panel by a strip of no
        // width. A needle left over starts a panel of needles alone.
        for (unsigned seed : members[r]) {
            if (used[seed])
                continue;
            Loop loop{vertex(seed, 0), vertex(seed, 1), vertex(seed, 2)};
            used[seed] = true;
            triangle_owner[seed] = unsigned(result.size());
            for (size_t j = 0; j < loop.size();) {
                const unsigned across = edge.at(key(loop[(j + 1) % loop.size()], loop[j]));
                const unsigned t = across / 3, c = vertex(t, across % 3 + 2);
                const bool fits = needle[t] ? closes(across) : loop.size() < 32 && !needle[seed];
                if (fits && !used[t] && region[t] == r &&
                    std::find(loop.begin(), loop.end(), c) == loop.end()) {
                    loop.insert(loop.begin() + j + 1, c);
                    used[t] = true;
                    triangle_owner[t] = unsigned(result.size());
                } else
                    ++j;
            }
            result.push_back({{std::move(loop)}, normal});
        }
    }
    // OCCT ShapeFix_Shell restarts its search at the first unused face
    // whenever it accepts a face. Emit edge-connected faces in BFS order:
    // every prefix is connected, avoiding a quadratic scan during STEP import.
    std::vector<unsigned> queue{0};
    std::vector<bool> visited(result.size());
    visited[0] = true;
    std::vector<Panel> connected;
    connected.reserve(result.size());
    for (size_t i = 0; i < queue.size(); ++i) {
        if (i % 4096 == 0)
            report(.8 + .2 * i / result.size());
        auto &face = result[queue[i]];
        for (const Loop &loop : face.loops) {
            unsigned previous = loop.back();
            for (unsigned current : loop) {
                unsigned adjacent = triangle_owner[edge.at(key(current, previous)) / 3];
                if (!visited[adjacent]) {
                    visited[adjacent] = true;
                    queue.push_back(adjacent);
                }
                previous = current;
            }
        }
        connected.emplace_back(std::move(face));
    }
    if (connected.size() != result.size())
        throw std::runtime_error("Disconnected shell");
    return connected;
}

// Evaluate the expensive Boolean on a cancellable context. The caller alone
// interacts with the progress dialog. Never replace a failed union by inputs.
// Simplification may collapse edges shorter than the tolerance.
M unite(const std::vector<M> &parts, const Meter &report, double tolerance = 1e-5)
{
    if (parts.size() == 1) {
        report(1);
        return parts.front();
    }
    double sum = 0, maximum = 0;
    for (const auto &p : parts) {
        sum += p.Volume();
        maximum = std::max(maximum, p.Volume());
    }
    manifold::ExecutionContext context;
    auto task = std::async(std::launch::async, [&] {
        M u = M::BatchBoolean(parts, manifold::OpType::Add).WithContext(context);
        if (u.Status() != M::Error::NoError)
            throw std::runtime_error("STEP Boolean failed");
        return u.AsOriginal().Simplify(tolerance);
    });
    try {
        while (task.wait_for(std::chrono::milliseconds(80)) != std::future_status::ready)
            report(std::min(0.99, context.Progress()));
    } catch (...) {
        context.Cancel();
        throw;
    }
    M result = task.get();
    double vol = result.Volume(), margin = 1e-5 * sum;
    if (result.Status() != M::Error::NoError || !(vol > 0 && vol >= maximum - margin && vol <= sum + margin))
        throw std::runtime_error("STEP union failed volume check");
    report(1);
    return result;
}

// The first boundary hit from an interior point must be an exit. Retry
// with another direction near a seam. The endpoint lies above the whole solid.
bool inside(const M &solid, V point)
{
    for (double a : {0.01372, -0.07541}) {
        V direction(a, 0.003519, solid.BoundingBox().max.z - point.z + 1);
        auto hits = solid.RayCast(point, point + direction);
        if (!hits.empty() && dot3(hits.front().normal, direction) > 0)
            return true;
    }
    return false;
}

struct Geometry {
    std::string name;
    std::vector<M> shapes;
    std::vector<V> witnesses;
    std::vector<Seg> flat_segments;
    std::vector<std::pair<double, double>> bands; // Z intervals of the rectangular slabs
};

struct XY {
    double x, y;
};

// Left normal of a segment scaled to half its width. The rectangle and the
// joints use this same expression so that their shared corners coincide.
XY half_width(const Seg &s)
{
    const double length = std::hypot(s.x - s.a, s.y - s.b);
    if (!(length > 1e-6))
        throw std::runtime_error("Zero length rectangular segment");
    return {(s.b - s.y) * s.w / (2 * length), (s.x - s.a) * s.w / (2 * length)};
}

// Outer corner filling between two consecutive flat-ended rectangles that
// meet at the start of q. Mitre the outer edges like a sliced contour and
// clip the tip at twice the half width, as Clipper's jtMiter does.
// The inner side is already covered by the overlapping rectangles.
std::vector<XY> joint(const Seg &p, const Seg &q)
{
    constexpr double miter_limit = 2.;
    const double l1 = std::hypot(p.x - p.a, p.y - p.b), l2 = std::hypot(q.x - q.a, q.y - q.b);
    const XY d1{(p.x - p.a) / l1, (p.y - p.b) / l1}, d2{(q.x - q.a) / l2, (q.y - q.b) / l2};
    const double turn = d1.x * d2.y - d1.y * d2.x;
    // Collinear segments need no joint. A reversal has no defined outer side.
    if (std::abs(turn) < 1e-9)
        return {};
    // A left turn opens on the right side, opposite to the left normal.
    const double side = turn > 0 ? -1. : 1.;
    const XY n1 = half_width(p), n2 = half_width(q);
    const XY corner{q.a, q.b};
    const XY a{p.x + side * n1.x, p.y + side * n1.y}, b{q.a + side * n2.x, q.b + side * n2.y};
    // The outer region touches each rectangle along a single edge only. Once
    // rounded to the grid, it could remain apart by a sliver. Reach instead
    // into both rectangles, towards the inner side and behind their ends.
    const double depth = .5 * std::min(1., std::min(l1, l2) / std::max(p.w, q.w));
    const XY inner{corner.x - side * depth * (n1.x + n2.x), corner.y - side * depth * (n1.y + n2.y)};
    // Bevel a change of width. The outer edges of a tapered bead do not offset
    // a common contour, and their mitre could leave the part's outline.
    if (std::abs(p.w - q.w) > 1e-6 * std::max(p.w, q.w))
        return {inner, a, b};
    // Intersect the extended outer edges: a + t d1 = b + u d2.
    const double t = ((b.x - a.x) * d2.y - (b.y - a.y) * d2.x) / turn;
    const double u = ((b.x - a.x) * d1.y - (b.y - a.y) * d1.x) / turn;
    if (!(t >= 0 && u <= 0) || !std::isfinite(t))
        return {inner, a, b};
    const XY tip{a.x + t * d1.x, a.y + t * d1.y};
    const double reach = std::hypot(tip.x - corner.x, tip.y - corner.y);
    const double limit = miter_limit * std::max(p.w, q.w) / 2;
    if (reach <= limit)
        return {inner, a, tip, b};
    // Cut the tip perpendicular to the bisector at the limit distance.
    const XY axis{(tip.x - corner.x) / reach, (tip.y - corner.y) / reach};
    const auto cut = [&](XY from) -> XY {
        const double along = (from.x - corner.x) * axis.x + (from.y - corner.y) * axis.y;
        if (along >= limit)
            return from;
        const double f = (limit - along) / (reach - along);
        return {from.x + f * (tip.x - from.x), from.y + f * (tip.y - from.y)};
    };
    return {inner, a, cut(a), cut(b), b};
}

namespace clip = ClipperLib_Z;
constexpr double clip_scale = 1e6; // integer units per mm: a 1 nm grid

// Fill the holes into which no bead fits, such as the small triangles left
// where flat-ended infill lines turn along a perimeter. They change from one
// layer to the next: kept, they split the faces of every layer and leave
// cavities between the layers of an object.
clip::Paths fill_small_holes(clip::Paths paths, double max_area)
{
    const double limit = max_area * clip_scale * clip_scale;
    const size_t count = paths.size();
    paths.erase(std::remove_if(paths.begin(), paths.end(),
                               [&](const clip::Path &path) {
                                   const double area = clip::Area(path);
                                   return area < 0. && -area < limit;
                               }),
                paths.end());
    if (paths.size() == count)
        return paths;
    // Unite again: an island left inside a filled hole joins its surroundings.
    clip::Clipper merge(clip::ioStrictlySimple);
    merge.AddPaths(paths, clip::ptSubject, true);
    clip::Paths result;
    if (!merge.Execute(clip::ctUnion, result, clip::pftNonZero, clip::pftNonZero))
        throw std::runtime_error("Rectangular hole filling failed");
    return result;
}

// Union of the flat-ended rectangular footprints of the selected segments.
// Consecutive selected segments of a path are joined by mitred outer corners.
// Winding preserves the holes between beads, except those smaller than the
// square of the narrowest bead.
clip::Paths footprint(const std::vector<Seg> &segments, const std::vector<bool> &selected, const Meter &report)
{
    const auto point = [](double x, double y) {
        return clip::IntPoint(std::llround(x * clip_scale), std::llround(y * clip_scale), 0);
    };
    clip::Clipper merge(clip::ioStrictlySimple), local(clip::ioStrictlySimple);
    clip::Paths boundaries;
    size_t pending = 0, batches = 0;
    double narrowest = std::numeric_limits<double>::infinity();
    // Every footprint is counter-clockwise, so that NonZero filling unites them.
    const auto add_joint = [&](const Seg &p, const Seg &q) {
        clip::Path polygon;
        for (const XY &v : joint(p, q))
            polygon.push_back(point(v.x, v.y));
        if (polygon.size() < 3)
            return;
        if (!clip::Orientation(polygon))
            clip::ReversePath(polygon);
        local.AddPath(polygon, clip::ptSubject, true); // Ignore a joint below the grid.
    };
    // Unite batches of 512 segments, then the batch outlines.
    const auto flush = [&] {
        boundaries.clear();
        if (!local.Execute(clip::ctUnion, boundaries, clip::pftNonZero, clip::pftNonZero))
            throw std::runtime_error("Rectangular footprint union failed");
        local.Clear();
        merge.AddPaths(boundaries, clip::ptSubject, true);
        pending = 0;
        ++batches;
    };
    size_t path_start = 0;
    for (size_t i = 0; i < segments.size(); ++i) {
        const Seg &s = segments[i];
        if (!s.continues)
            path_start = i;
        if (!selected[i])
            continue;
        if (i % 512 == 0)
            report(double(i) / segments.size());
        narrowest = std::min(narrowest, s.w);
        const auto [dx, dy] = half_width(s);
        clip::Path rect{point(s.a - dx, s.b - dy), point(s.x - dx, s.y - dy),
                        point(s.x + dx, s.y + dy), point(s.a + dx, s.b + dy)};
        if (!local.AddPath(rect, clip::ptSubject, true))
            throw std::runtime_error("Degenerate rectangular footprint");
        if (s.continues && selected[i - 1])
            add_joint(segments[i - 1], s);
        // Close a loop which ends where its path started.
        const bool last = i + 1 == segments.size() || !segments[i + 1].continues;
        const Seg &head = segments[path_start];
        if (last && i > path_start && selected[path_start] && std::hypot(s.x - head.a, s.y - head.b) < 1e-6)
            add_joint(s, head);
        if (++pending == 512)
            flush();
    }
    if (pending)
        flush();
    if (batches > 1) {
        boundaries.clear();
        if (!merge.Execute(clip::ctUnion, boundaries, clip::pftNonZero, clip::pftNonZero))
            throw std::runtime_error("Rectangular layer union failed");
    }
    report(1);
    return fill_small_holes(std::move(boundaries), narrowest * narrowest);
}

// Vertical prism over a footprint, checked against its area times height.
M slab(const clip::Paths &boundaries, double bottom, double top)
{
    manifold::Polygons contours;
    double area = 0.;
    for (const auto &boundary : boundaries) {
        auto &contour = contours.emplace_back();
        contour.reserve(boundary.size());
        for (const auto &p : boundary)
            contour.emplace_back(p.x() / clip_scale, p.y() / clip_scale);
        area += clip::Area(boundary) / (clip_scale * clip_scale);
    }
    auto solid = M::Extrude(contours, top - bottom).Translate({0., 0., bottom});
    solid = solid.AsOriginal().Simplify(1e-6).SetTolerance(1e-6);
    const double expected = area * (top - bottom);
    if (!(expected > 0) || solid.Status() != M::Error::NoError || !std::isfinite(solid.Volume()) ||
        std::abs(solid.Volume() - expected) > std::max(1e-9, expected * 1e-6))
        throw std::runtime_error("Extruded volume differs from layer area times height");
    return solid;
}

// Z interval of one extruded slab.
using Band = std::pair<double, double>;

// Extrude a layer between its print plane and the given height below it.
// A segment taller than the layer, such as infill combined over several
// layers, extends further down to its own height in additional slabs.
M extrude_layer(Geometry &layer, double height, std::vector<Band> &bands, const Meter &report)
{
    const auto &segments = layer.flat_segments;
    const double top = snap(segments.front().z);
    const double bottom = snap(top - height);
    if (!(top > bottom))
        throw std::runtime_error("Invalid rectangular layer height");
    std::vector<double> floors; // Bottom of each segment below the layer
    for (const Seg &s : segments) {
        if (snap(s.c) != top || snap(s.z) != top) {
            std::ostringstream message;
            message << "The rectangular profile requires horizontal toolpaths, but a segment of this layer goes from Z = "
                    << s.c << " to Z = " << s.z << " mm. Choose a mode with curved profiles for spiral vase or "
                       "non-planar prints";
            throw std::runtime_error(message.str());
        }
        layer.witnesses.emplace_back((s.a + s.x) * .5, (s.b + s.y) * .5, (bottom + top) * .5);
    }
    for (const Seg &s : segments) {
        const double floor = snap(top - s.h);
        if (!s.bridge && floor < bottom - 1e-4 && floor >= 0.)
            floors.push_back(floor);
    }
    std::sort(floors.begin(), floors.end(), std::greater<>());
    floors.erase(std::unique(floors.begin(), floors.end()), floors.end());
    const double share = .8 / (1 + floors.size());
    std::vector<M> slabs{slab(footprint(segments, std::vector<bool>(segments.size(), true),
                                        [&](double f) { report(share * f); }),
                              bottom, top)};
    bands.assign(1, {bottom, top});
    // Each slab below the layer holds every segment reaching down through it.
    double ceiling = bottom;
    for (size_t k = 0; k < floors.size(); ++k) {
        std::vector<bool> selected(segments.size());
        for (size_t i = 0; i < segments.size(); ++i)
            selected[i] = !segments[i].bridge && snap(top - segments[i].h) <= floors[k];
        slabs.push_back(slab(footprint(segments, selected, [&](double f) { report(share * (k + 1 + f)); }),
                             floors[k], ceiling));
        bands.push_back({floors[k], ceiling});
        ceiling = floors[k];
    }
    report(.85);
    double expected = 0.;
    for (const auto &part : slabs)
        expected += part.Volume();
    M solid = slabs.size() == 1 ? slabs.front()
                                : M::BatchBoolean(slabs, manifold::OpType::Add).AsOriginal().Simplify(1e-6);
    // The slabs only touch: their union must keep all of their volume.
    if (solid.Status() != M::Error::NoError || std::abs(solid.Volume() - expected) > expected * 1e-6)
        throw std::runtime_error("Rectangular layer lost material when joining its slabs");
    report(1);
    return solid;
}

// Keep an interior witness for every source segment, including infill.
// Tests additionally check material/void samples after STEP import.
void verify(const Geometry &g, const Meter &report)
{
    // Keep checks cancellable and bound CPU use on the desktop.
    tbb::task_arena arena(std::min(6, tbb::this_task_arena::max_concurrency()));
    for (size_t first = 0; first < g.witnesses.size(); first += 32) {
        report(double(first) / g.witnesses.size());
        size_t end = std::min(first + 32, g.witnesses.size());
        arena.execute([&] {
            tbb::parallel_for(first, end, [&](size_t i) {
                if (!inside(g.shapes.front(), g.witnesses[i]))
                    throw std::runtime_error(g.name + " lost material at segment " + std::to_string(i + 1));
            });
        });
    }
}

class StepStream
{
    std::ofstream out;
    std::ostringstream real_buffer;
    int last = 0;
    bool voids = false;
    struct Child {
        int def, rep, placement;
    };
    std::vector<Child> children;
    int next()
    {
        out << "#" << ++last << "=";
        return last;
    }
    void end() { out << ");\n"; }
    void refs(const std::vector<int> &ids)
    {
        out << '(';
        size_t n = 0;
        for (int id : ids) {
            if (n)
                out << ',';
            if (++n % 12 == 0)
                out << '\n';
            out << '#' << id;
        }
        out << ')';
    }
    // Preserve the original 16 significant digits. A STEP REAL must still
    // contain a decimal point, even when the mantissa is an integer.
    void real(double value)
    {
        real_buffer.str({});
        real_buffer << value;
        auto text = real_buffer.str();
        if (text.find('.') == std::string::npos) {
            const auto exponent = text.find('E');
            text.insert(exponent == std::string::npos ? text.size() : exponent, 1, '.');
        }
        out << text;
    }
    int xyz(V p, bool point)
    {
        int id = next();
        out << (point ? "CARTESIAN_POINT" : "DIRECTION") << "('',(";
        real(p.x);
        out << ',';
        real(p.y);
        out << ',';
        real(p.z);
        out << ')';
        end();
        return id;
    }
    // The points of a prismatic solid are written on a 10 nm grid, far below
    // what a printer resolves: at most five decimals instead of sixteen
    // digits. The grid coordinate is written from its integer, so that no
    // binary rounding shows.
    static constexpr long long grid = 100000; // Steps per millimetre
    using Cell = std::array<long long, 3>;
    void grid_real(long long steps)
    {
        if (steps < 0) {
            out << '-';
            steps = -steps;
        }
        out << steps / grid << '.';
        std::string decimals = std::to_string(grid + steps % grid).substr(1);
        decimals.erase(decimals.find_last_not_of('0') + 1);
        out << decimals;
    }
    int grid_point(const Cell &cell)
    {
        int id = next();
        out << "CARTESIAN_POINT('',(";
        grid_real(cell[0]);
        out << ',';
        grid_real(cell[1]);
        out << ',';
        grid_real(cell[2]);
        out << ')';
        end();
        return id;
    }
    // Every direction is written once per file. Faces in the same plane
    // share it, across solids too.
    struct Written {
        int id = 0;
        V value{};
    };
    std::map<std::array<long long, 3>, Written> directions;
    Written &direction(V d)
    {
        auto &w = directions[{llround(d.x * 1e12), llround(d.y * 1e12), llround(d.z * 1e12)}];
        if (!w.id) {
            w.id = xyz(d, false);
            w.value = d;
        }
        return w;
    }
    struct Direction {
        int id = 0;
        V normal{};
        std::map<std::array<double, 3>, int> planes;
    };
    std::map<std::array<long long, 3>, Direction> dirs;

  public:
    // OCCT reads the complex FACETED_BREP + BREP_WITH_VOIDS as a plain solid
    // and drops its cavities. It reads them from a plain BREP_WITH_VOIDS whose
    // faces keep their compact POLY_LOOP bounds. Such a solid belongs to no
    // faceted representation: its product uses a generic one.
    void set_voids(bool present) { voids = present; }
    StepStream(const std::filesystem::path &file) : out(file, std::ios::binary)
    {
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.imbue(std::locale::classic());
        real_buffer.exceptions(std::ios::badbit | std::ios::failbit);
        real_buffer.imbue(std::locale::classic());
        real_buffer << std::uppercase << std::setprecision(16);
        auto now = std::time(nullptr);
        std::tm utc{};
#ifdef _WIN32
        gmtime_s(&utc, &now);
#else
        gmtime_r(&now, &utc);
#endif
        out << R"(ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('Extrusion toolpaths'),'2;1');
FILE_NAME('',')"
            << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ") << R"(',(''),(''),'SuperSlicer','SuperSlicer','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#2);
#2=APPLICATION_CONTEXT('core data for automotive mechanical design processes');
#3=PRODUCT_CONTEXT('',#2,'mechanical');
#4=PRODUCT_DEFINITION_CONTEXT('part definition',#2,'design');
#5=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#6=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#7=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#8=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#5,'distance_accuracy_value','');
#9=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#8))GLOBAL_UNIT_ASSIGNED_CONTEXT((#5,#6,#7))REPRESENTATION_CONTEXT('',''));
#10=CARTESIAN_POINT('',(0.,0.,0.));
#11=AXIS2_PLACEMENT_3D('',#10,$,$);
)";
        last = 11;
    }
    // With on_grid, the vertices are written on the 10 nm grid. Those which
    // fall on the same grid point become one point, and the edge between them
    // vanishes from the loops. A face which that would spoil keeps its exact
    // vertices instead: one with a hole left with fewer than three points,
    // passing twice through a point, turned over, losing half of its area or
    // keeping an edge between neighbouring grid points.
    int shell(const manifold::MeshGL64 &mesh, const std::vector<Panel> &faces, bool invert, bool on_grid,
              const std::function<void(double)> &report)
    {
        const size_t count = mesh.vertProperties.size() / 3;
        std::vector<int> pts(count), face_ids;
        std::vector<unsigned> same(count); // The vertex whose point each vertex uses
        std::iota(same.begin(), same.end(), 0u);
        std::vector<bool> exact(count, !on_grid);
        auto cell = [&](unsigned v) {
            const V p = mesh.GetVertPos(v);
            return Cell{llround(p.x * grid), llround(p.y * grid), llround(p.z * grid)};
        };
        auto written = [&](unsigned v) {
            if (exact[v])
                return mesh.GetVertPos(v);
            const Cell c = cell(v);
            return V(double(c[0]) / grid, double(c[1]) / grid, double(c[2]) / grid);
        };
        auto merged = [&](const Loop &loop) {
            Loop kept;
            for (unsigned v : loop)
                if (kept.empty() || kept.back() != same[v])
                    kept.push_back(same[v]);
            while (kept.size() > 1 && kept.back() == kept.front())
                kept.pop_back();
            return kept;
        };
        // A face whose vertices all fall on one or two points is not written.
        // Its neighbours lose the same edges, and meet each other instead.
        auto gone = [&](const Panel &face) {
            return std::all_of(face.loops.begin(), face.loops.end(),
                               [&](const Loop &loop) { return merged(loop).size() < 3; });
        };
        // Twice the area of a loop seen along the normal of its face.
        auto area = [&](const Loop &loop, V normal, bool as_written) {
            auto at = [&](unsigned v) { return as_written ? written(v) : mesh.GetVertPos(v); };
            const V origin = mesh.GetVertPos(loop.front());
            V sum(0., 0., 0.);
            for (size_t i = 0; i < loop.size(); ++i)
                sum += cross3(at(loop[i]) - origin, at(loop[(i + 1) % loop.size()]) - origin);
            return dot3(sum, normal);
        };
        for (bool again = on_grid; again;) {
            again = false;
            std::map<Cell, unsigned> first;
            for (const auto &face : faces)
                for (const auto &loop : face.loops)
                    for (unsigned v : loop)
                        same[v] = exact[v] ? v : first.try_emplace(cell(v), v).first->second;
            std::vector<unsigned> seen;
            for (const auto &face : faces) {
                if (gone(face))
                    continue;
                bool sound = true;
                seen.clear();
                for (const auto &loop : face.loops) {
                    const Loop kept = merged(loop);
                    seen.insert(seen.end(), kept.begin(), kept.end());
                    const double before = area(loop, face.normal, false);
                    const double after = kept.size() < 3 ? 0. : area(kept, face.normal, true);
                    sound = sound && before * after > 0 && std::abs(after) > std::abs(before) / 2;
                    // An edge between neighbouring grid points points anywhere:
                    // seen in the plane of a slanted face, it can run back
                    // along the previous edge and cross the loop.
                    for (size_t i = 0; sound && i < kept.size(); ++i) {
                        const unsigned a = kept[i], b = kept[(i + 1) % kept.size()];
                        const V step = written(b) - written(a);
                        sound = (exact[a] && exact[b]) ||
                                std::max({std::abs(step.x), std::abs(step.y), std::abs(step.z)}) > 1.5 / grid;
                    }
                }
                std::sort(seen.begin(), seen.end());
                sound = sound && std::adjacent_find(seen.begin(), seen.end()) == seen.end();
                if (sound)
                    continue;
                for (const auto &loop : face.loops)
                    for (unsigned v : loop)
                        if (!exact[v]) {
                            exact[v] = true;
                            again = true;
                        }
            }
        }
        for (size_t f = 0; f < faces.size(); ++f) {
            if (f % 1024 == 0)
                report(double(f) / faces.size());
            auto &face = faces[f];
            if (gone(face))
                continue;
            // A void shell is written inside out: reverse every loop.
            std::vector<Loop> loops;
            for (const auto &original : face.loops) {
                loops.push_back(merged(original));
                auto &loop = loops.back();
                if (invert)
                    std::reverse(loop.begin(), loop.end());
                for (auto v : loop)
                    if (!pts[v])
                        pts[v] = exact[v] ? xyz(mesh.GetVertPos(v), true) : grid_point(cell(v));
            }
            const V n = invert ? -face.normal : face.normal;
            auto &d = dirs[{llround(n.x * 1e12), llround(n.y * 1e12), llround(n.z * 1e12)}];
            if (!d.id) {
                const auto &w = direction(n);
                d.id = w.id;
                d.normal = w.value;
            }
            // Use the normal actually written, since the existing direction
            // cache may represent several nearby normals. Discard only
            // coordinates multiplied by exactly zero in the plane equation.
            // Equality then proves coplanarity without rounding a dot product.
            const unsigned first = loops.front().front();
            const V origin = written(first);
            auto &plane = d.planes[{d.normal.x == 0 ? 0.0 : origin.x,
                                    d.normal.y == 0 ? 0.0 : origin.y,
                                    d.normal.z == 0 ? 0.0 : origin.z}];
            if (!plane) {
                int axis = next();
                out << "AXIS2_PLACEMENT_3D('',#" << pts[first] << ",#" << d.id << ",$";
                end();
                plane = next();
                out << "PLANE('',#" << axis;
                end();
            }
            std::vector<int> bounds;
            for (size_t k = 0; k < loops.size(); ++k) {
                const auto &order = loops[k];
                std::vector<int> list;
                for (size_t j = 0; j < order.size(); ++j)
                    list.push_back(pts[order[j]]);
                int loop = next();
                out << "POLY_LOOP('',";
                refs(list);
                end();
                bounds.push_back(next());
                out << (k ? "FACE_BOUND('',#" : "FACE_OUTER_BOUND('',#") << loop << ",.T.";
                end();
            }
            face_ids.push_back(next());
            out << "FACE_SURFACE('',";
            refs(bounds);
            out << ",#" << plane << ",.T.";
            end();
        }
        int id = next();
        out << "CLOSED_SHELL('',";
        refs(face_ids);
        end();
        return id;
    }
    int solid(int outer, const std::vector<int> &holes = {})
    {
        if (holes.empty()) {
            int id = next();
            out << "FACETED_BREP('',#" << outer;
            end();
            return id;
        }
        std::vector<int> reversed;
        for (int shell : holes) {
            reversed.push_back(next());
            out << "ORIENTED_CLOSED_SHELL('',*,#" << shell << ",.F.";
            end();
        }
        int id = next();
        out << "BREP_WITH_VOIDS('',#" << outer << ",";
        refs(reversed);
        end();
        return id;
    }
    // Encode non-ASCII product names and protect Part 21 delimiters.
    static std::string encode(const std::string &s)
    {
        std::ostringstream out;
        out.imbue(std::locale::classic());
        for (char32_t c : std::wstring_convert<std::codecvt_utf8<char32_t>, char32_t>().from_bytes(s)) {
            if (c == 39)
                out << "''";
            else if (c == 92)
                out << "\\\\";
            else if (c >= 32 && c < 127)
                out << char(c);
            else
                out << "\\X4\\" << std::hex << std::uppercase << std::setw(8) << std::setfill('0') << unsigned(c)
                    << "\\X0\\";
        }
        return out.str();
    }
    Child product(const std::string &label, std::vector<int> bodies, bool root)
    {
        const std::string name = encode(label);
        int product = next();
        out << "PRODUCT('" << name << "','" << name << "','',(#3)";
        end();
        int form = next();
        out << "PRODUCT_DEFINITION_FORMATION('','',#" << product;
        end();
        int def = next();
        out << "PRODUCT_DEFINITION('design','',#" << form << ",#4";
        end();
        int shape = next();
        out << "PRODUCT_DEFINITION_SHAPE('','',#" << def;
        end();
        bodies.push_back(11);
        int rep = next();
        out << (root || voids ? "SHAPE_REPRESENTATION(''," : "FACETED_BREP_SHAPE_REPRESENTATION('',");
        refs(bodies);
        out << ",#9";
        end();
        next();
        out << "SHAPE_DEFINITION_REPRESENTATION(#" << shape << ",#" << rep;
        end();
        int placement = 11;
        if (!root) {
            placement = next();
            out << "AXIS2_PLACEMENT_3D('',#10,$,$";
            end();
        }
        return {def, rep, placement};
    }
    void group(const std::string &label, const std::vector<int> &bodies)
    {
        children.push_back(product(label, bodies, false));
    }
    void finish()
    {
        std::vector<int> placements;
        for (const auto &child : children)
            placements.push_back(child.placement);
        auto parent = product("Extrusion toolpaths", placements, true);
        int i = 0;
        for (const auto &child : children) {
            int occurrence = next();
            out << "NEXT_ASSEMBLY_USAGE_OCCURRENCE('" << ++i << "','','',#" << parent.def << ",#" << child.def
                << ",$";
            end();
            int placement = next();
            out << "PRODUCT_DEFINITION_SHAPE('Placement','',#" << occurrence;
            end();
            int transformation = next();
            out << "ITEM_DEFINED_TRANSFORMATION('','',#11,#" << child.placement;
            end();
            int rel = next();
            out << "(REPRESENTATION_RELATIONSHIP('','',#" << child.rep << ",#" << parent.rep
                << ") REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#" << transformation
                << ") SHAPE_REPRESENTATION_RELATIONSHIP()";
            end();
            next();
            out << "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#" << rel << ",#" << placement;
            end();
        }
        out << "ENDSEC;\nEND-ISO-10303-21;\n";
        out.close();
    }
};
size_t save_group(StepStream &writer, Geometry &g, bool prismatic, const Meter &report)
{
    double check_share = g.shapes.front().NumTri() > 100000 ? .55 : .20;
    verify(g, [&](double f) { report(f * check_share); });
    const size_t triangles = g.shapes.front().NumTri();
    auto shells = g.shapes.front().Decompose();
    std::vector<int> ids(shells.size());
    std::vector<std::vector<int>> holes(shells.size());
    std::vector<double> volumes;
    for (const auto &shell : shells)
        volumes.push_back(shell.Volume());
    writer.set_voids(std::any_of(volumes.begin(), volumes.end(), [](double v) { return v < 0; }));
    size_t done = 0;
    for (size_t i = 0; i < shells.size(); ++i) {
        if (!std::isfinite(volumes[i]) || std::abs(volumes[i]) <= 1e-12)
            throw std::runtime_error("Degenerate shell in " + g.name);
        const auto mesh = shells[i].GetMeshGL64();
        const size_t size = shells[i].NumTri();
        auto meter = [&](double f) { report(check_share + (1 - check_share) * (done + size * f) / triangles); };
        const auto faces = panels(mesh, prismatic, [&](double f) { meter(.4 * f); });
        ids[i] = writer.shell(mesh, faces, volumes[i] < 0, prismatic, [&](double f) { meter(.4 + .6 * f); });
        if (volumes[i] < 0) {
            size_t parent = shells.size();
            double smallest = std::numeric_limits<double>::max();
            for (size_t j = 0; j < shells.size(); ++j) {
                if (volumes[j] <= 0 || volumes[j] >= smallest || !inside(shells[j], mesh.GetVertPos(0)))
                    continue;
                parent = j;
                smallest = volumes[j];
            }
            if (parent == shells.size())
                throw std::runtime_error("Uncontained void in " + g.name);
            holes[parent].push_back(ids[i]);
        }
        done += size;
    }
    std::vector<int> bodies;
    for (size_t i = 0; i < shells.size(); ++i)
        if (volumes[i] > 0)
            bodies.push_back(writer.solid(ids[i], holes[i]));
    writer.group(g.name, bodies);
    report(1);
    return bodies.size();
}
} // namespace

bool write_faceted_step(const std::filesystem::path &file, const std::vector<StepBead> &beads,
                        const StepToolpathOptions &options, const StepExportProgress &progress,
                        std::string &warnings)
{
    auto report = [&](StepExportUpdate update) {
        if (progress && !progress(update))
            throw Cancelled{};
    };
    auto begin = [&](StepExportPhase phase, size_t index, size_t count, const std::string &name) -> Meter {
        report({phase, index, count, 0, StepExportEvent::Begin, name});
        return [&, phase, index, count](double f) { report({phase, index, count, f}); };
    };
    const bool by_object = fuse_by_object(options.grouping);
    const bool rectangular = rectangular_profile(options.grouping);
    std::map<std::pair<uint16_t, uint16_t>, Geometry> layers;
    std::map<uint16_t, Geometry> objects;
    std::vector<Geometry> results;
    std::string active;
    try {
        auto meter = begin(StepExportPhase::Build, 0, 1, "");
        const auto object_name = [&](uint16_t id) {
            return id > 0 && id < options.object_names.size() && !options.object_names[id].empty()
                       ? options.object_names[id]
                       : "Object " + std::to_string(id ? id : 1);
        };
        // Layers of several objects carry the object name to stay distinct.
        const bool several_objects = std::any_of(beads.begin(), beads.end(), [&](const StepBead &b) {
            return b.object_id != beads.front().object_id;
        });
        const Geometry *previous_layer = nullptr;
        for (size_t i = 0; i < beads.size(); ++i) {
            const auto &b = beads[i];
            auto &layer = layers[{b.object_id, b.layer_id}];
            layer.name = (several_objects && !by_object ? object_name(b.object_id) + " - " : std::string()) +
                         "Layer " + std::to_string(b.layer_id);
            active = layer.name + ", bead " + std::to_string(i + 1);
            auto start = b.start;
            if (b.segments.empty())
                throw std::runtime_error("Empty extrusion");
            size_t j = 0;
            for (const auto &seg : b.segments) {
                if (j % 32 == 0)
                    meter((i + double(j) / b.segments.size()) / beads.size());
                ++j;
                for (auto point : {start, seg.end})
                    for (double x : point)
                        if (!std::isfinite(x) || std::abs(x) > 1e6)
                            throw std::runtime_error("Invalid coordinates");
                if (!(seg.width > 1e-5 && seg.height > 1e-5 && seg.width <= 100 && seg.height <= 100))
                    throw std::runtime_error("Invalid extrusion dimensions");
                Seg s{start[0],   start[1],  start[2],   seg.end[0], seg.end[1],
                      seg.end[2], seg.width, seg.height, b.bridge};
                if (rectangular) {
                    // A bead continues its own path, or the previous bead of the
                    // same layer when the role changes without any travel.
                    const auto &path = layer.flat_segments;
                    s.continues = j > 1 || (previous_layer == &layer && !path.empty() && path.back().x == s.a &&
                                            path.back().y == s.b && path.back().z == s.c);
                    layer.flat_segments.push_back(s);
                } else {
                    layer.shapes.push_back(prism(s));
                    layer.witnesses.emplace_back((s.a + s.x) * .5, (s.b + s.y) * .5,
                                                 (s.c + s.z - (s.bridge ? s.w : s.h)) * .5);
                }
                start = seg.end;
            }
            previous_layer = &layer;
        }
        size_t i = 0;
        std::pair<uint16_t,uint16_t> previous{};
        double previous_top = 0.;
        for (auto &entry : layers) {
            auto &g = entry.second;
            active = g.name;
            meter = begin(StepExportPhase::FuseLayers, i++, layers.size(), active);
            M result;
            if (rectangular) {
                const double top = snap(g.flat_segments.front().z);
                // Use consecutive print planes for adaptive layers and bridges.
                // At a gap, ordinary extrusions carry the local layer height.
                double height = std::numeric_limits<double>::infinity();
                if (i > 1 && previous.first == entry.first.first &&
                    previous.second + 1 == entry.first.second && top > previous_top)
                    height = top - previous_top;
                else {
                    for (const Seg &s : g.flat_segments)
                        if (!s.bridge)
                            height = std::min(height, s.h);
                    if (!std::isfinite(height)) {
                        if ((i == 1 || previous.first != entry.first.first) &&
                            entry.first.second <= 1 && top > 0. && top <= g.flat_segments.front().h)
                            height = top;
                        else
                            throw std::runtime_error("Missing layer height for isolated bridge layer");
                    }
                }
                result = extrude_layer(g, height, g.bands, meter);
                previous = entry.first;
                previous_top = top;
                g.flat_segments.clear();
            } else
                result = unite(g.shapes, meter);
            g.shapes.clear();
            if (by_object) {
                auto id = entry.first.first;
                auto &o = objects[id];
                o.name = object_name(id);
                o.shapes.push_back(std::move(result));
                o.witnesses.insert(o.witnesses.end(), g.witnesses.begin(), g.witnesses.end());
                o.bands.insert(o.bands.end(), g.bands.begin(), g.bands.end());
            } else {
                g.shapes.push_back(std::move(result));
                results.push_back(std::move(g));
            }
        }
        layers.clear();
        i = 0;
        for (auto &entry : objects) {
            auto &g = entry.second;
            active = g.name;
            meter = begin(StepExportPhase::FuseObjects, i++, objects.size(), active);
            double layers_volume = 0.;
            for (const auto &part : g.shapes)
                layers_volume += part.Volume();
            // The inexpensive disjoint batches run first. Reserve most of
            // the estimate for the last, much larger intersections.
            g.shapes = {unite(g.shapes, [&](double f) { meter(std::pow(f, 16)); }, rectangular ? 1e-6 : 1e-5)};
            if (rectangular) {
                // Collapse the edges and ledges of a few nanometres left where
                // the outlines of two layers cross on the 1 nm grid. Rounding
                // the vertices to a grid instead would split the faces it moves.
                M clean = M(g.shapes.front().GetMeshGL64()).AsOriginal().Simplify(1e-5);
                if (clean.Status() != M::Error::NoError || !(clean.Volume() > 0) ||
                    std::abs(clean.Volume()-g.shapes.front().Volume()) > clean.Volume()*1e-6)
                    throw std::runtime_error("Invalid rectangular interface after simplification");
                g.shapes.front() = std::move(clean);
                // Stacked slabs only touch each other: then the object keeps
                // exactly the volume of its layers. A Boolean which drops
                // material, even a whole layer, cannot pass this check.
                std::sort(g.bands.begin(), g.bands.end());
                bool stacked = true;
                for (size_t k = 1; k < g.bands.size(); ++k)
                    stacked = stacked && g.bands[k].first >= g.bands[k - 1].second - 1e-9;
                const double volume = g.shapes.front().Volume();
                if (stacked && std::abs(volume - layers_volume) > layers_volume * 1e-6) {
                    std::ostringstream message;
                    message << std::setprecision(10) << "The object union kept " << volume << " of the "
                            << layers_volume << " mm3 of its stacked layers";
                    throw std::runtime_error(message.str());
                }
            }
            results.push_back(std::move(g));
        }
        begin(StepExportPhase::Assemble, 0, 1, "");
        StepStream writer(file);
        std::string disconnected;
        for (size_t k = 0; k < results.size(); ++k) {
            auto &g = results[k];
            active = g.name;
            size_t count = save_group(writer, g, rectangular,
                                      begin(StepExportPhase::Transfer, k, results.size(), active));
            if (by_object && count > 1) {
                if (!disconnected.empty())
                    disconnected += '\n';
                disconnected += active + " (" + std::to_string(count) + ")";
                report({StepExportPhase::Transfer, k, results.size(), 1, StepExportEvent::KeepSeparate,
                        active + " (" + std::to_string(count) + ")"});
            }
            g.shapes.clear();
        }
        begin(StepExportPhase::Write, 0, 1, "");
        writer.finish();
        warnings = std::move(disconnected);
        return true;
    } catch (const Cancelled &) {
        return false;
    } catch (const std::exception &e) {
        throw std::runtime_error(active + " / " + e.what());
    }
}
} // namespace Slic3r
