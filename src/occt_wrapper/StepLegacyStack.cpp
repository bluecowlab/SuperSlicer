// Legacy OCCT interval solver. Built only for historical regression cases.
#include "StepObjectFusion.hpp"
#include "StepLayerJoin.hpp"
#include <BRepBndLib.hxx>
#include <BRep_Builder.hxx>
#include <Bnd_Box.hxx>
#include <TopoDS_Compound.hxx>
#include <algorithm>
#include <map>
#include <tuple>
namespace Slic3r {
namespace {
TopoDS_Compound make_compound(const std::vector<TopoDS_Shape> &shapes)
{
    BRep_Builder builder;
    TopoDS_Compound compound;
    builder.MakeCompound(compound);
    for (const TopoDS_Shape &shape : shapes)
        builder.Add(compound, shape);
    return compound;
}

} // namespace

StepObjectFusionResult fuse_object_layers(const std::vector<TopoDS_Shape> &layers,
                                         const std::function<TopoDS_Shape(const TopoDS_Shape &, const TopoDS_Shape &,
                                                                          size_t, size_t)> &join,
                                         const bool &cancelled)
{
    using LayerInterval = std::pair<size_t, size_t>;
    const size_t count = layers.size();
    if (count == 0)
        return {};
    std::vector<std::pair<double, double>> z_bounds;
    z_bounds.reserve(count);
    for (const TopoDS_Shape &layer : layers) {
        Bnd_Box bounds;
        BRepBndLib::AddOptimal(layer, bounds, false, false);
        z_bounds.emplace_back(bounds.CornerMin().Z(), bounds.CornerMax().Z());
    }

    // Keep retries bounded even when the kernel rejects several adjacent intervals.
    size_t attempts_left = count - 1 + std::clamp<size_t>(count * 3, 10, 64);
    const size_t cache_limit = (count <= 32 ? 8 : 4) * count;
    size_t cached_layers = 0;
    std::map<LayerInterval, TopoDS_Shape> cache;
    const auto solve = [&](const auto &self, size_t first, size_t last) -> TopoDS_Shape {
        if (cancelled || attempts_left == 0)
            return {};
        if (last - first == 1)
            return layers[first];
        const LayerInterval interval{first, last};
        if (auto existing = cache.find(interval); existing != cache.end())
            return existing->second;

        // Prefer a balanced tree, with thick bridge cordons joined inside its branches.
        std::vector<double> upper_bottoms(last - first);
        upper_bottoms.back() = z_bounds[last - 1].first;
        for (size_t i = last - 1; i > first; --i)
            upper_bottoms[i - first - 1] = std::min(z_bounds[i - 1].first, upper_bottoms[i - first]);
        std::vector<std::tuple<bool, size_t, double, size_t>> splits;
        double lower_top = z_bounds[first].second;
        for (size_t split = first + 1; split < last; ++split) {
            lower_top = std::max(lower_top, z_bounds[split - 1].second);
            const double overlap = lower_top - upper_bottoms[split - first];
            const size_t longest = std::max(split - first, last - split);
            if (last - first > 16 && longest > (last - first) - (last - first) / 4)
                continue;
            splits.emplace_back(overlap > step_layer_contact_tolerance, longest, overlap, split);
        }
        std::sort(splits.begin(), splits.end());

        TopoDS_Shape shape;
        for (const auto &candidate : splits) {
            if (cancelled || attempts_left == 0)
                break;
            const size_t split = std::get<3>(candidate);
            const TopoDS_Shape lower = self(self, first, split);
            if (lower.IsNull())
                continue;
            const TopoDS_Shape upper = self(self, split, last);
            if (upper.IsNull())
                continue;
            --attempts_left;
            shape = join(lower, upper, first, last);
            if (!shape.IsNull())
                break;
        }

        if (!shape.IsNull()) {
            // Limit the retained intermediate geometry to a few copies of the input stack.
            while (!cache.empty() && cached_layers + last - first > cache_limit) {
                const auto smallest = std::min_element(cache.begin(), cache.end(), [](const auto &a, const auto &b) {
                    return a.first.second - a.first.first < b.first.second - b.first.first;
                });
                if (!smallest->second.IsNull())
                    cached_layers -= smallest->first.second - smallest->first.first;
                cache.erase(smallest);
            }
            cached_layers += last - first;
        }
        cache.emplace(interval, shape);
        return shape;
    };
    TopoDS_Shape united = solve(solve, 0, count);
    if (cancelled)
        return {};
    if (!united.IsNull())
        return {std::move(united), {}};

    // If a valid union could not be built, preserve the largest fused intervals
    // that can cover the object without overlapping each other in Z.
    std::vector<double> remaining_bottom(count);
    remaining_bottom.back() = z_bounds.back().first;
    for (size_t i = count - 1; i > 0; --i)
        remaining_bottom[i - 1] = std::min(z_bounds[i - 1].first, remaining_bottom[i]);
    std::vector<bool> safe_boundary(count + 1, true);
    std::vector<double> boundary_z(count + 1);
    double previous_top = z_bounds.front().second;
    for (size_t i = 1; i < count; ++i) {
        safe_boundary[i] = previous_top <= remaining_bottom[i] + step_layer_contact_tolerance;
        boundary_z[i] = (previous_top + remaining_bottom[i]) * 0.5;
        previous_top = std::max(previous_top, z_bounds[i].second);
    }

    const size_t unreachable = count + 1;
    std::vector<size_t> parts(count + 1, unreachable);
    std::vector<size_t> previous(count + 1, unreachable);
    parts[0] = 0;
    for (size_t first = 0; first < count; ++first) {
        if (parts[first] == unreachable)
            continue;
        const auto consider = [&](size_t last, const TopoDS_Shape &shape) {
            if (!safe_boundary[last] || parts[first] + 1 >= parts[last])
                return;
            Bnd_Box bounds;
            BRepBndLib::AddOptimal(shape, bounds, false, false);
            constexpr double margin = step_layer_contact_tolerance * 0.5;
            if ((first > 0 && bounds.CornerMin().Z() < boundary_z[first] - margin) ||
                (last < count && bounds.CornerMax().Z() > boundary_z[last] + margin))
                return;
            parts[last] = parts[first] + 1;
            previous[last] = first;
        };
        consider(first + 1, layers[first]);
        for (auto it = cache.lower_bound({first, first + 2}); it != cache.end() && it->first.first == first; ++it)
            if (!it->second.IsNull())
                consider(it->first.second, it->second);
    }
    if (parts[count] == unreachable)
        return {};

    std::vector<TopoDS_Shape> retained;
    std::vector<size_t> separate_at;
    for (size_t last = count; last > 0; last = previous[last]) {
        const size_t first = previous[last];
        retained.push_back(last - first == 1 ? layers[first] : cache.at({first, last}));
        if (first > 0)
            separate_at.push_back(first);
    }
    std::reverse(retained.begin(), retained.end());
    std::reverse(separate_at.begin(), separate_at.end());
    return {make_compound(retained), std::move(separate_at)};
}

} // namespace Slic3r
