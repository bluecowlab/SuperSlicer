#ifndef slic3r_StepObjectFusion_hpp_
#define slic3r_StepObjectFusion_hpp_

#include <TopoDS_Shape.hxx>

#include <cstddef>
#include <functional>
#include <vector>

namespace Slic3r {

struct StepObjectFusionResult {
    TopoDS_Shape shape;
    // Each index marks the boundary immediately before a retained interval.
    std::vector<size_t> separate_at;
};

// Fuse a contiguous stack, retrying rejected interfaces with different partitions.
StepObjectFusionResult fuse_object_layers(const std::vector<TopoDS_Shape> &layers,
                                         const std::function<TopoDS_Shape(const TopoDS_Shape &, const TopoDS_Shape &,
                                                                          size_t, size_t)> &join,
                                         const bool &cancelled);

} // namespace Slic3r

#endif
