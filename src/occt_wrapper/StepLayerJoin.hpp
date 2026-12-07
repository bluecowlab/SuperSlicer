#ifndef slic3r_StepLayerJoin_hpp_
#define slic3r_StepLayerJoin_hpp_

#include <Message_ProgressRange.hxx>
#include <TopoDS_Shape.hxx>

namespace Slic3r {

inline constexpr double step_layer_contact_tolerance = 1e-5;

// Join two bodies whose interiors lie on opposite sides of a horizontal plane.
// Returns a null shape when the interface cannot be joined as closed shells.
TopoDS_Shape join_step_layers(const TopoDS_Shape &lower, const TopoDS_Shape &upper,
                            double lower_top, double upper_bottom, const Message_ProgressRange &progress);

} // namespace Slic3r

#endif
