#ifndef slic3r_GUI_StepExportDialog_hpp_
#define slic3r_GUI_StepExportDialog_hpp_

#include "occt_wrapper/StepToolpaths.hpp"

class wxWindow;
class wxString;

namespace Slic3r::GUI {

bool run_step_export(wxWindow *parent, const wxString &title, const wxString &destination,
                     StepToolpathGrouping grouping, const std::function<bool(const StepExportProgress &)> &write);

} // namespace Slic3r::GUI

#endif
