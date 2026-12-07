#include "StepExportDialog.hpp"
#include "I18N.hpp"

#include <wx/button.h>
#include <wx/collpane.h>
#include <wx/dialog.h>
#include <wx/gauge.h>
#include <wx/sizer.h>
#include <wx/stattext.h>
#include <wx/textctrl.h>
#include <wx/timer.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <future>
#include <mutex>
#include <utility>

namespace Slic3r::GUI {
namespace {

wxString phase_name(StepExportPhase phase)
{
    switch (phase) {
    case StepExportPhase::Build: return _L("Building extrusion solids...");
    case StepExportPhase::FuseLayers: return _L("Fusing segments within each layer...");
    case StepExportPhase::FuseObjects: return _L("Fusing layers within each object...");
    case StepExportPhase::Assemble: return _L("Assembling STEP parts...");
    case StepExportPhase::Transfer: return _L("Converting shapes to STEP entities...");
    case StepExportPhase::Write: return _L("Writing the STEP file...");
    case StepExportPhase::Publish: return _L("Saving the completed file...");
    }
    return {};
}

const std::array<int, 8> &phase_boundaries(StepToolpathGrouping grouping)
{
    static constexpr std::array<int, 8> separate{0, 40, 40, 40, 48, 85, 98, 100};
    static constexpr std::array<int, 8> grouped{0, 35, 35, 35, 37, 74, 96, 100};
    static constexpr std::array<int, 8> layers{0, 3, 71, 71, 72, 98, 99, 100};
    static constexpr std::array<int, 8> fused{0, 2, 24, 74, 75, 98, 99, 100};
    switch (grouping) {
    case StepToolpathGrouping::GroupByObject: return grouped;
    case StepToolpathGrouping::RectangularByLayer:
    case StepToolpathGrouping::FuseByLayer: return layers;
    case StepToolpathGrouping::RectangularByObject:
    case StepToolpathGrouping::FuseByObject: return fused;
    default: return separate;
    }
}

} // namespace

bool run_step_export(wxWindow *parent, const wxString &title, const wxString &destination,
                     StepToolpathGrouping grouping, const std::function<bool(const StepExportProgress &)> &write)
{
    using Clock = std::chrono::steady_clock;
    wxDialog dialog(parent, wxID_ANY, title, wxDefaultPosition, wxDefaultSize, wxDEFAULT_DIALOG_STYLE | wxRESIZE_BORDER);
    const int margin = dialog.FromDIP(12);
    auto *layout = new wxBoxSizer(wxVERTICAL);
    auto *status = new wxStaticText(&dialog, wxID_ANY, phase_name(StepExportPhase::Build));
    status->SetMinSize(dialog.FromDIP(wxSize(560, -1)));
    auto *gauge = new wxGauge(&dialog, wxID_ANY, 1000);
    auto *elapsed = new wxStaticText(&dialog, wxID_ANY, {});
    auto *details = new wxCollapsiblePane(&dialog, wxID_ANY, _L("STEP export details"),
        wxDefaultPosition, wxDefaultSize, wxCP_DEFAULT_STYLE | wxCP_NO_TLW_RESIZE);
    wxWindow *detail_panel = details->GetPane();
    auto *log = new wxTextCtrl(detail_panel, wxID_ANY, {}, wxDefaultPosition, dialog.FromDIP(wxSize(560, 210)),
                               wxTE_MULTILINE | wxTE_READONLY);
    auto *detail_layout = new wxBoxSizer(wxVERTICAL);
    detail_layout->Add(log, 1, wxEXPAND | wxTOP, margin / 2);
    detail_panel->SetSizer(detail_layout);
    details->Collapse(false);
    auto *cancel = new wxButton(&dialog, wxID_CANCEL, _L("Cancel"));
    layout->Add(status, 0, wxEXPAND | wxALL, margin);
    layout->Add(gauge, 0, wxEXPAND | wxLEFT | wxRIGHT, margin);
    layout->Add(elapsed, 0, wxEXPAND | wxALL, margin);
    layout->Add(details, 0, wxEXPAND | wxLEFT | wxRIGHT, margin);
    layout->Add(cancel, 0, wxALIGN_RIGHT | wxALL, margin);
    dialog.SetSizerAndFit(layout);
    dialog.SetEscapeId(wxID_CANCEL);
    dialog.CentreOnParent();
    details->Bind(wxEVT_COLLAPSIBLEPANE_CHANGED, [&](wxCollapsiblePaneEvent &) { layout->Fit(&dialog); });

    const auto started = Clock::now();
    const auto elapsed_seconds = [&] { return std::chrono::duration<double>(Clock::now() - started).count(); };
    const auto append = [&](const wxString &message) {
        log->AppendText(wxString::Format("[%0.1f s] ", elapsed_seconds()) + message + "\n");
    };
    append(_L("STEP destination") + "  " + destination);

    std::mutex progress_mutex;
    StepExportUpdate latest{StepExportPhase::Build};
    std::vector<StepExportUpdate> events;
    std::atomic<bool> cancel_requested{false};
    bool finished = false;
    bool saved = false;
    std::exception_ptr error;
    const auto request_cancel = [&] {
        if (!cancel_requested.exchange(true)) {
            cancel->Disable();
            status->SetLabel(_L("Cancelling..."));
            append(_L("Cancellation requested."));
        }
    };
    cancel->Bind(wxEVT_BUTTON, [&](wxCommandEvent &) {
        if (finished)
            dialog.EndModal(wxID_OK);
        else
            request_cancel();
    });
    dialog.Bind(wxEVT_CLOSE_WINDOW, [&](wxCloseEvent &event) {
        if (finished) {
            dialog.EndModal(wxID_OK);
        } else {
            request_cancel();
            if (event.CanVeto())
                event.Veto();
            else
                event.Skip();
        }
    });

    auto worker = std::async(std::launch::async, [&] {
        return write([&](const StepExportUpdate &update) {
            if (cancel_requested.load())
                return false;
            const std::lock_guard<std::mutex> lock(progress_mutex);
            latest = update;
            if (update.event != StepExportEvent::Update)
                events.push_back(update);
            return true;
        });
    });

    const auto &boundaries = phase_boundaries(grouping);
    StepExportPhase previous_phase = StepExportPhase::Build;
    int last_milestone = 0;
    int last_position = 0;
    double next_write_log = 0;
    wxTimer timer(&dialog);
    dialog.Bind(wxEVT_TIMER, [&](wxTimerEvent &) {
        StepExportUpdate update{StepExportPhase::Build};
        std::vector<StepExportUpdate> pending;
        {
            const std::lock_guard<std::mutex> lock(progress_mutex);
            update = latest;
            pending.swap(events);
        }
        for (const StepExportUpdate &event : pending) {
            const wxString group = wxString::FromUTF8(event.group.c_str());
            if (event.event == StepExportEvent::KeepSeparate) {
                append(_L("Solids kept separate") + "  " + group);
            } else {
                wxString message = phase_name(event.phase);
                if (!group.empty())
                    message += wxString::Format("  %zu / %zu  ", event.completed + 1, event.total) + group;
                append(message);
            }
        }

        const auto phase = static_cast<size_t>(update.phase);
        const double fraction = std::clamp((update.completed + update.active_fraction) / update.total, 0.0, 1.0);
        const int position = 10 * boundaries[phase] +
            int(std::round(10 * (boundaries[phase + 1] - boundaries[phase]) * fraction));
        last_position = std::max(last_position, std::min(position, 990));
        if (update.phase != previous_phase) {
            last_milestone = 0;
            next_write_log = elapsed_seconds() + 3;
            previous_phase = update.phase;
        }
        if (!cancel_requested.load()) {
            if (update.phase == StepExportPhase::Write) {
                gauge->Pulse();
                if (elapsed_seconds() >= next_write_log) {
                    append(_L("STEP file writing is still in progress."));
                    next_write_log += 3;
                }
            } else {
                gauge->SetValue(last_position);
            }
            wxString label = phase_name(update.phase);
            if (update.total > 1) {
                const bool active_fusion = update.phase == StepExportPhase::FuseLayers || update.phase == StepExportPhase::FuseObjects;
                label += wxString::Format("  %zu / %zu", std::min(update.completed + size_t(active_fusion), update.total), update.total);
            }
            status->SetLabel(label);
            const int milestone = int(fraction * 10);
            if (milestone > last_milestone && update.event == StepExportEvent::Update) {
                append(label + wxString::Format("  %d %%", int(fraction * 100)));
                last_milestone = milestone;
            }
        }
        elapsed->SetLabel(wxString::Format(_L("Progress %d %%  |  Elapsed %.1f s"), last_position / 10, elapsed_seconds()));

        if (worker.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            timer.Stop();
            try {
                saved = worker.get();
            } catch (const std::exception &failure) {
                error = std::current_exception();
                append(wxString::FromUTF8(failure.what()));
            } catch (...) {
                error = std::current_exception();
            }
            finished = true;
            const wxString final_status = error ? _L("STEP export failed.") :
                (saved ? _L("STEP file saved.") : _L("STEP export cancelled."));
            if (saved) {
                gauge->SetValue(1000);
                elapsed->SetLabel(wxString::Format(_L("Progress %d %%  |  Elapsed %.1f s"), 100, elapsed_seconds()));
            } else {
                gauge->SetValue(last_position);
            }
            status->SetLabel(final_status);
            append(final_status);
            if (details->IsCollapsed())
                dialog.EndModal(wxID_OK);
            else {
                cancel->SetLabel(_L("Close"));
                cancel->Enable();
            }
        }
    }, timer.GetId());

    timer.Start(75);
    dialog.ShowModal();
    timer.Stop();
    if (worker.valid())
        saved = worker.get();
    if (error)
        std::rethrow_exception(error);
    return saved;
}

} // namespace Slic3r::GUI
