#include "StepFusionProcess.hpp"

#include <BinTools.hxx>
#include <boost/process.hpp>
#if defined(_WIN32)
#include <boost/process/windows.hpp>
#include <windows.h>
#endif
#ifndef SLIC3R_STEP_FUSION_WORKER_PATH
#include <boost/dll/runtime_symbol_info.hpp>
#endif

#include <algorithm>
#include <chrono>
#include <fstream>
#include <stdexcept>
#include <thread>
#include <utility>

namespace Slic3r {
namespace {

namespace fs = std::filesystem;
namespace bp = boost::process;
using namespace std::chrono_literals;

fs::path worker_path()
{
#ifdef SLIC3R_STEP_FUSION_WORKER_PATH
    return SLIC3R_STEP_FUSION_WORKER_PATH;
#else
    const fs::path module = boost::dll::symbol_location(worker_path).native();
#ifdef _WIN32
    return module.parent_path() / "StepFusionWorker.exe";
#else
    return module.parent_path() / "StepFusionWorker";
#endif
#endif
}

void stop_worker(bp::child &process)
{
#ifdef _WIN32
    // Boost closes its process handle when terminating on Windows. Keep it
    // open long enough to ensure the worker released the temporary files.
    const HANDLE handle = process.native_handle();
    if (process.running() && !::TerminateProcess(handle, 1) &&
        ::WaitForSingleObject(handle, 0) != WAIT_OBJECT_0)
        throw std::runtime_error("Could not stop the STEP fusion worker");
    if (::WaitForSingleObject(handle, 2000) != WAIT_OBJECT_0)
        throw std::runtime_error("Could not stop the STEP fusion worker");
#else
    process.terminate();
    process.wait();
#endif
}

} // namespace

StepFusionResult fuse_step_in_worker(const TopoDS_Shape &operands, const fs::path &directory,
                                    bool stacked_layers, const std::function<bool(double)> &progress)
{
    const fs::path worker = worker_path();
    if (!fs::is_regular_file(worker))
        throw std::runtime_error("StepFusionWorker is missing next to the STEP module");

    const fs::path output = directory / "fused.bin";
    fs::remove(output);
    const fs::path diagnostic = directory / "fusion-error";
    fs::remove(diagnostic);
    const fs::path progress_file = directory / "fusion-progress";
    std::ofstream(progress_file, std::ios::binary).put(0);
    {
        std::ofstream input(directory / "operands.bin", std::ios::binary);
        if (!input)
            throw std::runtime_error("Could not write geometry for the STEP fusion worker");
        BinTools::Write(operands, input);
        input.close();
        if (!input)
            throw std::runtime_error("Could not write geometry for the STEP fusion worker");
    }

    const auto mode = fs::path(stacked_layers ? "stacked" : "layer").native();
    bp::child process(worker.native(), mode, bp::start_dir = directory.native(),
                      (bp::std_out & bp::std_err) > bp::null
#ifdef _WIN32
                      , bp::windows::hide
#endif
    );
    const auto stall_limit = step_fusion_stall_limit(stacked_layers);
    auto deadline = std::chrono::steady_clock::now() + stall_limit;
    double last_fraction = 0;
    auto last_activity = fs::last_write_time(progress_file);
    for (;;) {
        const int percent = std::ifstream(progress_file, std::ios::binary).get();
        const double fraction = std::clamp(percent / 100.0, 0.0, 1.0);
        if (fraction > last_fraction)
            last_fraction = fraction;
        std::error_code timestamp_error;
        const auto activity = fs::last_write_time(progress_file, timestamp_error);
        if (!timestamp_error && activity != last_activity) {
            last_activity = activity;
            deadline = std::chrono::steady_clock::now() + stall_limit;
        }
        if (progress && !progress(std::min(last_fraction, 0.99))) {
            stop_worker(process);
            return {StepFusionStatus::Cancelled, {}};
        }
        if (!process.running())
            break;
        if (std::chrono::steady_clock::now() >= deadline) {
            stop_worker(process);
            return {StepFusionStatus::TimedOut, {}};
        }
        std::this_thread::sleep_for(50ms);
    }
    if (process.exit_code() == 3) {
        std::string reason;
        std::ifstream diagnostic_file(diagnostic);
        std::getline(diagnostic_file, reason);
        return {StepFusionStatus::Invalid, {}, std::move(reason)};
    }
    if (process.exit_code() != 0)
        throw std::runtime_error("The STEP fusion worker exited with code " + std::to_string(process.exit_code()));

    std::ifstream file(output, std::ios::binary);
    TopoDS_Shape shape;
    BinTools::Read(shape, file);
    if (shape.IsNull())
        throw std::runtime_error("The STEP fusion worker returned no geometry");
    return {StepFusionStatus::Complete, std::move(shape)};
}

} // namespace Slic3r
