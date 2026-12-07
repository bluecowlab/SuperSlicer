///|/ Copyright (c) Prusa Research 2022 Lukáš Matěna @lukasmatena, Tomáš Mészáros @tamasmeszaros
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include "STEP.hpp"
#include "occt_wrapper/OCCTWrapper.hpp"

#include "libslic3r/GCode/ToolpathBeads.hpp"

#include "libslic3r/Model.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Utils.hpp"

#include <boost/filesystem.hpp>
#include <boost/dll/runtime_symbol_info.hpp>
#include <boost/log/trivial.hpp>

#include <string>
#include <functional>

#ifdef _WIN32
    #include<windows.h>
#else
    #include<occt_wrapper/OCCTWrapper.hpp>
    #include <dlfcn.h>
#endif


namespace Slic3r {

#if defined(__APPLE__) && defined(SLIC3R_ENABLE_FORMAT_STEP)
extern "C" bool load_step_internal(const char *path, OCCTResult *res, std::optional<std::pair<double, double>> deflections);
extern "C" bool write_toolpaths_step_with_progress(
    const std::string &, const std::vector<StepBead> &, const StepToolpathOptions &, const StepExportProgress &, std::string &);
#endif

#ifndef __APPLE__
template<class Function>
Function load_occt_symbol(const char *name)
{
    auto libpath = boost::dll::program_location().parent_path();
#ifdef _WIN32
    libpath /= "OCCTWrapper.dll";
    static const HMODULE module = LoadLibraryW(libpath.wstring().c_str());
    if (module == nullptr)
        throw Slic3r::RuntimeError("Cannot load OCCTWrapper.dll");
    auto symbol = GetProcAddress(module, name);
#else
    libpath /= "OCCTWrapper.so";
    static void *const module = dlopen(libpath.c_str(), RTLD_NOW | RTLD_GLOBAL);
    if (module == nullptr)
        throw Slic3r::RuntimeError(std::string("Cannot load OCCTWrapper.so: ") + dlerror());
    auto symbol = dlsym(module, name);
#endif
    if (symbol == nullptr)
        throw Slic3r::RuntimeError(std::string("Cannot find function in OCCTWrapper: ") + name);
    return reinterpret_cast<Function>(symbol);
}
#endif

LoadStepFn get_load_step_fn()
{
#ifdef SLIC3R_ENABLE_FORMAT_STEP
#ifdef __APPLE__
    return &load_step_internal;
#else
    static const LoadStepFn load_step_fn = load_occt_symbol<LoadStepFn>("load_step_internal");
    return load_step_fn;
#endif
#else
    return nullptr;
#endif
}

#ifdef SLIC3R_ENABLE_FORMAT_STEP
bool store_toolpaths_step(const std::string &filename, const std::vector<ToolpathBead> &beads,
                          const StepToolpathOptions &options,
                          const StepExportProgress &progress, std::string *unfused_groups)
{
#ifdef __APPLE__
    const WriteToolpathsStepFn write_step = &write_toolpaths_step_with_progress;
#else
    static const WriteToolpathsStepFn write_step = load_occt_symbol<WriteToolpathsStepFn>("write_toolpaths_step_with_progress");
#endif
    auto to_coordinates = [](const Vec3f &point) -> std::array<double, 3> {
        return {point.x(), point.y(), point.z()};
    };
    std::vector<StepBead> geometry;
    geometry.reserve(beads.size());
    for (const ToolpathBead &bead : beads) {
        const bool bridge = bead.role == GCodeExtrusionRole::BridgeInfill ||
                            bead.role == GCodeExtrusionRole::InternalBridgeInfill;
        auto &target = geometry.emplace_back(StepBead{to_coordinates(bead.start), bead.layer_id, bridge, {}, bead.object_id});
        target.segments.reserve(bead.segments.size());
        for (const ToolpathBeadSegment &segment : bead.segments)
            target.segments.push_back({to_coordinates(segment.end), segment.width, segment.height});
    }

    std::string error;
    const bool saved = write_step(filename, geometry, options, progress, error);
    if (!saved && !error.empty())
        throw Slic3r::RuntimeError(error);
    if (unfused_groups != nullptr)
        *unfused_groups = std::move(error);
    return saved;
}
#endif

bool load_step(const char *path, Model *model /*BBS:, ImportStepProgressFn proFn*/, std::optional<std::pair<double, double>> deflections)
{
    OCCTResult occt_object;

    LoadStepFn load_step_fn = get_load_step_fn();

    if (!load_step_fn)
        return false;

    load_step_fn(path, &occt_object, deflections);

    assert(! occt_object.volumes.empty());
    
    assert(boost::algorithm::iends_with(occt_object.object_name, ".stp")
        || boost::algorithm::iends_with(occt_object.object_name, ".step"));
    occt_object.object_name.erase(occt_object.object_name.find("."));
    assert(! occt_object.object_name.empty());


    ModelObject* new_object = model->add_object();
    new_object->input_file = path;
    if (new_object->volumes.size() == 1 && ! occt_object.volumes.front().volume_name.empty())
        new_object->name = new_object->volumes.front()->name;
    else
        new_object->name = occt_object.object_name;

    for (size_t i = 0; i < occt_object.volumes.size(); ++i) {
        TriangleMesh triangle_mesh;
        triangle_mesh.from_facets(std::move(occt_object.volumes[i].facets));
        ModelVolume* new_volume = new_object->add_volume(std::move(triangle_mesh));

        new_volume->name = occt_object.volumes[i].volume_name.empty()
                       ? std::string("Part") + std::to_string(i + 1)
                       : occt_object.volumes[i].volume_name;
        new_volume->source.input_file = path;
        new_volume->source.object_idx = (int)model->objects.size() - 1;
        new_volume->source.volume_idx = (int)new_object->volumes.size() - 1;
    }

    return true;
}

}; // namespace Slic3r
