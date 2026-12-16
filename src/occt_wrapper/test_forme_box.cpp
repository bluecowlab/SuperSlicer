// End-to-end regression on the project that exposed silent infill loss.
// Uses the same in-memory slicer result as the export dialog.
#include "libslic3r/Format/STEP.hpp"
#include "libslic3r/GCode/ToolpathBeads.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include <chrono>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

int main(int argc, char **argv)
{
    using namespace Slic3r;
    namespace fs = std::filesystem;
    // An optional fifth argument "any" exports another project than Forme-Box.
    if (argc < 3 || argc > 5)
        return 2;
    try {
        DynamicPrintConfig config;
        ConfigSubstitutionContext substitutions(ForwardCompatibilitySubstitutionRule::EnableSilent);
        Model model = Model::read_from_file(argv[1], &config, &substitutions, Model::LoadAttribute::AddDefaultInstances);
        FullPrintConfig defaults;
        defaults.apply(config, true);
        config.apply(defaults, true);
        Print print;
        for (auto *o : model.objects)
            print.auto_assign_extruders(o);
        print.apply(model, config);
        const auto validation = print.validate();
        if (validation.first != PrintBase::PrintValidationError::pveNone)
            throw std::runtime_error(validation.second);
        print.process();
        GCodeProcessorResult result;
        fs::path output = fs::u8path(argv[2]);
        fs::create_directories(output.parent_path());
        auto gcode = output;
        print.export_gcode(gcode.replace_extension(".gcode").string(), &result, nullptr);
        // Another project may hold several objects: read them as the export
        // dialog does for all sliced objects.
        const bool any = argc == 5 && std::string(argv[4]) == "any";
        auto beads = any ? extract_labeled_toolpath_beads(result) : extract_toolpath_beads(result, std::nullopt);
        std::set<int> layers;
        size_t count=0;
        for(const auto &b:beads){ layers.insert(b.layer_id); count+=b.segments.size(); }
        if(!any && (layers.size()!=15 || count!=5417))
            throw std::runtime_error("Unexpected Forme-Box toolpaths");
        auto start=std::chrono::steady_clock::now();
        int milestone=-1;
        auto progress=[&](const StepExportUpdate &u){
            int m=int(u.phase)*100 + int((u.completed+u.active_fraction)*20/u.total);
            if(m>milestone){
               milestone=m;
               std::cout << std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()
                         <<" phase="<<int(u.phase)<<" progress="<<(m%100)*5<<"%"<<std::endl;
            }
            return true;
        };
        std::string warnings;
        StepToolpathOptions options{StepToolpathGrouping::FuseByObject,result.object_names};
        if (argc >= 4) {
            const std::string mode(argv[3]);
            if (mode == "rect-object")
                options.grouping = StepToolpathGrouping::RectangularByObject;
            else if (mode == "rect-layer")
                options.grouping = StepToolpathGrouping::RectangularByLayer;
            else
                throw std::invalid_argument("Unknown profile");
        }
        if(!store_toolpaths_step(argv[2],beads,options,progress,&warnings) || !warnings.empty())
            throw std::runtime_error("Full fusion failed: "+warnings);
        return 0;
    } catch(const std::exception &e){
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
