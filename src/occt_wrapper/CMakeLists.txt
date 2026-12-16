cmake_minimum_required(VERSION 3.13)
project(OCCTWrapper)

if (APPLE)
    # TODO: we need to fix notarization with the separate shared library
    add_library(OCCTWrapper STATIC OCCTWrapper.cpp StepToolpaths.cpp StepToolpaths.hpp)
else ()
    add_library(OCCTWrapper MODULE OCCTWrapper.cpp StepToolpaths.cpp StepToolpaths.hpp)
endif ()
# Fixed, offline copy of Manifold 3.5.5 (Apache-2.0). No cross-section backend.
set(manifold_dir "${CMAKE_CURRENT_SOURCE_DIR}/third_party/manifold")
file(GLOB manifold_sources CONFIGURE_DEPENDS "${manifold_dir}/src/*.cpp")
add_library(step_manifold STATIC ${manifold_sources})
set_target_properties(step_manifold PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_include_directories(step_manifold SYSTEM PUBLIC "${manifold_dir}/include")
target_compile_features(step_manifold PRIVATE cxx_std_17)
target_compile_definitions(step_manifold PRIVATE MANIFOLD_PAR=-1 NOMINMAX)
if(MSVC)
    target_compile_options(step_manifold PRIVATE /bigobj /fp:precise)
endif()
target_link_libraries(OCCTWrapper step_manifold)
target_sources(OCCTWrapper PRIVATE StepFacetedFusion.cpp)

if (WIN32)
    set(SLIC3R_DLL_NAME "OCCTWrapper")
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../platform/msw/Dll.rc.in ${CMAKE_CURRENT_BINARY_DIR}/OCCTWrapper.rc @ONLY)
    target_sources(OCCTWrapper PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/OCCTWrapper.rc)
endif ()

set_target_properties(OCCTWrapper
    PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src"
    PREFIX ""
)

include(GenerateExportHeader)

generate_export_header(OCCTWrapper)

find_package(OpenCASCADE REQUIRED)
if (OpenCASCADE_VERSION VERSION_LESS 7.6.1)
    message(FATAL_ERROR "OpenCASCADE v7 >= v7.6.1 must be used")
elseif (OpenCASCADE_VERSION VERSION_GREATER_EQUAL 8.0.0)
    message(FATAL_ERROR "OpenCASCADE v7 >= v7.6.1 must be used")
endif ()

if (OpenCASCADE_VERSION VERSION_LESS 7.8.0)
    message(STATUS "OpenCASCADE_VERSION version < 7.8.0")
    set(OCCT_LIBS
        TKXDESTEP
        TKSTEP
        TKSTEP209
        TKSTEPAttr
        TKSTEPBase
        TKXCAF
        TKXSBase
        TKVCAF
        TKCAF
        TKLCAF
        TKCDF
        TKV3d
        TKService
        TKMesh
        TKBO
        TKBool
        TKPrim
        TKHLR
        TKShHealing
        TKTopAlgo
        TKGeomAlgo
        TKBRep
        TKGeomBase
        TKG3d
        TKG2d
        TKMath
        TKernel
    )
else()
    message(STATUS "OpenCASCADE_VERSION version >= 7.8.0")
    set(OCCT_LIBS
            TKXCAF
            TKXSBase
            TKVCAF
            TKCAF
            TKLCAF
            TKCDF
            TKV3d
            TKService
            TKMesh
            TKBO
            TKBool
            TKPrim
            TKHLR
            TKShHealing
            TKTopAlgo
            TKGeomAlgo
            TKBRep
            TKGeomBase
            TKG3d
            TKG2d
            TKMath
            TKernel
            TKDESTEP
            TKXSDRAWSTEP
    )
endif()

message(STATUS "OpenCASCADE_VERSION: '${OpenCASCADE_VERSION}'")

message(STATUS "OCCT_LIBS: '${OCCT_LIBS}'")
slic3r_remap_configs("${OCCT_LIBS}" RelWithDebInfo Release)

target_include_directories(OCCTWrapper PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_include_directories(OCCTWrapper PUBLIC ${OpenCASCADE_INCLUDE_DIR})
target_link_libraries(OCCTWrapper ${OCCT_LIBS})
target_link_libraries(OCCTWrapper libslic3r admesh clipper TBB::tbb)
target_link_libraries(OCCTWrapper Boost::filesystem ${CMAKE_DL_LIBS})


include(GNUInstallDirs)

install(TARGETS OCCTWrapper DESTINATION "${CMAKE_INSTALL_LIBDIR}/superslicer")
if(SLIC3R_BUILD_TESTS)
    find_package(Catch2 2.9 REQUIRED)
    add_executable(step_toolpaths_tests test_step_toolpaths.cpp StepToolpaths.cpp StepFacetedFusion.cpp StepLegacyStack.cpp StepLayerJoin.cpp)
    target_compile_definitions(step_toolpaths_tests PRIVATE OCCTWRAPPER_STATIC_DEFINE NOMINMAX
        "SLIC3R_STEP_TOOLPATH_TEST_DATA=\"${CMAKE_CURRENT_SOURCE_DIR}/test_data\"")
    target_include_directories(step_toolpaths_tests PRIVATE ${CMAKE_CURRENT_BINARY_DIR} ${OpenCASCADE_INCLUDE_DIR})
    target_include_directories(step_toolpaths_tests PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../eigen")
    target_link_libraries(step_toolpaths_tests PRIVATE clipper step_manifold Catch2::Catch2 ${OCCT_LIBS} TBB::tbb Boost::filesystem)
    if(WIN32)
        target_link_libraries(step_toolpaths_tests PRIVATE ws2_32)
    endif()
    add_test(NAME step_toolpaths_tests COMMAND step_toolpaths_tests)
endif()

# Opt-in integration test: slice the supplied 3MF, export with the real DLL,
# then verify the published file using FreeCAD's Python runtime.
set(SLIC3R_STEP_FREECAD_PYTHON "" CACHE FILEPATH "FreeCAD Python for STEP integration tests")
if(SLIC3R_BUILD_TESTS AND SLIC3R_STEP_FREECAD_PYTHON)
    set(fixture "${CMAKE_SOURCE_DIR}/../tests/Forme-Box.3mf")
    if(NOT EXISTS "${fixture}")
        message(FATAL_ERROR "Missing Forme-Box.3mf fixture")
    endif()
    add_executable(step_forme_box test_forme_box.cpp)
    target_link_libraries(step_forme_box PRIVATE libslic3r)
    if(APPLE)
        target_link_libraries(step_forme_box PRIVATE OCCTWrapper)
    endif()
    target_compile_definitions(step_forme_box PRIVATE SLIC3R_ENABLE_FORMAT_STEP NOMINMAX)
    set_target_properties(step_forme_box PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/src")
    # Permit testing a new module while the standard Windows Release DLL is in use.
    if(WIN32 AND SLIC3R_STEP_TEST_OUTPUT_DIR)
        set_target_properties(OCCTWrapper step_forme_box PROPERTIES
            RUNTIME_OUTPUT_DIRECTORY_RELEASE "${SLIC3R_STEP_TEST_OUTPUT_DIR}"
            LIBRARY_OUTPUT_DIRECTORY_RELEASE "${SLIC3R_STEP_TEST_OUTPUT_DIR}")
    endif()
    add_dependencies(step_forme_box OCCTWrapper)
    set(exported "${CMAKE_BINARY_DIR}/step-validation/Forme-Box.step")
    add_test(NAME step_forme_box_export COMMAND step_forme_box "${fixture}" "${exported}")
    set_tests_properties(step_forme_box_export PROPERTIES FIXTURES_SETUP forme_box TIMEOUT 300)
    add_test(NAME step_forme_box_read COMMAND "${SLIC3R_STEP_FREECAD_PYTHON}"
             "${CMAKE_CURRENT_SOURCE_DIR}/verify_forme_box.py" "${exported}")
    set_tests_properties(step_forme_box_read PROPERTIES FIXTURES_REQUIRED forme_box TIMEOUT 900)
    foreach(mode IN ITEMS rect-layer rect-object)
        set(rect_file "${CMAKE_BINARY_DIR}/step-validation/Forme-Box-${mode}.step")
        add_test(NAME step_forme_box_${mode} COMMAND step_forme_box "${fixture}" "${rect_file}" ${mode})
        set_tests_properties(step_forme_box_${mode} PROPERTIES FIXTURES_SETUP ${mode} TIMEOUT 300)
    endforeach()
    add_test(NAME step_rectangular_read COMMAND "${SLIC3R_STEP_FREECAD_PYTHON}"
             "${CMAKE_CURRENT_SOURCE_DIR}/verify_rectangular_forme_box.py"
             "${CMAKE_BINARY_DIR}/step-validation/Forme-Box-rect-object.step"
             "${CMAKE_BINARY_DIR}/step-validation/Forme-Box-rect-layer.step")
    set_tests_properties(step_rectangular_read PROPERTIES FIXTURES_REQUIRED "rect-object;rect-layer" TIMEOUT 900)
    # Three cubes saved from the GUI: on one of them, two vertices of a
    # slanted wall fell on neighbouring points of the 10 nm grid, and the
    # edge between them crossed the face.
    set(plate "${CMAKE_SOURCE_DIR}/../tests/plateau-trois-cubes.3mf")
    set(plate_file "${CMAKE_BINARY_DIR}/step-validation/plateau-trois-cubes-rect-object.step")
    add_test(NAME step_three_cubes_rect_object COMMAND step_forme_box "${plate}" "${plate_file}" rect-object any)
    set_tests_properties(step_three_cubes_rect_object PROPERTIES FIXTURES_SETUP three-cubes TIMEOUT 300)
    add_test(NAME step_three_cubes_read COMMAND "${SLIC3R_STEP_FREECAD_PYTHON}"
             "${CMAKE_CURRENT_SOURCE_DIR}/verify_valid_solids.py" "${plate_file}" 3)
    set_tests_properties(step_three_cubes_read PROPERTIES FIXTURES_REQUIRED three-cubes TIMEOUT 900)
endif()
