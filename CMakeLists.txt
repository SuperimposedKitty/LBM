cmake_minimum_required(VERSION 3.16)

project(lbm_d2q9_cpp LANGUAGES CXX)

if(MSVC)
    # Embed compile debug records to avoid mspdbsrv/PDB conflicts; link PDBs remain in bin/.
    string(REPLACE "/Zi" "/Z7" CMAKE_CXX_FLAGS_RELWITHDEBINFO
           "${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")
endif()

get_property(LBM_MULTI_CONFIG GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT LBM_MULTI_CONFIG AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()
if(LBM_MULTI_CONFIG)
    set(CMAKE_CONFIGURATION_TYPES RelWithDebInfo Release Debug MinSizeRel CACHE STRING "" FORCE)
endif()

function(configure_lbm_output_directories)
    if(LBM_MULTI_CONFIG)
        foreach(config ${CMAKE_CONFIGURATION_TYPES})
            string(TOUPPER "${config}" config_upper)
            set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${config_upper}
                "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
            set(CMAKE_LIBRARY_OUTPUT_DIRECTORY_${config_upper}
                "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
            set(CMAKE_PDB_OUTPUT_DIRECTORY_${config_upper}
                "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
            set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_${config_upper}
                "${PROJECT_SOURCE_DIR}/lib" PARENT_SCOPE)
        endforeach()
    else()
        set(CMAKE_RUNTIME_OUTPUT_DIRECTORY
            "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
        set(CMAKE_LIBRARY_OUTPUT_DIRECTORY
            "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
        set(CMAKE_PDB_OUTPUT_DIRECTORY
            "${PROJECT_SOURCE_DIR}/bin" PARENT_SCOPE)
        set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY
            "${PROJECT_SOURCE_DIR}/lib" PARENT_SCOPE)
    endif()
endfunction()

configure_lbm_output_directories()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(lbm
    src/parallel.cpp
    src/foam_case.cpp
    src/triangle_surface.cpp
    src/voxel_mesh.cpp
    src/les.cpp
    src/channel.cpp
    src/pressure_probes.cpp
    src/openfoam.cpp
    src/collision.cpp
    src/collision3d.cpp
    src/color_gradient.cpp
    src/geometry_mask.cpp
    src/geometry_mask3d.cpp
    src/solver.cpp
    src/solver3d.cpp
    src/two_phase_solver.cpp
    src/two_phase_solver3d.cpp
)

target_include_directories(lbm
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

option(LBM_ENABLE_AVX2 "Build the runtime-dispatched x86-64 AVX2 collision kernel" ON)
if(LBM_ENABLE_AVX2 AND ((MSVC AND MSVC_CXX_ARCHITECTURE_ID STREQUAL "x64") OR
   (NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND
    CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$" AND NOT CMAKE_OSX_ARCHITECTURES)))
    # 仅向量内核使用扩展指令，探测 CPU 和标量回退的代码仍按通用指令集编译。
    target_sources(lbm PRIVATE src/collision_avx2.cpp)
    target_compile_definitions(lbm PRIVATE LBM_AVX2)
    if(MSVC)
        set_source_files_properties(src/collision_avx2.cpp PROPERTIES COMPILE_OPTIONS "/arch:AVX2;/fp:precise")
    else()
        set_source_files_properties(src/collision_avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2;-ffp-contract=off")
    endif()
endif()

option(LBM_ENABLE_OPENMP "Enable CPU parallel kernels when OpenMP is available" ON)
if(LBM_ENABLE_OPENMP)
    find_package(OpenMP QUIET COMPONENTS CXX)
    if(OpenMP_CXX_FOUND)
        target_link_libraries(lbm PRIVATE OpenMP::OpenMP_CXX)
        target_compile_definitions(lbm PRIVATE LBM_OPENMP)
    else()
        message(STATUS "OpenMP not found: building serial LBM")
    endif()
endif()

target_compile_definitions(lbm
    PUBLIC
        LBM_RESULT_DIR="${CMAKE_CURRENT_SOURCE_DIR}/result"
        LBM_GEOMETRY_DIR="${CMAKE_CURRENT_SOURCE_DIR}/geometry"
)

function(configure_lbm_target target_name)
    if(MSVC)
        target_compile_options(${target_name} PRIVATE /FS /utf-8)
    endif()

    if(LBM_MULTI_CONFIG)
        foreach(config ${CMAKE_CONFIGURATION_TYPES})
            string(TOUPPER "${config}" config_upper)
            set_target_properties(${target_name}
                PROPERTIES
                    RUNTIME_OUTPUT_DIRECTORY_${config_upper} "${PROJECT_SOURCE_DIR}/bin"
                    LIBRARY_OUTPUT_DIRECTORY_${config_upper} "${PROJECT_SOURCE_DIR}/bin"
                    PDB_OUTPUT_DIRECTORY_${config_upper} "${PROJECT_SOURCE_DIR}/bin"
                    COMPILE_PDB_OUTPUT_DIRECTORY_${config_upper} "${PROJECT_SOURCE_DIR}/bin"
                    COMPILE_PDB_NAME_${config_upper} "${target_name}_compile"
                    ARCHIVE_OUTPUT_DIRECTORY_${config_upper} "${PROJECT_SOURCE_DIR}/lib"
            )
        endforeach()
    else()
        set_target_properties(${target_name}
            PROPERTIES
                RUNTIME_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin"
                LIBRARY_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin"
                PDB_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin"
                COMPILE_PDB_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin"
                COMPILE_PDB_NAME "${target_name}_compile"
                ARCHIVE_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/lib"
        )
    endif()

    if(MSVC)
        get_target_property(target_type ${target_name} TYPE)
        if(target_type STREQUAL "STATIC_LIBRARY")
            add_custom_command(TARGET ${target_name}
                POST_BUILD
                COMMAND "${CMAKE_COMMAND}"
                    -Dsrc="$<TARGET_FILE_DIR:${target_name}>/${target_name}.pdb"
                    -Ddst="${PROJECT_SOURCE_DIR}/bin/${target_name}.pdb"
                    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/move_if_exists.cmake"
            )
        endif()
    endif()
endfunction()

if(MSVC)
    target_compile_options(lbm PRIVATE /W4 /permissive-)
else()
    target_compile_options(lbm PRIVATE -Wall -Wextra -Wpedantic)
endif()

configure_lbm_target(lbm)

add_executable(lbm_periodic examples/periodic_shear.cpp)
target_link_libraries(lbm_periodic PRIVATE lbm)
configure_lbm_target(lbm_periodic)

add_executable(lbm_cavity examples/lid_driven_cavity.cpp)
target_link_libraries(lbm_cavity PRIVATE lbm)
configure_lbm_target(lbm_cavity)

add_executable(lbm_capillary examples/capillary_displacement.cpp)
target_link_libraries(lbm_capillary PRIVATE lbm)
configure_lbm_target(lbm_capillary)

add_executable(lbm_droplet examples/droplet_impact.cpp)
target_link_libraries(lbm_droplet PRIVATE lbm)
configure_lbm_target(lbm_droplet)

add_executable(lbm_geometry_flow examples/geometry_flow.cpp)
target_link_libraries(lbm_geometry_flow PRIVATE lbm)
configure_lbm_target(lbm_geometry_flow)

add_executable(lbm_geometry_displacement examples/geometry_displacement.cpp)
target_link_libraries(lbm_geometry_displacement PRIVATE lbm)
configure_lbm_target(lbm_geometry_displacement)

add_executable(lbm_d3_cavity examples/d3_lid_driven_cavity.cpp)
target_link_libraries(lbm_d3_cavity PRIVATE lbm)
configure_lbm_target(lbm_d3_cavity)

add_executable(lbm_d3_geometry_flow examples/d3_geometry_flow.cpp)
target_link_libraries(lbm_d3_geometry_flow PRIVATE lbm)
configure_lbm_target(lbm_d3_geometry_flow)

add_executable(lbm_d3_geometry_displacement examples/d3_geometry_displacement.cpp)
target_link_libraries(lbm_d3_geometry_displacement PRIVATE lbm)
configure_lbm_target(lbm_d3_geometry_displacement)

add_executable(lbm_d3_droplet examples/d3_droplet_impact.cpp)
target_link_libraries(lbm_d3_droplet PRIVATE lbm)
configure_lbm_target(lbm_d3_droplet)

include(CTest)
add_executable(lbm_benchmark examples/benchmark.cpp)
target_link_libraries(lbm_benchmark PRIVATE lbm)
if(WIN32)
    target_link_libraries(lbm_benchmark PRIVATE psapi)
endif()
configure_lbm_target(lbm_benchmark)
add_executable(lbm_cylinder_validation examples/cylinder_validation.cpp)
target_link_libraries(lbm_cylinder_validation PRIVATE lbm)
configure_lbm_target(lbm_cylinder_validation)
add_executable(lbm_les_validation examples/les_validation.cpp)
target_link_libraries(lbm_les_validation PRIVATE lbm)
configure_lbm_target(lbm_les_validation)
foreach(tool lbm_blockMesh lbm_setFields lbm_solver lbm_refineCase lbm_surfaceCheck lbm_voxelMesh lbm_checkMesh)
    add_executable(${tool} examples/foam_case_main.cpp)
    target_link_libraries(${tool} PRIVATE lbm)
    target_compile_definitions(${tool} PRIVATE LBM_CASE_TOOL="${tool}")
    configure_lbm_target(${tool})
endforeach()
if(BUILD_TESTING)
    add_executable(lbm_parallel_tests tests/parallel.cpp)
    target_link_libraries(lbm_parallel_tests PRIVATE lbm)
    configure_lbm_target(lbm_parallel_tests)
    add_test(NAME lbm_parallel COMMAND $<TARGET_FILE:lbm_parallel_tests>)

    add_executable(lbm_channel_tests tests/channel.cpp)
    target_link_libraries(lbm_channel_tests PRIVATE lbm)
    target_include_directories(lbm_channel_tests PRIVATE src)
    target_compile_definitions(lbm_channel_tests PRIVATE LBM_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
    configure_lbm_target(lbm_channel_tests)
    add_test(NAME lbm_channel COMMAND $<TARGET_FILE:lbm_channel_tests>)

    add_executable(lbm_les_tests tests/les.cpp)
    target_link_libraries(lbm_les_tests PRIVATE lbm)
    configure_lbm_target(lbm_les_tests)
    add_test(NAME lbm_les COMMAND $<TARGET_FILE:lbm_les_tests>)

    add_executable(lbm_surface_tests tests/surface.cpp)
    target_link_libraries(lbm_surface_tests PRIVATE lbm)
    target_include_directories(lbm_surface_tests PRIVATE src)
    target_compile_definitions(lbm_surface_tests PRIVATE LBM_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
    configure_lbm_target(lbm_surface_tests)
    add_test(NAME lbm_surface COMMAND $<TARGET_FILE:lbm_surface_tests>)

    add_executable(lbm_inlet_boundary_tests tests/inlet_boundary.cpp)
    target_link_libraries(lbm_inlet_boundary_tests PRIVATE lbm)
    configure_lbm_target(lbm_inlet_boundary_tests)
    add_test(NAME lbm_inlet_boundary COMMAND $<TARGET_FILE:lbm_inlet_boundary_tests>)
    add_executable(lbm_pressure_probe_tests tests/pressure_probes.cpp)
    target_link_libraries(lbm_pressure_probe_tests PRIVATE lbm)
    configure_lbm_target(lbm_pressure_probe_tests)
    add_test(NAME lbm_pressure_probes COMMAND $<TARGET_FILE:lbm_pressure_probe_tests>)
    add_executable(lbm_convergence_tests tests/convergence.cpp)
    target_link_libraries(lbm_convergence_tests PRIVATE lbm)
    configure_lbm_target(lbm_convergence_tests)
    add_test(NAME lbm_convergence COMMAND $<TARGET_FILE:lbm_convergence_tests>)
    add_executable(lbm_precision_input_tests tests/precision_input.cpp)
    target_link_libraries(lbm_precision_input_tests PRIVATE lbm)
    target_compile_definitions(lbm_precision_input_tests PRIVATE LBM_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
    configure_lbm_target(lbm_precision_input_tests)
    add_test(NAME lbm_precision_input COMMAND $<TARGET_FILE:lbm_precision_input_tests>)
    add_executable(lbm_accuracy_tests tests/accuracy.cpp)
    target_link_libraries(lbm_accuracy_tests PRIVATE lbm)
    configure_lbm_target(lbm_accuracy_tests)
    add_test(NAME lbm_accuracy COMMAND $<TARGET_FILE:lbm_accuracy_tests>)
    add_test(NAME lbm_reference COMMAND $<TARGET_FILE:lbm_accuracy_tests> --reference)
    set_tests_properties(lbm_reference PROPERTIES LABELS "reference" TIMEOUT 600)
    add_executable(lbm_case_tests tests/foam_case_input.cpp)
    target_link_libraries(lbm_case_tests PRIVATE lbm)
    target_compile_definitions(lbm_case_tests PRIVATE LBM_CASES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/cases")
    configure_lbm_target(lbm_case_tests)
    add_test(NAME lbm_case_input COMMAND $<TARGET_FILE:lbm_case_tests>)
    add_executable(lbm_openfoam_tests tests/openfoam_output.cpp)
    target_link_libraries(lbm_openfoam_tests PRIVATE lbm)
    configure_lbm_target(lbm_openfoam_tests)
    add_test(NAME lbm_openfoam COMMAND $<TARGET_FILE:lbm_openfoam_tests>)
    add_executable(lbm_numerics_tests tests/lbm_numerics.cpp)
    target_link_libraries(lbm_numerics_tests PRIVATE lbm)
    configure_lbm_target(lbm_numerics_tests)
    add_test(NAME lbm_numerics COMMAND $<TARGET_FILE:lbm_numerics_tests>)

    add_executable(lbm_3d_numerics_tests tests/lbm_3d_numerics.cpp)
    target_link_libraries(lbm_3d_numerics_tests PRIVATE lbm)
    configure_lbm_target(lbm_3d_numerics_tests)
    add_test(NAME lbm_3d_numerics COMMAND $<TARGET_FILE:lbm_3d_numerics_tests>)

    add_executable(lbm_two_phase_tests tests/two_phase.cpp)
    target_link_libraries(lbm_two_phase_tests PRIVATE lbm)
    target_include_directories(lbm_two_phase_tests PRIVATE src)
    configure_lbm_target(lbm_two_phase_tests)
    add_test(NAME lbm_two_phase COMMAND $<TARGET_FILE:lbm_two_phase_tests>)

    add_executable(lbm_color_gradient_tests tests/color_gradient.cpp)
    target_link_libraries(lbm_color_gradient_tests PRIVATE lbm)
    target_include_directories(lbm_color_gradient_tests PRIVATE src)
    configure_lbm_target(lbm_color_gradient_tests)
    add_test(NAME lbm_color_gradient COMMAND $<TARGET_FILE:lbm_color_gradient_tests>)
endif()
