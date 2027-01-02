# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

# The engine in layers, each a library that sees only the ones before it: common, thermal
# hydraulics, plant, and the rest (nts_core). tools/ci/module_borders.py checks the includes.
add_library(nts_common STATIC
    nts/common/build_info.cpp
    nts/common/diagnostic.cpp
    nts/common/floating_point.cpp
    nts/common/invariant.cpp
    nts/common/parallel.cpp
    nts/common/sha256.cpp
)
target_include_directories(nts_common PUBLIC "${PROJECT_SOURCE_DIR}/src")
target_include_directories(nts_common PRIVATE "${CMAKE_BINARY_DIR}/generated")
target_link_libraries(nts_common PRIVATE nts_warnings OpenMP::OpenMP_CXX)
add_dependencies(nts_common nts_build_info)

add_library(nts_th STATIC
    nts/th/boron_transport.cpp
    nts/th/closures.cpp
    nts/th/coolant_channel.cpp
    nts/th/flow_distribution.cpp
    nts/th/fuel_materials.cpp
    nts/th/fuel_rod.cpp
    nts/th/iapws_transport.cpp
    nts/th/if97.cpp
    nts/th/metal_wall.cpp
    nts/th/water_properties.cpp
)
target_link_libraries(nts_th PUBLIC nts_common PRIVATE nts_warnings)

add_library(nts_plant STATIC
    nts/plant/homologous_curve.cpp
    nts/plant/loop_boron.cpp
    nts/plant/loop_mesh.cpp
    nts/plant/loop_network.cpp
    nts/plant/loop_step.cpp
    nts/plant/mixing_plane.cpp
    nts/plant/plant_alone.cpp
    nts/plant/pressurized_step.cpp
    nts/plant/pressurizer.cpp
    nts/plant/network_equations.cpp
    nts/plant/steady_loop.cpp
    nts/plant/steam_side.cpp
)
target_link_libraries(nts_plant PUBLIC nts_th nts_common Eigen3::Eigen PRIVATE nts_warnings)
target_compile_definitions(nts_plant PUBLIC EIGEN_DONT_PARALLELIZE) # as nts_core, below

add_library(nts_core STATIC
    nts/cmfd/cmfd_system.cpp
    nts/couple/coupled_steady_state.cpp
    nts/couple/critical_boron.cpp
    nts/couple/decay_heat.cpp
    nts/couple/field_exchange.cpp
    nts/couple/coupled_step.cpp
    nts/couple/power_held.cpp
    nts/couple/plant_parts.cpp
    nts/couple/plant_run.cpp
    nts/couple/primary_loop.cpp
    nts/couple/stated_steady_state.cpp
    nts/io/hdf5_reading.cpp
    nts/io/nodal_library.cpp
    nts/io/output.cpp
    nts/io/problem.cpp
    nts/io/problem_plant.cpp
    nts/io/problem_thermal_hydraulics.cpp
    nts/io/problem_transient.cpp
    nts/io/progress.cpp
    nts/kinetics/knob_schedule.cpp
    nts/kinetics/reactivity.cpp
    nts/kinetics/time_integration.cpp
    nts/kinetics/transient.cpp
    nts/nodal/interface_solve.cpp
    nts/nodal/nodal_update.cpp
    nts/nodal/three_node.cpp
    nts/nodal/node_response.cpp
    nts/solve/adjoint.cpp
    nts/solve/neighbour_correction.cpp
    nts/solve/nodal_mesh.cpp
    nts/solve/bilu3d.cpp
    nts/solve/eigenvalue.cpp
    nts/solve/inner_solve.cpp
    nts/solve/steady_state.cpp
    nts/xs/control_rods.cpp
    nts/xs/cross_section_model.cpp
    nts/xs/poisons.cpp
    nts/xs/reflector_faces.cpp
)
target_link_libraries(nts_core PUBLIC nts_plant nts_th nts_common Eigen3::Eigen)
target_link_libraries(nts_core PRIVATE nts_warnings hdf5::hdf5_cpp hdf5::hdf5)
# Eigen never starts threads of its own; all parallel work goes through the execution layer.
target_compile_definitions(nts_core PUBLIC EIGEN_DONT_PARALLELIZE)
