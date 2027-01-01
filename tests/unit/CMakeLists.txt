# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

find_package(GTest 1.17 REQUIRED CONFIG)

add_executable(nts_unit_tests
    main.cpp
    cmfd/cmfd_system_test.cpp
    common/diagnostic_test.cpp
    common/floating_point_test.cpp
    common/invariant_test.cpp
    common/parallel_test.cpp
    common/sha256_test.cpp
    common/units_test.cpp
    kinetics/axial_offset_test.cpp
    kinetics/knob_schedule_test.cpp
    kinetics/time_integration_test.cpp
    couple/couple_fixture.cpp
    couple/coupled_steady_state_test.cpp
    couple/critical_boron_test.cpp
    couple/field_exchange_test.cpp
    couple/stated_steady_state_test.cpp
    io/library_fixture.cpp
    io/nodal_library_test.cpp
    io/output_test.cpp
    io/problem_fixture.cpp
    io/problem_binding_test.cpp
    io/problem_document_test.cpp
    io/problem_geometry_test.cpp
    io/problem_plant_test.cpp
    io/problem_position_test.cpp
    io/problem_rods_test.cpp
    io/problem_state_test.cpp
    io/problem_test.cpp
    io/problem_thermal_hydraulics_test.cpp
    io/problem_transient_test.cpp
    nodal/interface_solve_test.cpp
    nodal/nodal_update_test.cpp
    nodal/node_response_test.cpp
    plant/full_pressurizer_test.cpp
    plant/homologous_curve_test.cpp
    plant/loop_network_test.cpp
    plant/loop_step_test.cpp
    plant/mixing_plane_test.cpp
    plant/loop_boron_test.cpp
    plant/plant_parts_test.cpp
    plant/pressurized_step_test.cpp
    plant/pressurizer_test.cpp
    plant/small_plant.cpp
    plant/steady_loop_test.cpp
    plant/steam_side_test.cpp
    solve/adjoint_test.cpp
    solve/bilu3d_test.cpp
    solve/core_fixture.cpp
    solve/eigenvalue_test.cpp
    solve/inner_solve_test.cpp
    solve/nodal_mesh_test.cpp
    solve/steady_state_test.cpp
    solve/thread_invariance_test.cpp
    th/boron_transport_test.cpp
    th/closures_test.cpp
    th/coolant_channel_test.cpp
    th/flow_distribution_test.cpp
    th/fuel_materials_test.cpp
    th/fuel_rod_test.cpp
    th/iapws_transport_test.cpp
    th/if97_test.cpp
    th/metal_wall_test.cpp
    th/water_properties_test.cpp
    xs/control_rods_test.cpp
    xs/cross_section_model_test.cpp
    xs/poisons_test.cpp
    xs/reflector_faces_test.cpp
)
target_link_libraries(nts_unit_tests
    PRIVATE nts_core GTest::gtest nts_warnings hdf5::hdf5_cpp hdf5::hdf5)
target_include_directories(nts_unit_tests PRIVATE
    "${PROJECT_SOURCE_DIR}/tests/unit/common" "${PROJECT_SOURCE_DIR}/tests/unit/solve")

# The thread-count sweeps; every other unit test runs serially.
nts_discover_tests(nts_unit_tests
    THREADS ${NTS_THREAD_SWEEP_THREADS} "ParallelTest.*:*ThreadCount*"
            ${NTS_TEST_THREADS} "CoupledSteadyStateTest.*:FieldExchangeTest.ZeroPower*")
