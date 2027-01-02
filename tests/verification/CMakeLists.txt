# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

find_package(GTest 1.17 REQUIRED CONFIG)
find_program(NTS_PYTHON_EXECUTABLE python3 REQUIRED)

add_executable(nts_verification_tests
    ${PROJECT_SOURCE_DIR}/tests/unit/main.cpp
    ${PROJECT_SOURCE_DIR}/tests/unit/io/library_fixture.cpp
    ${PROJECT_SOURCE_DIR}/tests/unit/io/problem_fixture.cpp
    ${PROJECT_SOURCE_DIR}/tests/unit/solve/core_fixture.cpp
    cross_section_interpolation_test.cpp
    rodded_mixing_test.cpp
    bare_homogeneous_test.cpp
    critical_boron_test.cpp
    cmfd_properties_test.cpp
    coolant_channel_test.cpp
    channel_transient_test.cpp
    fuel_rod_test.cpp
    fuel_rod_transient_test.cpp
    decay_heat_test.cpp
    nodal_slab_test.cpp
    iaea_test.cpp
    adjoint_test.cpp
    fundamental_mode_test.cpp
    nodal_update_bracket_test.cpp
    coupled_steady_state_test.cpp
    coupled_transient_test.cpp
    xenon_equilibrium_test.cpp
    xenon_transient_test.cpp
    library_albedo_test.cpp
    infinite_medium_kinetics_test.cpp
    nodal_kinetics_test.cpp
    neighbour_correction_test.cpp
    point_kinetics_test.cpp
    primary_loop_test.cpp
    secondary_side_test.cpp
    full_pressurizer_test.cpp
    rocom_test.cpp
    lmw_test.cpp
    rod_cusping_test.cpp
)
target_include_directories(nts_verification_tests PRIVATE "${PROJECT_SOURCE_DIR}/tests/unit/io")
target_include_directories(nts_verification_tests PRIVATE "${PROJECT_SOURCE_DIR}/tests/unit/solve")
target_compile_definitions(nts_verification_tests PRIVATE
    NTS_BARE_HOMOGENEOUS_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/bare_homogeneous_reference.csv"
    NTS_NODAL_SLAB_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/nodal_slab_reference.csv"
    NTS_COOLANT_CHANNEL_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/coolant_channel_reference.csv"
    NTS_FUEL_ROD_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/fuel_rod_reference.csv"
    NTS_FUEL_ROD_TRANSIENT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/fuel_rod_transient_reference.csv"
    NTS_DECAY_HEAT_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/decay_heat_reference.csv"
    NTS_IAEA_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/iaea_reference.csv"
    NTS_IAEA_REGION_MAP="${PROJECT_SOURCE_DIR}/tests/verification/iaea_region_map.csv"
    NTS_FUNDAMENTAL_MODE_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/fundamental_mode_reference.csv"
    NTS_CRITICAL_BORON_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/critical_boron_reference.csv"
    NTS_XENON_EQUILIBRIUM_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/xenon_equilibrium_reference.csv"
    NTS_POISON_STEP_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/poison_step_reference.csv"
    NTS_SLAB_KINETICS_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/slab_kinetics_reference.csv"
    NTS_INFINITE_MEDIUM_KINETICS_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/infinite_medium_kinetics_reference.csv"
    NTS_PRIMARY_LOOP_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/primary_loop_reference.csv"
    NTS_LOW_FLOW_LOOP_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/low_flow_loop_reference.csv"
    NTS_THREE_NODE_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/three_node_reference.csv"
    NTS_SECONDARY_SIDE_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/secondary_side_reference.csv"
    NTS_FULL_PRESSURIZER_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/full_pressurizer_reference.csv"
    NTS_ROCOM_REFERENCE="${PROJECT_SOURCE_DIR}/tests/verification/rocom_reference.csv"
    NTS_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    NTS_PYTHON_EXECUTABLE="${NTS_PYTHON_EXECUTABLE}"
    NTS_SECOND_CORE_LIBRARY="${PROJECT_SOURCE_DIR}/external/BEAVRS_minimal/second_core_library.hdf5"
    NTS_TEST_THREADS=${NTS_TEST_THREADS})
target_link_libraries(nts_verification_tests
    PRIVATE nts_core GTest::gtest nts_warnings hdf5::hdf5_cpp hdf5::hdf5)

# The NESTLE test took 1258 s under load in release, close to the default 1500 s ctest timeout;
# the explicit 3600 s gives headroom for the discovered tests of this executable. The suites
# that solve a core solve it on NTS_TEST_THREADS threads.
# Physics tests (plan §9, 2026-12-07): order of convergence, benchmark agreement, physical
# limits, independence of the iteration and the second-core symmetry. The rest are code tests.
nts_discover_tests(nts_verification_tests
    PHYSICS ${NTS_TEST_THREADS}
            "BareHomogeneous.*:FundamentalMode.*:IaeaTwoDimensional.HybridMatchesMediumTwoNodalSolution/*:IaeaTwoDimensional.FlatLeakageDifferenceFromQuadraticIsReported/*:IaeaThreeDimensional.*:CoupledSteadyStateVerification.ZeroPowerLimit:CoupledSteadyStateVerification.ConsistencyAtPower:CoupledSteadyStateVerification.StateIndependentOfIterationHybrid:CoupledSteadyStateVerification.StateIndependentOfIterationFiniteDifference:CoupledSteadyStateVerification.SecondCoreMirrorSymmetry:XenonEquilibriumVerification.*:XenonEquilibriumCore.ConsistencyWithFeedbackOff:XenonEquilibriumCore.ConsistencyWithFeedbackOn:CoupledTransient.WithAPressurizerTheSteadyStateStaysVerificationCore:CoupledTransient.WithAPressurizerTheSteadyStateStaysSecondCore:CoupledTransient.WithAPressurizerEveryStepBalancesSecondCore:CoupledTransient.WithSectorsAndMetalTheSteadyStateStaysVerificationCore:CoupledTransient.WithSectorsAndMetalTheSteadyStateStaysSecondCore:CoupledTransient.WithSectorsAndMetalEveryStepBalancesSecondCore:CoupledTransient.WithSectorsAndMetalTheLoopOfATrippedPumpTurnsRound:CoupledTransient.AHeldPowerReachesTheEquilibriumOfTheNewPower:CoupledTransient.AHeldPowerIsSecondOrderInTheStep:CoupledTransient.AFreeCoreWithTheBoronOfAHeldOneFollowsItsPower:InfiniteMediumTransient.*:Transient.NullTransientHoldsTheSteadyState:NodalKinetics.*:PointKinetics.FollowsTheAmplitudeOfAMovingCore:CoupledTransient.TheSteadyStateStaysVerificationCore:CoupledTransient.TheSteadyStateStaysSecondCore:CoupledTransient.TheStepIsOfFirstOrder*:CoupledTransient.EveryStepBalancesItsEnergySecondCore:CoupledTransient.WithAPlantTheSteadyState*:CoupledTransient.WithAPlantTheStepIsOfFirstOrder*:CoupledTransient.WithAPlantEveryStepBalancesSecondCore:CoupledTransient.WithAPlantTheLoopOfATrippedPumpTurnsRound:PrimaryLoop.NaturalCirculation*:CoupledTransient.TheParcsSequenceApproachesTheConvergedOne:CoupledTransient.AScramLeavesTheDecayHeat:DynamicReactivity.*:LmwBenchmark.*"
    THREADS ${NTS_THREAD_SWEEP_THREADS} "*ThreadCount*"
            ${NTS_TEST_THREADS}
            "CoupledTransient.*:LibraryAlbedo.*:CmfdProperties.*:IaeaTwoDimensional.*:NodalSlab.*:CoupledSteadyStateVerification.ReflectorStatesAndInitialShapes:CriticalBoronHeterogeneous.*:CriticalBoronFeedback.*:XenonEquilibriumCore.*"
    PROPERTIES TIMEOUT 3600)
