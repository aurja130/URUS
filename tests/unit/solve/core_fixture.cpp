// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "core_fixture.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace nts::test {
namespace {

// Joules per fission (200 MeV) and neutrons per fission (2.43) of the example data.
constexpr double joules_per_fission = 3.204e-11;
constexpr double neutrons_per_fission = 2.43;

} // namespace

BoundaryCondition boundary(BoundaryKind kind, std::array<double, energy_group_count> albedo) {
    BoundaryCondition condition;
    condition.kind = kind;
    switch (kind) {
    case BoundaryKind::reflective:
        condition.albedo.fill(reflective_albedo);
        break;
    case BoundaryKind::vacuum:
        condition.albedo.fill(vacuum_albedo);
        break;
    case BoundaryKind::zero_flux:
        condition.albedo.fill(zero_flux_albedo);
        break;
    case BoundaryKind::albedo:
        condition.albedo = albedo;
        break;
    case BoundaryKind::library:
        break;
    }
    return condition;
}

ReactorDescription make_reactor(std::vector<double> width_x_cm, std::vector<double> width_y_cm,
                                std::vector<double> width_z_cm,
                                const std::array<BoundaryCondition, face_count>& faces,
                                const BoundaryCondition& exterior,
                                const std::vector<std::size_t>& excluded) {
    NTS_ASSERT(!width_x_cm.empty() && !width_y_cm.empty() && !width_z_cm.empty(),
               "every axis needs at least one node");
    ReactorDescription reactor;
    reactor.width_x_cm = std::move(width_x_cm);
    reactor.width_y_cm = std::move(width_y_cm);
    reactor.width_z_cm = std::move(width_z_cm);
    const std::size_t count = reactor.position_count();
    reactor.composition_map.assign(count, 0);
    for (const std::size_t position : excluded) {
        NTS_ASSERT(position < count, "excluded position out of range");
        reactor.composition_map[position] = -1;
    }
    reactor.position_nodes.assign(count, -1);
    for (std::size_t position = 0; position < count; ++position) {
        if (reactor.composition_map[position] != -1) {
            reactor.position_nodes[position] =
                static_cast<std::int64_t>(reactor.node_positions.size());
            reactor.node_positions.push_back(position);
        }
    }
    reactor.bounding_faces = faces;
    reactor.exterior = exterior;
    return reactor;
}

std::vector<double> uniform_widths(double length_cm, std::size_t count) {
    NTS_ASSERT(count > 0, "a width list needs at least one entry");
    return std::vector<double>(count, length_cm / static_cast<double>(count));
}

NodeCrossSections make_cross_sections(double d1_cm, double d2_cm, double absorption1_per_cm,
                                      double absorption2_per_cm, double down_scatter_per_cm,
                                      double nu_fission1_per_cm, double nu_fission2_per_cm) {
    NodeCrossSections xs;
    xs.diffusion_cm = {d1_cm, d2_cm};
    xs.absorption_per_cm = {absorption1_per_cm, absorption2_per_cm};
    xs.down_scatter_per_cm = down_scatter_per_cm;
    xs.removal_per_cm = {absorption1_per_cm + down_scatter_per_cm, absorption2_per_cm};
    xs.nu_fission_per_cm = {nu_fission1_per_cm, nu_fission2_per_cm};
    xs.kappa_fission_j_per_cm = {joules_per_fission * nu_fission1_per_cm / neutrons_per_fission,
                                 joules_per_fission * nu_fission2_per_cm / neutrons_per_fission};
    xs.discontinuity_factor.fill(1.0);
    return xs;
}

NodeCrossSections example_fuel() {
    return make_cross_sections(1.4, 0.4, 0.010, 0.08, 0.017, 0.006, 0.11);
}

NodeCrossSections example_reflector() {
    return make_cross_sections(1.3, 0.3, 0.002, 0.02, 0.03, 0.0, 0.0);
}

SolverOptions verification_options() {
    SolverOptions options;
    options.kernel = KernelChoice::finite_difference;
    options.eigenvalue_tolerance = 1.0e-12;
    options.fission_source_l2_tolerance = 1.0e-11;
    options.fission_source_linf_tolerance = 1.0e-10;
    options.inner_reduction = 0.01;
    options.inner_iteration_limit = 5;
    options.outer_iteration_limit = 10000;
    return options;
}

HeterogeneousGrid make_heterogeneous_grid(std::string name, ReactorDescription reactor) {
    HeterogeneousGrid grid{.name = std::move(name), .reactor = std::move(reactor), .xs = {}};
    const std::size_t nx = grid.reactor.nx();
    for (std::size_t node = 0; node < grid.reactor.node_count(); ++node) {
        const std::size_t i = grid.reactor.node_positions[node] % nx;
        grid.xs.push_back(i + 1 == nx ? example_reflector() : example_fuel());
    }
    return grid;
}

std::vector<HeterogeneousGrid> heterogeneous_grids() {
    std::vector<HeterogeneousGrid> result;
    // Position 11 = (x 2, y 1, z 1) excluded: an edge notch.
    result.push_back(make_heterogeneous_grid(
        "zero_flux_exterior",
        make_reactor({4.0, 8.0, 12.0}, {10.0, 14.0}, {10.0, 14.0},
                     {boundary(BoundaryKind::reflective), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::albedo, {0.3, 0.6}),
                      boundary(BoundaryKind::vacuum), boundary(BoundaryKind::reflective)},
                     boundary(BoundaryKind::zero_flux), {11})));
    // Position 0 = (x 0, y 0, z 0) excluded: a corner.
    result.push_back(make_heterogeneous_grid(
        "vacuum_exterior",
        make_reactor({6.0, 3.0, 9.0}, {12.0, 5.0}, {7.0, 15.0},
                     {boundary(BoundaryKind::vacuum), boundary(BoundaryKind::albedo, {0.5, 0.2}),
                      boundary(BoundaryKind::reflective), boundary(BoundaryKind::zero_flux),
                      boundary(BoundaryKind::albedo, {0.1, 0.4}), boundary(BoundaryKind::vacuum)},
                     boundary(BoundaryKind::vacuum), {0})));
    // Position 4 = (x 1, y 1, z 0) excluded: a hole with exterior faces on four sides and above.
    result.push_back(make_heterogeneous_grid(
        "albedo_exterior",
        make_reactor({5.0, 10.0, 7.0}, {4.0, 9.0, 6.0}, {8.0, 16.0},
                     {boundary(BoundaryKind::zero_flux), boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.2, 0.7}), boundary(BoundaryKind::vacuum),
                      boundary(BoundaryKind::reflective),
                      boundary(BoundaryKind::albedo, {0.6, 0.3})},
                     boundary(BoundaryKind::albedo, {0.4, 0.7}), {4})));
    return result;
}

} // namespace nts::test
