// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The nodal library in memory, read and validated under the library contract
// (docs/contracts/nodal_library.md, format version 1 or 2).

#include "nts/common/diagnostic.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace nts {

// The state-axis vocabulary of contract §3.1, in its dimension order.
enum class StateAxis : std::uint8_t {
    fuel_temperature,
    moderator_density,
    moderator_temperature,
    boron
};
inline constexpr std::size_t state_axis_count = 4;

[[nodiscard]] std::string_view state_axis_name(StateAxis axis);
[[nodiscard]] std::string_view state_axis_units(StateAxis axis);

// The quantities of contract §3.3; the enumerator is the index into quantity_specs().
enum class Quantity : std::uint8_t {
    d1,
    d2,
    sigma_a1,
    sigma_a2,
    sigma_s12,
    sigma_s21,
    nu_sigma_f1,
    nu_sigma_f2,
    kappa_sigma_f1,
    kappa_sigma_f2,
    inv_v1,
    inv_v2,
    beta,
    lambda,
    sigma_f1,
    sigma_f2,
    discontinuity_factor,
    beta_effective,
    corner_discontinuity_factor,
    form_function,
    detector_cross_section,
    detector_form_function,
    sigma_a_Xe135,
    sigma_a_Sm149,
    fission_yield,
    decay_heat_fraction,
    albedo,
    discontinuity_matrix,
    leakage_coefficient,
    flux_slope_coefficient
};
inline constexpr std::size_t quantity_count = 30;
inline constexpr std::size_t delayed_group_count = 8;
inline constexpr std::size_t face_count = 6;
inline constexpr std::size_t energy_group_count = 2;
// The cross sections the neighbour correction changes (TM Eq. (7.6)), in the order of the library's
// coefficients: Σ_a1, Σ_a2, Σ_12, νΣ_f1, νΣ_f2.
inline constexpr std::size_t corrected_count = 5;

// The entry rules of contract §3.3. Every value must also be finite.
enum class EntryRule : std::uint8_t {
    positive,         // x > 0
    non_negative,     // x >= 0
    delayed_fraction, // every component >= 0, their sum < 1
    decay_constant,   // every component >= 0, and > 0 where the entry's beta or beta_effective
                      // component is > 0
    finite,           // any sign
    factor_matrix     // per face [g][g']: the diagonal > 0, [fast][thermal] = 0, and any
                      // [thermal][fast]
};

// How the extra dimensions of a quantity's tables are known (contract §3.3).
enum class ExtraShape : std::uint8_t {
    fixed,     // the spec's components, e.g. [8] for beta
    pin_grid,  // [P, P, 2] with P read from the value dataset (form_function)
    decay_heat // [G] with G the length of /decay_heat/decay_constant
};

struct QuantitySpec {
    Quantity quantity;
    std::string_view name;  // HDF5 group name
    std::string_view units; // the one accepted `units` attribute
    std::size_t components; // per entry when the spec fixes it (1 for scalars); 0 otherwise
    bool required;
    EntryRule rule;
    std::int64_t min_format_version; // 1, or 2 for the quantities added by version 2
    ExtraShape extra;
};

[[nodiscard]] std::span<const QuantitySpec, quantity_count> quantity_specs();
[[nodiscard]] const QuantitySpec& quantity_spec(Quantity quantity);

struct AxisPoints {
    StateAxis axis;
    std::vector<double> points;
};

// Layout: ((composition * state_count + state) * components + component).
struct QuantityTable {
    std::vector<std::size_t> extra; // the dimensions after [composition, axes], e.g. [P, P, 2]
    std::size_t components = 1;     // the product of extra
    std::vector<double> value;
    std::vector<double> std_dev;
};

struct CompositionSet {
    std::string name;
    std::vector<AxisPoints> axes; // vocabulary order, only the axes present
    std::vector<std::string> composition_names;
    // Product of the axis lengths; a state index is row-major over the axes, last fastest.
    std::size_t state_count = 1;
    std::vector<std::uint8_t> valid; // [composition * state_count + state]
    std::array<std::optional<QuantityTable>, quantity_count> quantities; // nullopt: absent
    // e_g of TM Eq. (7.7), [class][group]: outward corner, other (contract §3.3).
    std::optional<std::array<std::array<double, energy_group_count>, 2>> reflector_face_factor;

    [[nodiscard]] std::size_t composition_count() const;
    [[nodiscard]] const QuantityTable* find(Quantity quantity) const;
};

// The /decay_heat group of contract §3.5 (format version 2).
struct DecayHeatGroups {
    std::vector<double> decay_constant; // s^-1, each finite and > 0; G = its length
    std::vector<double> amplitude;      // MeV s^-1
    std::vector<std::string> nuclide;
    std::string source;
};

// The /decay_chains group of contract §3.6 (format version 2): I-135, Xe-135, Pm-149.
struct DecayChains {
    std::array<double, 3> decay_constant; // s^-1, each finite and > 0
    std::string source;
};

struct NodalLibrary {
    std::filesystem::path file;
    std::int64_t format_version = 0;
    double group_boundary_ev = 0.0;
    std::string generator;
    std::string generator_commit;
    std::vector<CompositionSet> composition_sets; // sorted by name
    // Version 2 only; required when a composition set holds decay_heat_fraction.
    std::optional<DecayHeatGroups> decay_heat;
    // Version 2 only; required when a composition set holds fission_yield, sigma_a_Xe135 or
    // sigma_a_Sm149.
    std::optional<DecayChains> decay_chains;
};

// Reads the whole library and checks contract §4, items 1-6. All problems are returned
// together.
[[nodiscard]] std::expected<NodalLibrary, Diagnostics>
read_nodal_library(const std::filesystem::path& file);

// The entry text of contract §5, e.g. "composition 2 'reflector', fuel_temperature[1] = 900 K".
[[nodiscard]] std::string describe_entry(const CompositionSet& set, std::size_t composition,
                                         std::size_t state);

// The component names of contract §5: "delayed group 3", "face x-, group 1",
// "corner x-y-, group 1", "pin row 1, column 0, group 2", "group 1", "nuclide I-135",
// "decay-heat group 0", or "" otherwise. Energy groups are numbered from 1; delayed and
// decay-heat groups from 0. pins_per_side is the P of a form_function table (needed only for
// that quantity).
[[nodiscard]] std::string describe_component(Quantity quantity, std::size_t component,
                                             std::size_t pins_per_side = 0);

// True when the value of `quantity` in the entry breaks its rule in some component; false
// for an absent quantity.
[[nodiscard]] bool breaks_entry_rule(const CompositionSet& set, Quantity quantity,
                                     std::size_t composition, std::size_t state);

// Per quantity, the entries (any validity flag) whose value breaks the rule.
[[nodiscard]] std::array<std::size_t, quantity_count>
count_rule_violations(const CompositionSet& set);

// Contract §4, per composition in use: a diagnostic for each invalid entry of a listed
// composition (at most 20, then one giving the number not listed) and for an index outside
// the set. Empty when every listed composition is usable.
[[nodiscard]] Diagnostics check_compositions_usable(const NodalLibrary& library,
                                                    const CompositionSet& set,
                                                    std::span<const std::size_t> compositions);

} // namespace nts
