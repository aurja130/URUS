// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

// IAEA two- and three-dimensional PWR benchmarks (milestone 1.6), ANL-7416 Supplement 2: the
// two-dimensional midplane problem ID.11-A2 and the three-dimensional problem ID.11-A1. The region
// map (tests/verification/iaea_region_map.csv) and the assembly powers (iaea_reference.csv) are
// transcribed from the document with page citations. The reactors are built in memory.
// Decision of 2026-11-28: the three-dimensional assertion uses the NESTLE NEM solution on the
// 5 cm x 5 cm x 10 cm mesh (Mosteller, LA-UR-97-871). VENTURE's mesh series is not asymptotic:
// NESTLE's refined NEM differs from the VENTURE extrapolated value by +4 pcm and up to 0.006 in
// power, so VENTURE is reported on the 10 cm mesh only.

#include "nts/common/parallel.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/solve/eigenvalue.hpp"
#include "nts/solve/steady_state.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <gtest/gtest.h>

#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include "core_fixture.hpp"

namespace nts::test {
namespace {

constexpr double thermal_power_w = 1.0e6;
// Both energy groups: the document's external albedo (ID.11-A2 p. 438) on every outer face that
// is not a symmetry plane, and on the faces toward excluded positions.
constexpr double external_albedo = 0.4692;
// Two-dimensional midplane problem: the axial buckling B² of ID.11-A2 p. 438, added as D_g B².
constexpr double axial_buckling_per_cm2 = 0.8e-4;
// Quarter core of ID.11-A1 Fig. 1: 9 locations per side; the 170 cm quarter core has 17 nodes
// of 10 cm per side at the reference mesh. Location 1 is 10 cm wide, the others 20 cm.
constexpr std::size_t location_side = 9;
constexpr std::size_t location_slots = location_side * location_side;
constexpr std::size_t quarter_core_nodes_10cm = 17;
constexpr double quarter_core_cm = 170.0;
// Fuel assemblies of the full core (ID.11-A1 Fig. 1 multiplicities).
constexpr std::size_t fuel_assembly_count = 177;
// Axial extent of the three-dimensional problem: the core spans 20 to 360 cm, with reflector
// below and above. Each layer is classified by its centre height.
constexpr double core_bottom_cm = 20.0;
constexpr double core_top_cm = 360.0;
// The partially inserted rod of location 18 occupies the core above z = 280 cm.
constexpr double partial_rod_tip_cm = 280.0;
// Location 18 (column 3, row 3) holds the partially inserted rod.
constexpr std::size_t partial_rod_column = 3;
constexpr std::size_t partial_rod_row = 3;

// Reference k_eff of the TM §19.1 script for the two-dimensional problem, quoted to six decimals
// (0.1 pcm).
constexpr double script_k_finite_difference = 1.029650;
constexpr double script_k_nem = 1.029609;
constexpr double script_k_anm = 1.029608;
constexpr double script_k_hybrid = 1.029608;
// ID.11-A2-3 (MEDIUM-2, h = 3 1/3 cm), printed p. 456.
constexpr double medium2_k = 1.029585;
// ID.11-A1-1 (VENTURE, extrapolated), Table 1, printed p. 285. Reported only: VENTURE's mesh
// series is not asymptotic.
constexpr double venture_k = 1.02903;
// Mosteller, LA-UR-97-871 (M&C 1997), Table I: NESTLE NEM k_eff on the 5 cm x 5 cm x 10 cm mesh.
constexpr double nestle_k = 1.02907;

constexpr double script_pcm_tolerance = 0.1;
constexpr double medium2_pcm_tolerance = 3.0;
constexpr double medium2_power_tolerance = 0.003;
constexpr double nestle_pcm_tolerance = 5.0;
constexpr double nestle_power_tolerance = 0.005;
// Diagonal symmetry of the two-dimensional powers: relative.
constexpr double symmetry_tolerance = 1.0e-8;

// Quarter-core location slot (row, column), both 1-based.
[[nodiscard]] constexpr std::size_t slot_of(std::size_t row, std::size_t column) {
    return ((row - 1) * location_side) + (column - 1);
}
constexpr std::size_t partial_rod_slot = slot_of(partial_rod_row, partial_rod_column);

using RegionMap = std::array<std::int64_t, location_slots>;

[[nodiscard]] std::vector<std::string> split_fields(const std::string& line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    while (true) {
        const std::size_t comma = line.find(',', start);
        const std::size_t end = (comma == std::string::npos) ? line.size() : comma;
        fields.push_back(line.substr(start, end - start));
        if (comma == std::string::npos) {
            return fields;
        }
        start = comma + 1;
    }
}

[[nodiscard]] double parse_double(const std::string& text) {
    double value = 0.0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if (ec != std::errc{} || ptr != last) {
        throw std::runtime_error("malformed number in reference CSV: " + text);
    }
    return value;
}

[[nodiscard]] std::size_t parse_index(const std::string& text) {
    std::size_t value = 0;
    const char* last = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(text.data(), last, value);
    if (ec != std::errc{} || ptr != last) {
        throw std::runtime_error("malformed index in reference CSV: " + text);
    }
    return value;
}

// Data rows of a CSV with the given header. Comment lines ('#') and blank lines are skipped.
[[nodiscard]] std::vector<std::vector<std::string>>
read_rows(const char* path, const std::vector<std::string>& header) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error(std::string("cannot open ") + path);
    }
    std::vector<std::vector<std::string>> rows;
    bool have_header = false;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line.front() == '#') {
            continue;
        }
        const std::vector<std::string> fields = split_fields(line);
        if (!have_header) {
            if (fields != header) {
                throw std::runtime_error(std::string("unexpected header in ") + path);
            }
            have_header = true;
            continue;
        }
        if (fields.size() != header.size()) {
            throw std::runtime_error(std::string("wrong number of fields in ") + path);
        }
        rows.push_back(fields);
    }
    if (!have_header) {
        throw std::runtime_error(std::string("no header in ") + path);
    }
    return rows;
}

[[nodiscard]] RegionMap load_region_map() {
    RegionMap region{};
    for (const auto& row : read_rows(NTS_IAEA_REGION_MAP, {"row", "column", "region"})) {
        const std::size_t r = parse_index(row[0]);
        const std::size_t c = parse_index(row[1]);
        if (r < 1 || r > location_side || c < 1 || c > location_side) {
            throw std::runtime_error("region map position out of range");
        }
        region[slot_of(r, c)] = static_cast<std::int64_t>(parse_index(row[2]));
    }
    return region;
}

// One reference assembly power of a problem: location id, (row, column) and the normalised power.
struct TableEntry {
    std::size_t id;
    std::size_t row;
    std::size_t column;
    double power;
};

[[nodiscard]] std::vector<TableEntry> load_table(const std::string& problem) {
    std::vector<TableEntry> table;
    for (const auto& row :
         read_rows(NTS_IAEA_REFERENCE, {"problem", "id", "row", "column", "power", "source"})) {
        if (row[0] != problem) {
            continue;
        }
        table.push_back(TableEntry{.id = parse_index(row[1]),
                                   .row = parse_index(row[2]),
                                   .column = parse_index(row[3]),
                                   .power = parse_double(row[4])});
    }
    if (table.empty()) {
        throw std::runtime_error("reference CSV has no rows for " + problem);
    }
    return table;
}

// Location 1-based index of a quarter-core node along one axis, from the node centre. Location 1
// spans 0-10 cm; location c >= 2 spans 10 + 20(c-2) to 10 + 20(c-1) cm.
[[nodiscard]] std::size_t location_of_node(std::size_t node, std::size_t nodes_per_10cm) {
    const double centre_cm =
        (static_cast<double>(node) + 0.5) * 10.0 / static_cast<double>(nodes_per_10cm);
    if (centre_cm < 10.0) {
        return 1;
    }
    return static_cast<std::size_t>((centre_cm - 10.0) / 20.0) + 2;
}

// Full-core copies of an octant location: 1 for the central assembly, 4 on the symmetry lines
// (row 1 and the diagonal), 8 elsewhere. The 29 fuel locations total 177 assemblies.
[[nodiscard]] std::size_t multiplicity(std::size_t row, std::size_t column) {
    if (row == 1 && column == 1) {
        return 1;
    }
    if (row == 1 || row == column) {
        return 4;
    }
    return 8;
}

// Region constants: ID.11-A2 p. 437 (two-dimensional) and ID.11-A1 p. 280 (three-dimensional).
// Region 1 Fuel 1, 2 Fuel 2, 3 Fuel 2 + Rod, 4 Reflector, 5 Reflector + Rod (top reflector only).
[[nodiscard]] NodeCrossSections region_cross_section(std::int64_t region, bool two_dimensional) {
    double d1 = 0.0;
    double d2 = 0.0;
    double a1 = 0.0;
    double a2 = 0.0;
    double s12 = 0.0;
    double nf2 = 0.0;
    switch (region) {
    case 1:
        d1 = 1.5;
        d2 = 0.4;
        a1 = 0.01;
        a2 = 0.08;
        s12 = 0.02;
        nf2 = 0.135;
        break;
    case 2:
        d1 = 1.5;
        d2 = 0.4;
        a1 = 0.01;
        a2 = 0.085;
        s12 = 0.02;
        nf2 = 0.135;
        break;
    case 3:
        d1 = 1.5;
        d2 = 0.4;
        a1 = 0.01;
        a2 = 0.13;
        s12 = 0.02;
        nf2 = 0.135;
        break;
    case 4:
        d1 = 2.0;
        d2 = 0.3;
        a1 = 0.0;
        a2 = 0.01;
        s12 = 0.04;
        nf2 = 0.0;
        break;
    case 5:
        d1 = 2.0;
        d2 = 0.3;
        a1 = 0.0;
        a2 = 0.055;
        s12 = 0.04;
        nf2 = 0.0;
        break;
    default:
        throw std::runtime_error("unknown benchmark region " + std::to_string(region));
    }
    const double buckling = two_dimensional ? axial_buckling_per_cm2 : 0.0;
    return make_cross_sections(d1, d2, a1 + (d1 * buckling), a2 + (d2 * buckling), s12, 0.0, nf2);
}

// Region of a node from its layer's centre height. In three dimensions the bottom reflector
// (below 20 cm) is region 4; the top reflector (above 360 cm) is region 5 above the rod positions
// (full rods and location 18) and 4 elsewhere; the partially inserted rod of location 18 is
// region 3 above 280 cm.
[[nodiscard]] std::int64_t node_region(const RegionMap& map, std::size_t slot, double centre_cm,
                                       bool two_dimensional) {
    const std::int64_t quarter = map[slot];
    if (two_dimensional) {
        return quarter;
    }
    if (centre_cm < core_bottom_cm) {
        return 4;
    }
    const bool rod = quarter == 3 || slot == partial_rod_slot;
    if (centre_cm > core_top_cm) {
        return rod ? 5 : 4;
    }
    if (slot == partial_rod_slot && centre_cm > partial_rod_tip_cm) {
        return 3;
    }
    return quarter;
}

// The benchmark as solver input. Nodes are in the solver's position order (x fastest). `slot` is
// the quarter-core location of each node; `core` is false for the axial reflector nodes.
struct Benchmark {
    ReactorDescription reactor;
    std::vector<NodeCrossSections> xs;
    std::vector<std::size_t> slot;
    std::vector<bool> core;
};

// Mesh of a benchmark problem: nodes per 10 cm in x and y, and the axial layer heights in cm
// from bottom to top. The two-dimensional problem is one 20 cm layer with reflective axial faces.
struct Mesh {
    bool two_dimensional = false;
    std::size_t nodes_per_10cm = 1;
    std::vector<double> axial_cm;
};

[[nodiscard]] Mesh planar_mesh() {
    return Mesh{.two_dimensional = true, .nodes_per_10cm = 1, .axial_cm = {20.0}};
}

// 10 cm radial mesh of plan §5: 10 cm reflector layers and 20 cm core layers, on which the VENTURE
// difference is reported.
[[nodiscard]] Mesh report_mesh() {
    std::vector<double> axial;
    axial.insert(axial.end(), 2, 10.0);
    axial.insert(axial.end(), 17, 20.0);
    axial.insert(axial.end(), 2, 10.0);
    return Mesh{.two_dimensional = false, .nodes_per_10cm = 1, .axial_cm = axial};
}

// 5 cm x 5 cm x 10 cm mesh (NESTLE): 2 bottom reflector, 34 core and 2 top reflector layers,
// all 10 cm.
[[nodiscard]] Mesh nestle_mesh() {
    const std::vector<double> axial(38, 10.0);
    return Mesh{.two_dimensional = false, .nodes_per_10cm = 2, .axial_cm = axial};
}

[[nodiscard]] Benchmark build_benchmark(const RegionMap& map, const Mesh& mesh) {
    const bool two_dimensional = mesh.two_dimensional;
    const std::size_t side = quarter_core_nodes_10cm * mesh.nodes_per_10cm;
    const std::vector<double> width_xy = uniform_widths(quarter_core_cm, side);
    const std::vector<double>& width_z = mesh.axial_cm;

    const BoundaryCondition reflective = boundary(BoundaryKind::reflective);
    const BoundaryCondition albedo =
        boundary(BoundaryKind::albedo, {external_albedo, external_albedo});
    const BoundaryCondition axial = two_dimensional ? reflective : albedo;
    std::array<BoundaryCondition, face_count> faces{};
    faces[static_cast<std::size_t>(Face::x_minus)] = reflective;
    faces[static_cast<std::size_t>(Face::x_plus)] = albedo;
    faces[static_cast<std::size_t>(Face::y_minus)] = reflective;
    faces[static_cast<std::size_t>(Face::y_plus)] = albedo;
    faces[static_cast<std::size_t>(Face::z_minus)] = axial;
    faces[static_cast<std::size_t>(Face::z_plus)] = axial;

    Benchmark model;
    std::vector<std::size_t> excluded;
    double z_bottom = 0.0;
    for (std::size_t layer = 0; layer < width_z.size(); ++layer) {
        const double centre_cm = z_bottom + (0.5 * width_z[layer]);
        z_bottom += width_z[layer];
        const bool core =
            two_dimensional || (centre_cm > core_bottom_cm && centre_cm < core_top_cm);
        for (std::size_t j = 0; j < side; ++j) {
            for (std::size_t i = 0; i < side; ++i) {
                const std::size_t position = i + (side * (j + (side * layer)));
                const std::size_t slot = slot_of(location_of_node(j, mesh.nodes_per_10cm),
                                                 location_of_node(i, mesh.nodes_per_10cm));
                if (map[slot] == 0) {
                    excluded.push_back(position);
                    continue;
                }
                model.xs.push_back(region_cross_section(
                    node_region(map, slot, centre_cm, two_dimensional), two_dimensional));
                model.slot.push_back(slot);
                model.core.push_back(core);
            }
        }
    }
    model.reactor = make_reactor(width_xy, width_xy, width_z, faces, albedo, excluded);
    return model;
}

// One line per run for the verification record (ctest -V). The pcm error is printed when a
// reference k_eff is given.
void print_run(const std::string& label, const SteadyState& state, std::optional<double> k_ref) {
    const ConvergenceState& c = state.convergence;
    std::cout << std::setprecision(17) << "run " << label << ": k_eff " << state.k_eff;
    if (k_ref) {
        std::cout << " error_pcm " << 1.0e5 * (state.k_eff - *k_ref);
    }
    std::cout << " outer " << c.outer_iterations << " nodal_updates " << c.nodal_updates
              << " eigenvalue_change " << c.eigenvalue_change << " fission_l2 "
              << c.fission_source_l2_change << " fission_linf " << c.fission_source_linf_change
              << " residual " << c.residual << " coupling_correction_change "
              << c.coupling_correction_change << " skipped " << c.skipped_face_updates
              << " dominance_loss " << c.dominance_loss_faces << '\n';
}

[[nodiscard]] SteadyState solve(const std::string& label, const Benchmark& model,
                                KernelChoice kernel, TransverseLeakage leakage,
                                WielandtShiftRule rule,
                                std::optional<double> k_ref = std::nullopt) {
    SolverOptions options = verification_options();
    options.kernel = kernel;
    options.transverse_leakage = leakage;
    options.wielandt_shift_rule = rule;
    const SteadyState state = solve_steady_state(model.reactor, model.xs, options, thermal_power_w,
                                                 Parallelism(NTS_TEST_THREADS));
    print_run(label, state, k_ref);
    EXPECT_TRUE(state.convergence.converged) << label;
    EXPECT_EQ(state.convergence.skipped_face_updates, 0) << label;
    return state;
}

[[nodiscard]] double pcm_error(double k_eff, double k_ref) {
    return 1.0e5 * (k_eff - k_ref);
}

// Power per unit volume of each quarter location over the core height: Σ P / Σ V.
[[nodiscard]] std::array<double, location_slots> location_density(const Benchmark& model,
                                                                  const SteadyState& state) {
    std::array<double, location_slots> power{};
    std::array<double, location_slots> volume{};
    for (std::size_t node = 0; node < model.slot.size(); ++node) {
        if (!model.core[node]) {
            continue;
        }
        power[model.slot[node]] += state.power_w[node];
        volume[model.slot[node]] += state.volume_cm3[node];
    }
    std::array<double, location_slots> density{};
    for (std::size_t slot = 0; slot < location_slots; ++slot) {
        if (volume[slot] > 0.0) {
            density[slot] = power[slot] / volume[slot];
        }
    }
    return density;
}

// Assembly powers of the table, normalised to a full-core fuel average of 1 with the
// multiplicities.
[[nodiscard]] std::vector<double>
normalized_powers(const std::array<double, location_slots>& density,
                  const std::vector<TableEntry>& table) {
    double weighted = 0.0;
    std::size_t assemblies = 0;
    for (const TableEntry& entry : table) {
        const std::size_t copies = multiplicity(entry.row, entry.column);
        assemblies += copies;
        weighted += static_cast<double>(copies) * density[slot_of(entry.row, entry.column)];
    }
    EXPECT_EQ(assemblies, fuel_assembly_count);
    std::vector<double> powers;
    powers.reserve(table.size());
    for (const TableEntry& entry : table) {
        powers.push_back(density[slot_of(entry.row, entry.column)] *
                         static_cast<double>(fuel_assembly_count) / weighted);
    }
    return powers;
}

void expect_table_powers(const std::vector<double>& powers, const std::vector<TableEntry>& table,
                         double tolerance, const std::string& label) {
    double largest = 0.0;
    std::size_t worst = 0;
    for (std::size_t i = 0; i < table.size(); ++i) {
        const double error = std::abs(powers[i] - table[i].power);
        if (error > largest) {
            largest = error;
            worst = i;
        }
    }
    std::cout << "run " << label << ": largest power error " << largest << " at assembly "
              << table[worst].id << " (computed " << powers[worst] << ", reference "
              << table[worst].power << ")\n";
    for (std::size_t i = 0; i < table.size(); ++i) {
        EXPECT_NEAR(powers[i], table[i].power, tolerance) << label << " assembly " << table[i].id;
    }
}

[[nodiscard]] std::string
shift_rule_test_name(const testing::TestParamInfo<WielandtShiftRule>& info) {
    return std::string(wielandt_shift_rule_name(info.param));
}

class IaeaTwoDimensional : public testing::TestWithParam<WielandtShiftRule> {};
class IaeaThreeDimensional : public testing::TestWithParam<WielandtShiftRule> {};

} // namespace

// Two-dimensional midplane problem: the four kernels against the TM §19.1 script values.
TEST_P(IaeaTwoDimensional, KernelsReproduceTheTheoryManualScript) {
    const Benchmark model = build_benchmark(load_region_map(), planar_mesh());
    struct Kernel {
        KernelChoice choice;
        std::string name;
        double k_script;
    };
    const std::vector<Kernel> kernels{
        Kernel{.choice = KernelChoice::finite_difference,
               .name = "finite difference",
               .k_script = script_k_finite_difference},
        Kernel{.choice = KernelChoice::nem, .name = "nem", .k_script = script_k_nem},
        Kernel{.choice = KernelChoice::anm, .name = "anm", .k_script = script_k_anm},
        Kernel{.choice = KernelChoice::hybrid, .name = "hybrid", .k_script = script_k_hybrid},
    };
    for (const Kernel& kernel : kernels) {
        const SteadyState state = solve("2d " + kernel.name, model, kernel.choice,
                                        TransverseLeakage::quadratic, GetParam(), kernel.k_script);
        EXPECT_NEAR(pcm_error(state.k_eff, kernel.k_script), 0.0, script_pcm_tolerance)
            << kernel.name;
    }
}

// The hybrid kernel against the MEDIUM-2 nodal solution: k_eff and every assembly power.
TEST_P(IaeaTwoDimensional, HybridMatchesMediumTwoNodalSolution) {
    const std::vector<TableEntry> table = load_table("2D-MEDIUM2");
    const Benchmark model = build_benchmark(load_region_map(), planar_mesh());
    const SteadyState state = solve("2d hybrid medium2", model, KernelChoice::hybrid,
                                    TransverseLeakage::quadratic, GetParam(), medium2_k);
    EXPECT_LE(std::abs(pcm_error(state.k_eff, medium2_k)), medium2_pcm_tolerance);
    expect_table_powers(normalized_powers(location_density(model, state), table), table,
                        medium2_power_tolerance, "2d hybrid medium2");
}

// The midplane map is symmetric about the diagonal, so the assembly powers are too.
TEST_P(IaeaTwoDimensional, AssemblyPowersAreSymmetricAboutTheDiagonal) {
    const RegionMap region = load_region_map();
    const Benchmark model = build_benchmark(region, planar_mesh());
    const SteadyState state =
        solve("2d symmetry", model, KernelChoice::hybrid, TransverseLeakage::quadratic, GetParam());
    const std::array<double, location_slots> density = location_density(model, state);
    for (std::size_t row = 1; row <= location_side; ++row) {
        for (std::size_t column = row + 1; column <= location_side; ++column) {
            const std::size_t upper = slot_of(row, column);
            const std::size_t lower = ((column - 1) * location_side) + (row - 1);
            if (region[upper] == 0 || region[lower] == 0) {
                continue;
            }
            EXPECT_NEAR(density[upper], density[lower], symmetry_tolerance * density[upper])
                << "row " << row << " column " << column;
        }
    }
}

// Hybrid with the flat transverse leakage (rho1 = rho2 = 0) against the quadratic default. The
// difference is reported; both runs must converge with no skipped face updates.
TEST_P(IaeaTwoDimensional, FlatLeakageDifferenceFromQuadraticIsReported) {
    const Benchmark model = build_benchmark(load_region_map(), planar_mesh());
    const SteadyState quadratic = solve("2d hybrid quadratic", model, KernelChoice::hybrid,
                                        TransverseLeakage::quadratic, GetParam());
    const SteadyState flat =
        solve("2d hybrid flat", model, KernelChoice::hybrid, TransverseLeakage::flat, GetParam());
    std::cout << std::setprecision(17)
              << "run 2d hybrid flat minus quadratic: k_eff difference pcm "
              << pcm_error(flat.k_eff, quadratic.k_eff) << '\n';
}

// Three-dimensional problem against the NESTLE nodal (NEM) solution on the 5 cm x 5 cm x 10 cm
// mesh: Mosteller, LA-UR-97-871 Table I (k_eff) and Fig. 2 (assembly powers). The 10 cm mesh is
// not asserted; see the file header. Runtime about 10 min single-threaded in release.
TEST_P(IaeaThreeDimensional, HybridMatchesNestleNodalSolution) {
    const std::vector<TableEntry> table = load_table("3D-NESTLE-NEM-5CM");
    const Benchmark model = build_benchmark(load_region_map(), nestle_mesh());
    const SteadyState state = solve("3d hybrid nestle", model, KernelChoice::hybrid,
                                    TransverseLeakage::quadratic, GetParam(), nestle_k);
    EXPECT_LE(std::abs(pcm_error(state.k_eff, nestle_k)), nestle_pcm_tolerance);
    expect_table_powers(normalized_powers(location_density(model, state), table), table,
                        nestle_power_tolerance, "3d hybrid nestle");
}

// VENTURE extrapolated reference on the 10 cm mesh: the k_eff error and the largest assembly
// power difference are reported. The run must converge with no skipped face updates.
TEST_P(IaeaThreeDimensional, VentureExtrapolatedDifferenceIsReported) {
    const std::vector<TableEntry> table = load_table("3D-VENTURE-EXTRAPOLATED");
    const Benchmark model = build_benchmark(load_region_map(), report_mesh());
    const SteadyState state = solve("3d hybrid venture", model, KernelChoice::hybrid,
                                    TransverseLeakage::quadratic, GetParam(), venture_k);
    const std::vector<double> powers = normalized_powers(location_density(model, state), table);
    double largest = 0.0;
    std::size_t worst = 0;
    for (std::size_t i = 0; i < table.size(); ++i) {
        const double difference = std::abs(powers[i] - table[i].power);
        if (difference > largest) {
            largest = difference;
            worst = table[i].id;
        }
    }
    std::cout << std::setprecision(17) << "run 3d hybrid venture: k_eff error pcm "
              << pcm_error(state.k_eff, venture_k) << " largest power difference " << largest
              << " at assembly " << worst << '\n';
}

INSTANTIATE_TEST_SUITE_P(, IaeaTwoDimensional,
                         testing::Values(WielandtShiftRule::safeguarded, WielandtShiftRule::parcs),
                         shift_rule_test_name);

INSTANTIATE_TEST_SUITE_P(, IaeaThreeDimensional,
                         testing::Values(WielandtShiftRule::safeguarded, WielandtShiftRule::parcs),
                         shift_rule_test_name);

} // namespace nts::test
