// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2027 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/nodal/three_node.hpp"

#include "nts/common/invariant.hpp"
#include "nts/io/nodal_library.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace nts {
namespace {

// One mesh of (8.4) with what it shares with the next one above.
struct Mesh {
    double width_cm = 0.0;
    std::size_t node = 0;     // 0 below, 1 tip, 2 above
    std::size_t material = 0; // of its node
    const NodeCrossSections* xs = nullptr;
    Eigen::Vector2d half_resistance; // δ / (2 D)
    Eigen::Matrix2d removal;         // δ A
    Eigen::Vector2d leakage;         // δ ℓ
    Eigen::Matrix2d factor_below;    // at its lower face, and at its upper one
    Eigen::Matrix2d factor_above;    // identity but on the faces of its node
};

// The factor matrix of `face` (TM Eq. (5.29)).
Eigen::Matrix2d factor_matrix(const NodeCrossSections& xs, Face face) {
    const auto f = static_cast<std::size_t>(face);
    Eigen::Matrix2d factor;
    factor << xs.discontinuity_factor[f * energy_group_count], 0.0, xs.thermal_factor_from_fast[f],
        xs.discontinuity_factor[(f * energy_group_count) + 1];
    return factor;
}

// The mean of 3ξ² − ¼ over [a, b].
double quadratic_mean(double a, double b) {
    return ((b * b) + (a * b) + (a * a)) - 0.25;
}

void add_meshes(const ColumnNode& node, std::size_t index, double inverse_eigenvalue,
                std::size_t count, std::vector<Mesh>& meshes) {
    const std::size_t first = meshes.size();
    for (std::size_t m = 0; m < node.materials.size(); ++m) {
        const ColumnMaterial& material = node.materials[m];
        const NodeCrossSections& xs = *material.cross_sections;
        const double part = (material.top - material.bottom) / static_cast<double>(count);
        const double width = part * node.height_cm;
        NTS_ASSERT(width > 0.0, "a material has a height");
        Eigen::Matrix2d removal;
        removal << xs.removal_per_cm[0] - (inverse_eigenvalue * xs.nu_fission_per_cm[0]),
            -inverse_eigenvalue * xs.nu_fission_per_cm[1], -xs.down_scatter_per_cm,
            xs.removal_per_cm[1];
        for (std::size_t i = 0; i < count; ++i) {
            const double a = material.bottom + (part * static_cast<double>(i)) - 0.5;
            const double b = a + part;
            meshes.push_back(
                {.width_cm = width,
                 .node = index,
                 .material = m,
                 .xs = &xs,
                 .half_resistance = {width / (2.0 * xs.diffusion_cm[0]),
                                     width / (2.0 * xs.diffusion_cm[1])},
                 .removal = width * removal,
                 .leakage = width * (node.leakage_average + (0.5 * (a + b) * node.leakage_linear) +
                                     (quadratic_mean(a, b) * node.leakage_quadratic)),
                 .factor_below = Eigen::Matrix2d::Identity(),
                 .factor_above = Eigen::Matrix2d::Identity()});
        }
    }
    meshes[first].factor_below = factor_matrix(*meshes[first].xs, Face::z_minus);
    meshes.back().factor_above = factor_matrix(*meshes.back().xs, Face::z_plus);
}

// J = own φ_lower − other φ_upper through an interface.
struct Link {
    Eigen::Matrix2d lower = Eigen::Matrix2d::Zero();
    Eigen::Matrix2d upper = Eigen::Matrix2d::Zero();
};

// Equal fluxes times their factors on both sides, TM Eqs. (5.23) and (5.29): without factors the
// current of (8.4).
Link link_between(const Mesh& below, const Mesh& above) {
    const Eigen::Matrix2d resistance =
        (below.factor_above * below.half_resistance.asDiagonal().toDenseMatrix()) +
        (above.factor_below * above.half_resistance.asDiagonal().toDenseMatrix());
    const Eigen::Matrix2d inverse = resistance.inverse();
    return {.lower = inverse * below.factor_above, .upper = inverse * above.factor_below};
}

// The outward current over the flux of the outermost mesh, TM Eq. (4.4): J = α F φ_s.
Eigen::Matrix2d albedo_link(const Mesh& mesh, const Eigen::Matrix2d& factor,
                            const std::array<double, energy_group_count>& albedo) {
    const Eigen::Matrix2d seen = Eigen::Vector2d(albedo[0], albedo[1]).asDiagonal() * factor;
    const Eigen::Matrix2d closed =
        Eigen::Matrix2d::Identity() + (seen * mesh.half_resistance.asDiagonal());
    return closed.inverse() * seen;
}

// A banded matrix with three diagonals on either side, solved with row exchanges, for the leakage
// and the four fluxes on the outer faces as right-hand sides.
class BandedSystem {
public:
    static constexpr std::size_t band = 3;
    static constexpr std::size_t width = (2 * band) + 1; // also after the exchanges
    static constexpr std::size_t side_count = 5;

    explicit BandedSystem(std::size_t rows) : rows_(rows) {}

    double& entry(std::size_t row, std::size_t column) {
        return rows_[row].values[column + band - row];
    }
    double& side(std::size_t row, std::size_t which) { return rows_[row].sides[which]; }

    // The solutions, per side; false when a pivot is zero or not finite.
    [[nodiscard]] bool solve() {
        const std::size_t size = rows_.size();
        for (std::size_t pivot = 0; pivot < size; ++pivot) {
            const std::size_t last = std::min(size - 1, pivot + band);
            std::size_t best = pivot;
            for (std::size_t row = pivot + 1; row <= last; ++row) {
                if (std::abs(rows_[row].values[0]) > std::abs(rows_[best].values[0])) {
                    best = row;
                }
            }
            // Every row below holds its entries from the pivot's column on.
            std::swap(rows_[pivot], rows_[best]);
            const double value = rows_[pivot].values[0];
            if (value == 0.0 || !std::isfinite(value)) {
                return false;
            }
            for (std::size_t row = pivot + 1; row <= last; ++row) {
                const double factor = rows_[row].values[0] / value;
                for (std::size_t c = 1; c < width; ++c) {
                    rows_[row].values[c - 1] =
                        rows_[row].values[c] - (factor * rows_[pivot].values[c]);
                }
                rows_[row].values[width - 1] = 0.0;
                for (std::size_t s = 0; s < side_count; ++s) {
                    rows_[row].sides[s] -= factor * rows_[pivot].sides[s];
                }
            }
        }
        return back_substitute();
    }

    // Shifts the rows that start left of their own column, once all entries are set.
    void align() {
        for (std::size_t row = 0; row < rows_.size(); ++row) {
            const std::size_t lead = row < band ? band - row : 0; // columns left of the matrix
            std::shift_left(rows_[row].values.begin(), rows_[row].values.end(),
                            static_cast<std::ptrdiff_t>(lead));
            std::fill(rows_[row].values.end() - static_cast<std::ptrdiff_t>(lead),
                      rows_[row].values.end(), 0.0);
        }
    }

private:
    struct Row {
        std::array<double, width> values{};
        std::array<double, side_count> sides{};
    };

    [[nodiscard]] bool back_substitute() {
        for (std::size_t row = rows_.size(); row-- > 0;) {
            Row& own = rows_[row];
            const std::size_t count = std::min(width - 1, rows_.size() - 1 - row);
            for (std::size_t s = 0; s < side_count; ++s) {
                double sum = own.sides[s];
                for (std::size_t c = 1; c <= count; ++c) {
                    sum -= own.values[c] * rows_[row + c].sides[s];
                }
                own.sides[s] = sum / own.values[0];
                if (!std::isfinite(own.sides[s])) {
                    return false;
                }
            }
        }
        return true;
    }

    std::vector<Row> rows_;
};

using Columns = Eigen::Matrix<double, 2, BandedSystem::side_count>;

// All meshes of the column with their links.
class Column {
public:
    explicit Column(const ThreeNodeProblem& problem) : problem_(problem) {
        std::size_t materials = problem.tip.materials.size();
        materials += problem.below ? problem.below->materials.size() : 0;
        materials += problem.above ? problem.above->materials.size() : 0;
        meshes_.reserve(materials * problem.meshes);
        if (problem.below) {
            add_meshes(*problem.below, 0, problem.inverse_eigenvalue, problem.meshes, meshes_);
        }
        add_meshes(problem.tip, 1, problem.inverse_eigenvalue, problem.meshes, meshes_);
        if (problem.above) {
            add_meshes(*problem.above, 2, problem.inverse_eigenvalue, problem.meshes, meshes_);
        }
        links_.reserve(meshes_.size());
        for (std::size_t i = 0; i + 1 < meshes_.size(); ++i) {
            links_.push_back(link_between(meshes_[i], meshes_[i + 1]));
        }
        close_ends();
    }

    [[nodiscard]] std::optional<ThreeNodeSolution> solve() {
        const std::size_t count = meshes_.size();
        BandedSystem system(2 * count);
        for (std::size_t i = 0; i < count; ++i) {
            add_rows(i, system);
        }
        system.align();
        if (!system.solve()) {
            return std::nullopt;
        }
        flux_.resize(count);
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t g = 0; g < 2; ++g) {
                for (std::size_t s = 0; s < BandedSystem::side_count; ++s) {
                    flux_[i](static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(s)) =
                        system.side((2 * i) + g, s);
                }
            }
        }
        if (!meet_averages()) {
            return std::nullopt;
        }
        return holds() ? solution() : std::nullopt;
    }

private:
    // The ends: with a node beyond the tip its outer flux is unknown, J = ±(φ − u) / R.
    void close_ends() {
        const Mesh& first = meshes_.front();
        const Mesh& last = meshes_.back();
        below_ = problem_.below ? Eigen::Matrix2d(first.half_resistance.cwiseInverse().asDiagonal())
                                : albedo_link(first, first.factor_below, problem_.albedo_below);
        above_ = problem_.above ? Eigen::Matrix2d(last.half_resistance.cwiseInverse().asDiagonal())
                                : albedo_link(last, last.factor_above, problem_.albedo_above);
    }

    // J_{i+1/2} − J_{i−1/2} + δ A φ_i = −δ ℓ_i.
    void add_rows(std::size_t i, BandedSystem& system) const {
        const bool bottom = i == 0;
        const bool top = i + 1 == meshes_.size();
        const Eigen::Matrix2d own = meshes_[i].removal + (top ? above_ : links_[i].lower) +
                                    (bottom ? below_ : links_[i - 1].upper);
        for (std::size_t g = 0; g < 2; ++g) {
            const std::size_t row = (2 * i) + g;
            for (std::size_t h = 0; h < 2; ++h) {
                const auto a = static_cast<Eigen::Index>(g);
                const auto b = static_cast<Eigen::Index>(h);
                system.entry(row, (2 * i) + h) = own(a, b);
                if (!bottom) {
                    system.entry(row, (2 * (i - 1)) + h) = -links_[i - 1].lower(a, b);
                }
                if (!top) {
                    system.entry(row, (2 * (i + 1)) + h) = -links_[i].upper(a, b);
                }
            }
            system.side(row, 0) = -meshes_[i].leakage[static_cast<Eigen::Index>(g)];
            if (bottom && problem_.below) {
                system.side(row, 1 + g) =
                    below_(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(g));
            }
            if (top && problem_.above) {
                system.side(row, 3 + g) =
                    above_(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(g));
            }
        }
    }

    // The outer fluxes with which the nodes beyond the tip have their average fluxes.
    [[nodiscard]] bool meet_averages() {
        Eigen::Matrix4d rows = Eigen::Matrix4d::Identity();
        Eigen::Vector4d right = Eigen::Vector4d::Zero();
        const auto add = [&](std::size_t node, Eigen::Index at, const ColumnNode& own) {
            const Columns mean = mean_over(node, std::nullopt);
            rows.middleRows<2>(at) = mean.rightCols<4>();
            right.segment<2>(at) = own.average_flux - mean.col(0);
        };
        if (problem_.below) {
            add(0, 0, *problem_.below);
        }
        if (problem_.above) {
            add(2, 2, *problem_.above);
        }
        const Eigen::FullPivLU<Eigen::Matrix4d> solver(rows);
        outer_ = solver.solve(right);
        return solver.isInvertible() && outer_.allFinite();
    }

    // The mean of every solution over a node, or over one of its materials.
    [[nodiscard]] Columns mean_over(std::size_t node, std::optional<std::size_t> material) const {
        Columns sum = Columns::Zero();
        double width = 0.0;
        for (std::size_t i = 0; i < meshes_.size(); ++i) {
            if (meshes_[i].node == node && (!material || meshes_[i].material == *material)) {
                sum += meshes_[i].width_cm * flux_[i];
                width += meshes_[i].width_cm;
            }
        }
        return sum / width;
    }

    [[nodiscard]] Eigen::Vector2d combined(const Columns& all) const {
        return all.col(0) + (all.rightCols<4>() * outer_);
    }

    // The net current at the lower face of mesh i; i may be the mesh count.
    [[nodiscard]] Eigen::Vector2d current_below(std::size_t i) const {
        if (i == 0) {
            const Eigen::Vector2d outer =
                problem_.below ? Eigen::Vector2d(outer_.head<2>()) : Eigen::Vector2d::Zero();
            return below_ * (outer - combined(flux_.front()));
        }
        if (i == meshes_.size()) {
            const Eigen::Vector2d outer =
                problem_.above ? Eigen::Vector2d(outer_.tail<2>()) : Eigen::Vector2d::Zero();
            return above_ * (combined(flux_.back()) - outer);
        }
        return (links_[i - 1].lower * combined(flux_[i - 1])) -
               (links_[i - 1].upper * combined(flux_[i]));
    }

    // Every balance of (8.4) to 1e-8 of the largest removal of a mesh.
    [[nodiscard]] bool holds() const {
        double miss = 0.0;
        double scale = 0.0;
        for (std::size_t i = 0; i < meshes_.size(); ++i) {
            const Eigen::Vector2d flux = combined(flux_[i]);
            const Eigen::Vector2d balance = current_below(i + 1) - current_below(i) +
                                            (meshes_[i].removal * flux) + meshes_[i].leakage;
            miss = std::max(miss, balance.cwiseAbs().maxCoeff());
            scale = std::max(scale, (meshes_[i].removal * flux).cwiseAbs().maxCoeff());
        }
        return miss <= 1.0e-8 * scale; // false for NaN
    }

    [[nodiscard]] std::optional<ThreeNodeSolution> solution() const {
        std::size_t first = 0;
        while (meshes_[first].node != 1) {
            ++first;
        }
        std::size_t end = first;
        while (end < meshes_.size() && meshes_[end].node == 1) {
            if (!(combined(flux_[end]).minCoeff() > 0.0)) {
                return std::nullopt;
            }
            ++end;
        }
        ThreeNodeSolution result{.current_below = current_below(first),
                                 .current_above = current_below(end),
                                 .material_flux = {},
                                 .average_flux = combined(mean_over(1, std::nullopt))};
        for (std::size_t m = 0; m < problem_.tip.materials.size(); ++m) {
            result.material_flux.push_back(combined(mean_over(1, m)));
        }
        return result;
    }

    const ThreeNodeProblem& problem_;
    std::vector<Mesh> meshes_;
    std::vector<Link> links_; // above every mesh but the last
    Eigen::Matrix2d below_;   // of the two ends, outward current over flux
    Eigen::Matrix2d above_;
    std::vector<Columns> flux_;                       // per mesh, per right-hand side
    Eigen::Vector4d outer_ = Eigen::Vector4d::Zero(); // the outer fluxes, below and above
};

} // namespace

std::optional<ThreeNodeSolution> solve_three_nodes(const ThreeNodeProblem& problem) {
    NTS_ASSERT(problem.meshes > 0 && !problem.tip.materials.empty(), "the tip's node has meshes");
    NTS_ASSERT(problem.inverse_eigenvalue > 0.0, "the eigenvalue is positive");
    return Column(problem).solve();
}

} // namespace nts
