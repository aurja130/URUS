// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/plant/mixing_plane.hpp"

#include "nts/common/invariant.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <numeric>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace nts::plant {
namespace {

// Of the whole flow: what is aimed at, and what round-off may leave.
constexpr double wanted_miss = 1.0e-15;
constexpr double allowed_miss = 1.0e-13;
constexpr int newton_limit = 60;
constexpr int halving_limit = 40;

// With v eliminated by the flows of the many, T_ij / W_j = f_i exp(s_i + e_i e_j / width) / sum
// over i, and the logarithms s of the few follow from their own flows f. These are the zero of the
// gradient of a convex function of s.
class Shares {
public:
    Shares(const PlaneStreams& few, const PlaneStreams& many)
        : few_(few.flow_kg_per_s.size()), many_(many.flow_kg_per_s.size()),
          wanted_(scaled(few.flow_kg_per_s)), weight_(scaled(many.flow_kg_per_s)),
          closeness_(few_ * many_), part_(few_ * many_) {
        for (std::size_t j = 0; j < many_; ++j) {
            for (std::size_t i = 0; i < few_; ++i) {
                closeness_[(j * few_) + i] =
                    (few.place[i].x * many.place[j].x) + (few.place[i].y * many.place[j].y);
            }
        }
    }

    // Newton's method from `log_factor` to the solution at `width`; returns the largest miss of a
    // flow, over the whole flow.
    double solve(double width, Eigen::VectorXd& log_factor) {
        double value = evaluate(width, log_factor);
        double miss = miss_.lpNorm<Eigen::Infinity>();
        for (int iteration = 0; iteration < newton_limit && miss > wanted_miss; ++iteration) {
            const Eigen::VectorXd step = newton_step();
            const double slope = miss_.dot(step); // of the convex function along the step
            const Eigen::VectorXd start = log_factor;
            const double value_before = value;
            const double miss_before = miss;
            bool nearer = false;
            double part = 1.0;
            for (int halving = 0; !nearer && halving < halving_limit; ++halving, part *= 0.5) {
                log_factor = start + (part * step);
                value = evaluate(width, log_factor);
                miss = miss_.lpNorm<Eigen::Infinity>();
                nearer = miss < miss_before || value < value_before + (1.0e-4 * part * slope);
            }
            if (!nearer) { // round-off
                log_factor = start;
                evaluate(width, log_factor);
                return miss_before;
            }
        }
        return miss;
    }

    [[nodiscard]] std::vector<double> take_parts() { return std::move(part_); }
    [[nodiscard]] std::size_t few() const { return few_; }

private:
    static std::vector<double> scaled(std::span<const double> flow) {
        const double sum = std::accumulate(flow.begin(), flow.end(), 0.0);
        NTS_ASSERT(sum > 0.0, "water flows through a mixing plane");
        std::vector<double> result(flow.begin(), flow.end());
        for (double& value : result) {
            value /= sum;
        }
        return result;
    }

    // The convex function; sets the parts and the misses, its gradient.
    double evaluate(double width, const Eigen::VectorXd& log_factor) {
        miss_ = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(few_));
        double value = 0.0;
        for (std::size_t j = 0; j < many_; ++j) {
            const std::span<double> own = std::span(part_).subspan(j * few_, few_);
            double largest = -std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < few_; ++i) {
                own[i] =
                    log_factor[static_cast<Eigen::Index>(i)] + (closeness_[(j * few_) + i] / width);
                largest = std::max(largest, own[i]);
            }
            double sum = 0.0;
            for (std::size_t i = 0; i < few_; ++i) {
                own[i] = wanted_[i] * std::exp(own[i] - largest);
                sum += own[i];
            }
            for (std::size_t i = 0; i < few_; ++i) {
                own[i] /= sum;
                miss_[static_cast<Eigen::Index>(i)] += weight_[j] * own[i];
            }
            value += weight_[j] * (largest + std::log(sum));
        }
        for (std::size_t i = 0; i < few_; ++i) {
            const auto row = static_cast<Eigen::Index>(i);
            miss_[row] -= wanted_[i];
            value -= wanted_[i] * log_factor[row];
        }
        return value;
    }

    [[nodiscard]] Eigen::VectorXd newton_step() const {
        const auto size = static_cast<Eigen::Index>(few_);
        // Each unknown times the root of its flow, so that a loop near rest counts as much as the
        // others. A common change of all s changes nothing; the last term fixes it.
        Eigen::VectorXd root(size);
        for (Eigen::Index i = 0; i < size; ++i) {
            root[i] = std::sqrt(wanted_[static_cast<std::size_t>(i)]);
        }
        Eigen::MatrixXd matrix = root * root.transpose();
        for (std::size_t j = 0; j < many_; ++j) {
            const Eigen::Map<const Eigen::VectorXd> own(&part_[j * few_], size);
            const Eigen::VectorXd seen = own.cwiseQuotient(root);
            matrix.diagonal() += weight_[j] * seen.cwiseQuotient(root);
            matrix -= weight_[j] * seen * seen.transpose();
        }
        // Between sharp borders the function is flat.
        matrix.diagonal().array() += 1.0e-12;
        const Eigen::VectorXd scaled_miss = miss_.cwiseQuotient(root);
        return -matrix.ldlt().solve(scaled_miss).cwiseQuotient(root);
    }

    std::size_t few_;
    std::size_t many_;
    std::vector<double> wanted_; // flows of the few, over the whole flow
    std::vector<double> weight_; // and of the many
    std::vector<double> closeness_;
    std::vector<double> part_;
    Eigen::VectorXd miss_;
};

} // namespace

std::expected<std::vector<double>, std::string>
stream_shares(const PlaneStreams& few, const PlaneStreams& many, double mixing_width) {
    NTS_ASSERT(few.flow_kg_per_s.size() == few.place.size() &&
                   many.flow_kg_per_s.size() == many.place.size() && !few.place.empty(),
               "every stream of a mixing plane has a flow and a place");
    if (few.place.size() == 1) {
        return std::vector<double>(many.place.size(), 1.0);
    }
    Shares shares(few, many);
    Eigen::VectorXd log_factor = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(shares.few()));
    double miss = shares.solve(mixing_width, log_factor);
    if (miss > allowed_miss) {
        // Towards sharp borders step by step: width times the logarithm hardly changes with it.
        log_factor.setZero();
        double width = std::max(1.0, mixing_width);
        miss = shares.solve(width, log_factor);
        while (width > mixing_width) {
            const double next = std::max(0.7 * width, mixing_width);
            log_factor *= width / next;
            width = next;
            miss = shares.solve(width, log_factor);
        }
    }
    if (miss > allowed_miss) {
        return std::unexpected(
            std::format("the shares of the loops at mixing width {} miss their flows by {:.3e}",
                        mixing_width, miss));
    }
    return shares.take_parts();
}

} // namespace nts::plant
