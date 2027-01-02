// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

#include "nts/common/parallel.hpp"
#include "nts/th/coolant_channel.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <vector>

// Division of the core flow among parallel channels (TM §15.8; milestone 2 plan §3 2.2): every
// channel shares the upper plenum pressure and, unless given its own, the inlet enthalpy; with the
// equal-pressure-drop split the flows satisfy Δp_i(W_i) = Δp_c and Σ W_i = (1 − f_b) W_core (TM Eq.
// (15.15)). Units: Pa, J kg⁻¹, kg s⁻¹.

namespace nts::th {

enum class InletFlowSplit : std::uint8_t {
    equal_pressure_drop, // TM Eq. (15.15), Newton on the bordered system
    uniform_mass_flux,   // W_i ∝ A_i, no iteration
};

struct CoreChannels {
    std::vector<ChannelDescription> channels; // at least one
    std::vector<ChannelHeat> heat;            // one per channel
    // One unheated (by default) channel carrying bypass_fraction · W_core; its pressure drop is
    // not equated with the core's.
    std::optional<ChannelDescription> bypass;
    ChannelHeat bypass_heat;
    double bypass_fraction = 0.0; // in [0, 1); > 0 needs a bypass channel
    double core_mass_flow_kg_per_s = 0.0;
    double inlet_enthalpy_j_per_kg = 0.0;
    // Of every channel, then of the bypass if there is one; empty when all get the one above.
    std::vector<double> stream_inlet_enthalpy_j_per_kg;
    double outlet_pressure_pa = 0.0;

    [[nodiscard]] double channel_inlet_j_per_kg(std::size_t channel) const {
        return stream_inlet_enthalpy_j_per_kg.empty() ? inlet_enthalpy_j_per_kg
                                                      : stream_inlet_enthalpy_j_per_kg[channel];
    }
    [[nodiscard]] double bypass_inlet_j_per_kg() const {
        return stream_inlet_enthalpy_j_per_kg.empty() ? inlet_enthalpy_j_per_kg
                                                      : stream_inlet_enthalpy_j_per_kg.back();
    }
};

struct FlowDistributionOptions {
    InletFlowSplit split = InletFlowSplit::equal_pressure_drop;
    ChannelOptions channel;
    // Stop when max_i |ΔW_i| / W_i ≤ flow_tolerance (ε_W of plan §2.1), or when the pressure drops
    // agree to round-off and the steps shrink no more.
    double flow_tolerance = 1e-10;
    int max_iterations = 50;
    // d_i = [Δp_i(W_i (1 + δ)) − Δp_i(W_i)] / (δ W_i).
    double derivative_step = 1e-6;
};

struct FlowDistributionSolution {
    std::vector<double> mass_flow_kg_per_s; // one per channel
    std::vector<ChannelSolution> channels;  // at the final flows
    double bypass_mass_flow_kg_per_s = 0.0;
    std::optional<ChannelSolution> bypass;
    // Δp_c; the flow-weighted mean of the channel Δp_i for the uniform option.
    double core_pressure_drop_pa = 0.0;
    int iterations = 0; // 0 for the uniform option
    double last_relative_flow_change = 0.0;
    // max_i |Δp_i − Δp_c| / Δp_c at the final flows.
    double pressure_drop_spread = 0.0;
};

// Equal pressure drop: start W_i ∝ A_i; each iteration solves every channel, forms d_i by the
// forward difference, r_i = Δp_i − Δp_c, s = (1 − f_b) W_core − Σ W_i,
// ΔΔp_c = (s + Σ r_i/d_i) / Σ(1/d_i), ΔW_i = (ΔΔp_c − r_i)/d_i; stops on the flow tolerance,
// then solves every channel at the final flows. The iteration cap or d_i ≤ 0: not_converged;
// W_i ≤ 0: flow_reversal; a channel error is returned with the channel index in its message, that
// of the lowest failing channel. The channels are solved on `parallelism`'s threads; the result,
// an error included, is bit-for-bit the same for every thread count.
[[nodiscard]] std::expected<FlowDistributionSolution, ChannelError>
distribute_flow(const CoreChannels& core, const FlowDistributionOptions& options = {},
                const Parallelism& parallelism = Parallelism::serial());

// The channels of the core at one time, and the bypass if it carries flow.
struct CoreFlowState {
    std::vector<ChannelTimeState> channels;
    std::optional<ChannelTimeState> bypass;
};

// The start of a transient from the steady split of the same core.
[[nodiscard]] CoreFlowState core_flow_state(const CoreChannels& core,
                                            const FlowDistributionSolution& steady);

struct CoreFlowStep {
    FlowDistributionSolution flow; // at the end of the step; its flows are those at the inlet
    CoreFlowState end;
};

// One time step of all channels (TM §15.5, §15.8): the split of distribute_flow with the pressure
// drops of (15.12), started from the flow shares of `start`. `core` holds the heat of the step and
// the flow, inlet enthalpy and outlet pressure of its end. Errors as in distribute_flow; a channel
// whose flow turns is flow_reversal.
[[nodiscard]] std::expected<CoreFlowStep, ChannelError>
advance_flow(const CoreChannels& core, const CoreFlowState& start, double step_s,
             const FlowDistributionOptions& options = {},
             const Parallelism& parallelism = Parallelism::serial());

} // namespace nts::th
