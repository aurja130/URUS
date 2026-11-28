// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The nodal update of the coupling corrections D̂ (TM §6.1 step 4.1–4.2 and §6.2): the nodal
// responses of every node and direction give the interface and boundary currents, from which
// D̂ is recomputed with TM Eqs. (4.3) and (5.26).

#include "nts/cmfd/cmfd_system.hpp"
#include "nts/io/problem.hpp"
#include "nts/xs/cross_section_model.hpp"

#include <cstdint>
#include <span>

namespace nts {

struct NodalUpdateRecord {
    std::int64_t skipped_face_updates = 0; // face-group updates skipped in this update, interior
                                           // face once
    std::int64_t dominance_loss_faces = 0; // face-group pairs with |D̂_g| > D̃_g after this update,
                                           // interior face once
    double largest_change = 0.0;           // max |D̂_applied − D̂_old| over all face-groups
};

// TM §6.1 step 4.1–4.2 and §6.2, with flat transverse leakage (ρ1 = ρ2 = 0). Every current is
// computed from the D̂ of `coupling` before any change; the new D̂ are then applied with the
// relaxation ω_D of `options`. Preconditions: options.kernel != finite_difference; every
// discontinuity factor finite and > 0; k_eff > 0; sizes consistent with `reactor`.
[[nodiscard]] NodalUpdateRecord
update_coupling_corrections(const ReactorDescription& reactor,
                            std::span<const NodeCrossSections> cross_sections,
                            const SolverOptions& options, std::span<const double> flux,
                            double k_eff, CmfdCoupling& coupling);

} // namespace nts
