// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/io/progress.hpp"

#include "nts/kinetics/transient.hpp"

#include <cstddef>
#include <filesystem>
#include <format>
#include <ios>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace nts {

namespace {

struct Column {
    std::string name; // the path below transient/history (output contract §5c)
    double value = 0.0;
};

void add_loop(const kinetics::LoopLevel& loop, const std::vector<std::string>& pump_names,
              std::vector<Column>& columns) {
    columns.emplace_back("heat_load", loop.heat_load_w);
    columns.emplace_back("core_flow", loop.core_flow_kg_per_s);
    columns.emplace_back("core_inlet_enthalpy", loop.inlet_enthalpy_j_per_kg);
    columns.emplace_back("core_outlet_enthalpy", loop.outlet_enthalpy_j_per_kg);
    columns.emplace_back("system_pressure", loop.system_pressure_pa);
    columns.emplace_back("secondary_temperature", loop.secondary_temperature_k);
    if (loop.steam) {
        columns.emplace_back("steam/demand_fraction", loop.steam->demand_fraction);
        columns.emplace_back("steam/line_pressure", loop.steam->line_pressure_pa);
    }
    if (loop.pressurizer) {
        columns.emplace_back("pressurizer/water_volume", loop.pressurizer->water_volume_m3);
    }
    if (loop.charging) {
        columns.emplace_back("charging/letdown_flow", loop.charging->letdown_kg_per_s);
    }
    if (loop.boron) {
        columns.emplace_back("boron/charged", loop.boron->charged_ppm);
        columns.emplace_back("boron/core_inlet", loop.boron->core_inlet_ppm);
        columns.emplace_back("boron/core", loop.boron->core_ppm);
    }
    for (std::size_t pump = 0; pump < pump_names.size(); ++pump) {
        columns.emplace_back(std::format("pumps/{}/flow", pump_names[pump]),
                             loop.pump_flow_kg_per_s[pump]);
    }
}

std::vector<Column> columns_of(const kinetics::TransientLevel& level,
                               const std::vector<std::string>& pump_names,
                               const std::vector<std::string>& bank_names) {
    std::vector<Column> columns;
    columns.emplace_back("time", level.time_s);
    columns.emplace_back("power", level.power_w);
    columns.emplace_back("axial_offset", level.axial_offset);
    columns.emplace_back("boron_change", level.boron_change_ppm);
    if (level.thermal) {
        columns.emplace_back("thermal_power", level.thermal->thermal_power_w);
        columns.emplace_back("doppler_temperature", level.thermal->doppler_temperature_k);
        columns.emplace_back("fuel_centre_temperature", level.thermal->fuel_centre_temperature_k);
        if (level.thermal->loop) {
            add_loop(*level.thermal->loop, pump_names, columns);
        }
    }
    if (level.poisons) {
        columns.emplace_back("xenon_density", level.poisons->xenon_per_cm3);
    }
    for (std::size_t bank = 0; bank < level.rod_bank_position.size(); ++bank) {
        columns.emplace_back(std::format("rod_bank_position/{}", bank_names[bank]),
                             level.rod_bank_position[bank]);
    }
    return columns;
}

} // namespace

ProgressFile::ProgressFile(const std::filesystem::path& file, std::vector<std::string> pump_names,
                           std::vector<std::string> bank_names)
    : stream_(file, std::ios::trunc), pump_names_(std::move(pump_names)),
      bank_names_(std::move(bank_names)) {}

void ProgressFile::write(const kinetics::TransientLevel& level) {
    const std::vector<Column> columns = columns_of(level, pump_names_, bank_names_);
    std::string lines;
    if (!headed_) {
        for (std::string_view separator; const Column& column : columns) {
            lines += separator;
            lines += column.name;
            separator = "\t";
        }
        lines += '\n';
        headed_ = true;
    }
    for (std::string_view separator; const Column& column : columns) {
        lines += separator;
        lines += std::format("{:.9g}", column.value);
        separator = "\t";
    }
    lines += '\n';
    // One write per level, so that a reader sees whole lines.
    stream_.write(lines.data(), static_cast<std::streamsize>(lines.size()));
    stream_.flush();
}

} // namespace nts
