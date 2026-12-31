// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// The progress file (output contract §2a): a transient written down while it runs, one line of
// text per accepted time level.

#include "nts/kinetics/transient.hpp"

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace nts {

class ProgressFile {
public:
    // Starts `file` anew. The names are those of the plant's pumps and of the rod banks, in the
    // order of the levels' entries. Writing stops at the first failure, see good().
    ProgressFile(const std::filesystem::path& file, std::vector<std::string> pump_names,
                 std::vector<std::string> bank_names);

    // Appends the level and hands it to the operating system; the first one decides the columns.
    void write(const kinetics::TransientLevel& level);

    [[nodiscard]] bool good() const { return stream_.good(); }

private:
    std::ofstream stream_;
    std::vector<std::string> pump_names_;
    std::vector<std::string> bank_names_;
    bool headed_ = false;
};

} // namespace nts
