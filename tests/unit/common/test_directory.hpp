// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#pragma once

// A temporary directory owned by the running test. Its name holds the test's suite, its name
// and the process id, so tests running at the same time (a parallel ctest runs each test in its
// own process) never share a file; it is removed with its contents when the object goes out of
// scope. One per test: a second one in the same test has the same path and would empty the first.

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <format>
#include <string>
#include <system_error>
#include <unistd.h>

namespace nts::test {

class TestDirectory {
public:
    // Creates the directory, empty.
    TestDirectory() : path_(make_path()) {
        std::filesystem::remove_all(path_);
        std::filesystem::create_directories(path_);
    }
    ~TestDirectory() {
        std::error_code ignored;
        std::filesystem::remove_all(path_, ignored);
    }
    TestDirectory(const TestDirectory&) = delete;
    TestDirectory& operator=(const TestDirectory&) = delete;

    [[nodiscard]] const std::filesystem::path& path() const { return path_; }

private:
    static std::filesystem::path make_path() {
        const testing::TestInfo* info = testing::UnitTest::GetInstance()->current_test_info();
        std::string name =
            std::format("nts_{}_{}_{}", info->test_suite_name(), info->name(), getpid());
        std::ranges::replace(name, '/', '_'); // parameterized test names hold '/'
        return std::filesystem::temp_directory_path() / name;
    }

    std::filesystem::path path_;
};

} // namespace nts::test
