// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Aurora Jahan
// Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

#include "nts/common/floating_point.hpp"

#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <iterator>

namespace {

// Fails a test that has started threads although CTest does not know it as one that does: the
// thread sanitizer's preset would leave it out (tests/CMakeLists.txt).
class OneThread : public testing::EmptyTestEventListener {
public:
    void OnTestEnd(const testing::TestInfo& /*info*/) override {
        const auto threads = std::distance(std::filesystem::directory_iterator("/proc/self/task"),
                                           std::filesystem::directory_iterator());
        EXPECT_EQ(threads, 1) << "name this test in a THREADS filter of nts_discover_tests";
    }
};

} // namespace

int main(int argc, char** argv) {
    nts::configure_floating_point_environment();
    testing::InitGoogleTest(&argc, argv);
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    if (std::getenv("NTS_ONE_THREAD_TEST") != nullptr) {
        testing::UnitTest::GetInstance()->listeners().Append(new OneThread); // which owns it
    }
    return RUN_ALL_TESTS();
}
