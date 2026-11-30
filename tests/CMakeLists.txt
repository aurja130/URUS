# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aurora Jahan
# Licensed under the GNU GPL v3 or later, WITHOUT ANY WARRANTY; see LICENSE.

include(GoogleTest)

# Worker threads of the tests that start them, declared to CTest as PROCESSORS so that a
# parallel ctest counts them against its job limit and never runs more threads than jobs.
# A thread-count sweep (1, 2, 3 and 8 threads) declares the largest count it runs.
set(NTS_THREAD_SWEEP_THREADS 8)
# Every other test that solves on several threads uses exactly this many; the test executables
# receive it as the macro NTS_TEST_THREADS, never the machine's thread count.
set(NTS_TEST_THREADS 4)

# nts_discover_tests(<target> [THREADS <count> <filter> [<count> <filter>]...]
#                    [PROPERTIES <name> <value>...])
# Discovers the GoogleTest tests of <target> (gtest_discover_tests, PRE_TEST) with the given
# PROPERTIES. A test matching a THREADS <filter> (positive GoogleTest wildcard patterns separated
# by ':', no '-') runs with PROCESSORS <count>; a test matching several filters belongs to the
# first. The other tests use one thread.
function(nts_discover_tests target)
    cmake_parse_arguments(PARSE_ARGV 1 arg "" "" "THREADS;PROPERTIES")
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "nts_discover_tests: unexpected arguments ${arg_UNPARSED_ARGUMENTS}")
    endif()
    list(LENGTH arg_THREADS threads_length)
    math(EXPR odd "${threads_length} % 2")
    if(odd)
        message(FATAL_ERROR "nts_discover_tests: THREADS takes <count> <filter> pairs")
    endif()

    # Each group excludes the patterns of the groups before it, so no test is discovered twice.
    set(claimed "")
    while(arg_THREADS)
        list(POP_FRONT arg_THREADS count filter)
        if(filter MATCHES "-")
            message(FATAL_ERROR "nts_discover_tests: THREADS filters take positive patterns only")
        endif()
        if(claimed)
            set(group_filter "${filter}-${claimed}")
            string(APPEND claimed ":${filter}")
        else()
            set(group_filter "${filter}")
            set(claimed "${filter}")
        endif()
        gtest_discover_tests(${target} DISCOVERY_MODE PRE_TEST TEST_FILTER "${group_filter}"
                             PROPERTIES ${arg_PROPERTIES} PROCESSORS ${count})
    endwhile()
    if(claimed)
        gtest_discover_tests(${target} DISCOVERY_MODE PRE_TEST TEST_FILTER "-${claimed}"
                             PROPERTIES ${arg_PROPERTIES})
    else()
        gtest_discover_tests(${target} DISCOVERY_MODE PRE_TEST PROPERTIES ${arg_PROPERTIES})
    endif()
endfunction()

add_subdirectory(unit)
add_subdirectory(verification)
add_subdirectory(end_to_end)
