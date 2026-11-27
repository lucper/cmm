#include "doctest.h"
#include "cases.hpp"
#include "programs.hpp"

#include <string>
#include <utility>
#include <vector>

// What only the programs do: their options, their output format, and their exit status.

static const std::string CMM = "../cmm";

TEST_CASE("cmm prints the expected pairs, with scores to 2 decimals") {
    for (const auto& c : all_cases()) {
        INFO(c.name());
        auto r = run(CMM + " -s instances/" + c.instance + ".fa -i instances/" + c.instance + ".int" +
                     " -l " + std::to_string(c.ell) + " -d " + std::to_string(c.d) + " -f " + c.f +
                     " -k " + std::to_string(c.k) + " -t 2");
        CHECK(r.status == 0);
        CHECK(r.out == expected_output(c, 2));
    }
}

TEST_CASE("cmm rejects invalid options with a message") {
    const std::string input = " -s instances/readme.fa -i instances/readme.int -l 4";
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"-d 4 -f x2",        "Number of wildcards (4) must be in the range [0,4).\n"},
        {"-d 0 -f x2 -k 0",   "Number of motifs (0) must be a positive integer.\n"},
        {"-d 0 -f x2 -t 0",   "Number of threads (0) must be a positive integer.\n"},
        {"-d 0 -f foo",       "Invalid support function: foo.\n"},
    };
    for (const auto& [options, message] : cases) {
        INFO(options);
        auto r = run(CMM + input + " " + options + " 2>&1 >/dev/null");
        CHECK(r.status == 1);
        CHECK(r.out == message);
    }
}
