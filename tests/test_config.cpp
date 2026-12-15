#include "TestHarness.hpp"

#include "fvm/Config.hpp"

#include <sstream>

using mp::Config;

namespace {
Config parse(const std::string& text) {
    std::istringstream input(text);
    return Config(input, "test.in");
}
} // namespace

TEST(config_parses_sections_comments_and_quotes) {
    Config c = parse("physics = flow   # trailing comment\n"
                     "[boundary.inlet]\n"
                     "type = \"velocity\"\n"
                     "value = 1.5 0\n");
    CHECK(c.get("physics", "") == "flow");
    CHECK(c.get("boundary.inlet.type", "") == "velocity");
    CHECK(c.vector("boundary.inlet.value", {}).x == 1.5);
    CHECK(c.vector("boundary.inlet.value", {}).y == 0.0);
}

TEST(config_typed_accessors_and_defaults) {
    Config c = parse("n = 12\nx = 2.5e-3\nflag = On\n");
    CHECK(c.integer("n", 0) == 12);
    CHECK_NEAR(c.number("x", 0.0), 2.5e-3, 1e-18);
    CHECK(c.boolean("flag", false));
    CHECK(c.integer("missing", 7) == 7);
    CHECK_NEAR(c.number("missing", 0.25), 0.25, 0.0);
    CHECK(!c.boolean("missing", false));
    CHECK(c.get("missing", "dflt") == "dflt");
}

TEST(config_rejects_malformed_values) {
    Config c = parse("n = 1.5\nx = abc\nflag = maybe\nv = 1\n");
    CHECK_THROWS(c.integer("n", 0));
    CHECK_THROWS(c.number("x", 0.0));
    CHECK_THROWS(c.boolean("flag", false));
    CHECK_THROWS(c.vector("v", {}));
    CHECK_THROWS(c.require("absent"));
    CHECK_THROWS(parse("this line has no equals sign\n"));
}

TEST(config_tracks_unused_keys) {
    Config c = parse("used = 1\nunused_a = 2\n[sec]\nunused_b = 3\n");
    CHECK(c.unusedKeys().size() == 3);
    c.integer("used", 0);
    const auto unused = c.unusedKeys();
    CHECK(unused.size() == 2);
    CHECK(unused[0] == "sec.unused_b" || unused[1] == "sec.unused_b");
    // has() counts as a use, even when the value is never parsed.
    CHECK(c.has("unused_a"));
    CHECK(c.unusedKeys().size() == 1);
}

TEST(config_suggests_close_defaulted_key) {
    Config c = parse("velocty_relaxation = 0.7\nunrelated_option = 1\n");
    c.number("velocity_relaxation", 0.5); // absent -> defaulted
    const std::string report = c.unusedReport();
    CHECK(report.find("velocty_relaxation") != std::string::npos);
    CHECK(report.find("did you mean 'velocity_relaxation'") != std::string::npos);
    // an unrelated key gets no suggestion
    const std::size_t line = report.find("unrelated_option");
    CHECK(line != std::string::npos);
    const std::string unrelatedLine = report.substr(line, report.find('\n', line) - line);
    CHECK(unrelatedLine.find("did you mean") == std::string::npos);
}

TEST(config_report_empty_when_all_used) {
    Config c = parse("a = 1\n");
    c.integer("a", 0);
    CHECK(c.unusedReport().empty());
}

TEST(config_audit_prints_on_scope_exit) {
    std::ostringstream out;
    {
        Config c = parse("typo_key = 1\n");
        mp::ConfigAudit audit(c, out);
        CHECK(out.str().empty());
    }
    CHECK(out.str().find("typo_key") != std::string::npos);
}

TEST(edit_distance_basic) {
    CHECK(mp::editDistance("", "") == 0);
    CHECK(mp::editDistance("abc", "") == 3);
    CHECK(mp::editDistance("kitten", "sitting") == 3);
    CHECK(mp::editDistance("velocty", "velocity") == 1);
}
