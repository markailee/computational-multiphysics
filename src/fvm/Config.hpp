#pragma once

#include "mesh/Vector2.hpp"

#include <filesystem>
#include <istream>
#include <map>
#include <ostream>
#include <set>
#include <string>
#include <vector>

namespace mp {

class Config {
public:
    Config() = default;
    explicit Config(const std::filesystem::path& file);
    // Parse from a stream; `sourceName` is only used in messages.
    Config(std::istream& input, const std::string& sourceName);

    bool has(const std::string& key) const;
    std::string get(const std::string& key, const std::string& fallback) const;
    std::string require(const std::string& key) const;
    double number(const std::string& key, double fallback) const;
    int integer(const std::string& key, int fallback) const;
    bool boolean(const std::string& key, bool fallback) const;
    Vector2 vector(const std::string& key, const Vector2& fallback) const;

    // ---- Used-key tracking -------------------------------------------------
    // Every lookup (has/get/require/number/...) is recorded, including lookups of
    // keys that are absent. Keys present in the file that were never looked up
    // are almost always typos or options of a disabled module.
    std::vector<std::string> unusedKeys() const;
    // Keys that were looked up but are absent from the file (i.e. defaulted).
    std::vector<std::string> defaultedKeys() const;
    // Human-readable warning (empty when every key was used). Suggests the
    // closest defaulted key for each unused key ("did you mean ...?").
    std::string unusedReport() const;
    // Declare a key as intentionally ignored by this consumer (e.g. a sub-case file
    // whose `physics`/`output` are only meaningful when run stand-alone).
    void markUsed(const std::string& key) const;
    const std::string& source() const { return source_; }

private:
    const std::string* lookup(const std::string& key) const;
    void parse(std::istream& input);

    std::map<std::string, std::string> values_;
    std::string source_;
    mutable std::set<std::string> queried_;
    mutable std::set<std::string> used_;
};

// Prints Config::unusedReport() to `out` when it leaves scope normally.
// Place right after constructing a Config in a driver function.
class ConfigAudit {
public:
    explicit ConfigAudit(const Config& config, std::ostream& out);
    ~ConfigAudit();
    ConfigAudit(const ConfigAudit&) = delete;
    ConfigAudit& operator=(const ConfigAudit&) = delete;

private:
    const Config& config_;
    std::ostream& out_;
    int exceptionsAtEntry_;
};

// Levenshtein distance (used for "did you mean" hints; exposed for tests).
std::size_t editDistance(const std::string& a, const std::string& b);

std::string lowercase(std::string value);

} // namespace mp
