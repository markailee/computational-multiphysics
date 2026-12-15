#include "fvm/Config.hpp"

#include <algorithm>
#include <cctype>
#include <exception>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace mp {
namespace {

std::string trim(const std::string& value) {
    const auto first = std::find_if_not(value.begin(), value.end(), [](unsigned char c) { return std::isspace(c); });
    const auto last = std::find_if_not(value.rbegin(), value.rend(), [](unsigned char c) { return std::isspace(c); }).base();
    if (first >= last) return {};
    return std::string(first, last);
}

} // namespace

std::string lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) { return std::tolower(c); });
    return value;
}

Config::Config(const std::filesystem::path& file) : source_(file.string()) {
    std::ifstream input(file);
    if (!input) throw std::runtime_error("Cannot open case configuration: " + file.string());
    parse(input);
}

Config::Config(std::istream& input, const std::string& sourceName) : source_(sourceName) {
    parse(input);
}

void Config::parse(std::istream& input) {
    std::string section;
    std::string line;
    int lineNumber = 0;
    while (std::getline(input, line)) {
        ++lineNumber;
        const std::size_t comment = line.find('#');
        if (comment != std::string::npos) line.erase(comment);
        line = trim(line);
        if (line.empty()) continue;
        if (line.front() == '[' && line.back() == ']') {
            section = trim(line.substr(1, line.size() - 2));
            continue;
        }
        const std::size_t equals = line.find('=');
        if (equals == std::string::npos) {
            throw std::runtime_error("Invalid configuration line " + std::to_string(lineNumber) + " in " + source_);
        }
        const std::string key = trim(line.substr(0, equals));
        std::string value = trim(line.substr(equals + 1));
        if (value.size() >= 2 && value.front() == '"' && value.back() == '"') {
            value = value.substr(1, value.size() - 2);
        }
        values_[section.empty() ? key : section + "." + key] = value;
    }
}

const std::string* Config::lookup(const std::string& key) const {
    queried_.insert(key);
    const auto iterator = values_.find(key);
    if (iterator == values_.end()) return nullptr;
    used_.insert(key);
    return &iterator->second;
}

void Config::markUsed(const std::string& key) const {
    queried_.insert(key);
    if (values_.find(key) != values_.end()) used_.insert(key);
}

bool Config::has(const std::string& key) const {
    return lookup(key) != nullptr;
}

std::string Config::get(const std::string& key, const std::string& fallback) const {
    const std::string* value = lookup(key);
    return value == nullptr ? fallback : *value;
}

std::string Config::require(const std::string& key) const {
    const std::string* value = lookup(key);
    if (value == nullptr) throw std::runtime_error("Missing required case setting: " + key);
    return *value;
}

double Config::number(const std::string& key, double fallback) const {
    if (!has(key)) return fallback;
    std::istringstream input(require(key));
    double value = 0.0;
    input >> value;
    if (!input || !input.eof()) throw std::runtime_error("Expected a number for setting: " + key);
    return value;
}

int Config::integer(const std::string& key, int fallback) const {
    if (!has(key)) return fallback;
    std::istringstream input(require(key));
    int value = 0;
    input >> value;
    if (!input || !input.eof()) throw std::runtime_error("Expected an integer for setting: " + key);
    return value;
}

bool Config::boolean(const std::string& key, bool fallback) const {
    const std::string value = lowercase(get(key, fallback ? "true" : "false"));
    if (value == "true" || value == "yes" || value == "1" || value == "on") return true;
    if (value == "false" || value == "no" || value == "0" || value == "off") return false;
    throw std::runtime_error("Expected a Boolean for setting: " + key);
}

Vector2 Config::vector(const std::string& key, const Vector2& fallback) const {
    if (!has(key)) return fallback;
    std::istringstream input(require(key));
    Vector2 value;
    input >> value;
    if (!input) throw std::runtime_error("Expected two components for setting: " + key);
    return value;
}

std::size_t editDistance(const std::string& a, const std::string& b) {
    std::vector<std::size_t> previous(b.size() + 1), current(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) previous[j] = j;
    for (std::size_t i = 1; i <= a.size(); ++i) {
        current[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j) {
            const std::size_t substitution = previous[j - 1] + (a[i - 1] == b[j - 1] ? 0 : 1);
            current[j] = std::min({previous[j] + 1, current[j - 1] + 1, substitution});
        }
        std::swap(previous, current);
    }
    return previous[b.size()];
}

std::vector<std::string> Config::unusedKeys() const {
    std::vector<std::string> keys;
    for (const auto& entry : values_) {
        if (used_.find(entry.first) == used_.end()) keys.push_back(entry.first);
    }
    return keys;
}

std::vector<std::string> Config::defaultedKeys() const {
    std::vector<std::string> keys;
    for (const std::string& key : queried_) {
        if (values_.find(key) == values_.end()) keys.push_back(key);
    }
    return keys;
}

std::string Config::unusedReport() const {
    const std::vector<std::string> unused = unusedKeys();
    if (unused.empty()) return {};
    const std::vector<std::string> defaulted = defaultedKeys();
    std::ostringstream message;
    message << "Warning: " << unused.size() << " setting(s) in " << source_
            << " were never read in this run (typo, or option of a disabled module):\n";
    for (const std::string& key : unused) {
        message << "  " << key;
        const std::string* best = nullptr;
        std::size_t bestDistance = 0;
        for (const std::string& candidate : defaulted) {
            const std::size_t distance = editDistance(key, candidate);
            if (best == nullptr || distance < bestDistance) {
                best = &candidate;
                bestDistance = distance;
            }
        }
        const std::size_t limit = std::max<std::size_t>(2, key.size() / 5);
        if (best != nullptr && bestDistance <= limit) message << "   (did you mean '" << *best << "'?)";
        message << '\n';
    }
    return message.str();
}

ConfigAudit::ConfigAudit(const Config& config, std::ostream& out)
    : config_(config), out_(out), exceptionsAtEntry_(std::uncaught_exceptions()) {}

ConfigAudit::~ConfigAudit() {
    if (std::uncaught_exceptions() > exceptionsAtEntry_) return;
    const std::string report = config_.unusedReport();
    if (!report.empty()) out_ << report;
}

} // namespace mp
