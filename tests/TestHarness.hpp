#pragma once

// Minimal dependency-free unit-test harness (one executable per test file).
//   TEST(name) { CHECK(cond); CHECK_NEAR(a, b, tol); CHECK_THROWS(expr); }
// main() is provided by TestMain.cpp; exit code is non-zero if any check failed.

#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace mptest {

struct Registry {
    struct Entry {
        std::string name;
        std::function<void()> body;
    };
    static std::vector<Entry>& entries() {
        static std::vector<Entry> value;
        return value;
    }
    static int& failures() {
        static int value = 0;
        return value;
    }
};

struct Registrar {
    Registrar(const char* name, std::function<void()> body) {
        Registry::entries().push_back({name, std::move(body)});
    }
};

inline void fail(const char* file, int line, const std::string& message) {
    ++Registry::failures();
    std::cerr << file << ':' << line << ": FAILED: " << message << '\n';
}

} // namespace mptest

#define TEST(name)                                                                  \
    static void test_##name();                                                      \
    static mptest::Registrar registrar_##name(#name, test_##name);                  \
    static void test_##name()

#define CHECK(condition)                                                            \
    do {                                                                            \
        if (!(condition)) mptest::fail(__FILE__, __LINE__, #condition);             \
    } while (0)

#define CHECK_NEAR(actual, expected, tolerance)                                     \
    do {                                                                            \
        const double a_ = (actual), e_ = (expected), t_ = (tolerance);              \
        if (!(std::abs(a_ - e_) <= t_)) {                                           \
            std::ostringstream m_;                                                  \
            m_.precision(17);                                                       \
            m_ << #actual << " = " << a_ << ", expected " << e_ << " +/- " << t_;   \
            mptest::fail(__FILE__, __LINE__, m_.str());                             \
        }                                                                           \
    } while (0)

#define CHECK_THROWS(expression)                                                    \
    do {                                                                            \
        bool thrown_ = false;                                                       \
        try {                                                                       \
            (void)(expression);                                                     \
        } catch (const std::exception&) {                                           \
            thrown_ = true;                                                         \
        }                                                                           \
        if (!thrown_) mptest::fail(__FILE__, __LINE__, "no exception: " #expression); \
    } while (0)
