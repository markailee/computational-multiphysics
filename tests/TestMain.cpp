#include "TestHarness.hpp"

int main() {
    for (const auto& entry : mptest::Registry::entries()) {
        const int before = mptest::Registry::failures();
        try {
            entry.body();
        } catch (const std::exception& error) {
            mptest::fail(entry.name.c_str(), 0, std::string("unexpected exception: ") + error.what());
        }
        std::cout << (mptest::Registry::failures() == before ? "[ ok ] " : "[FAIL] ") << entry.name << '\n';
    }
    std::cout << mptest::Registry::failures() << " failed check(s)\n";
    return mptest::Registry::failures() == 0 ? 0 : 1;
}
