#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace mp {

// A solver (or sub-model) registers the variables that make up its restartable state once,
// at construction; capture()/apply() then snapshot and roll back all of them. This replaces
// the hand-written `saved*` member + save/restore line pairs, so a newly added field cannot be
// forgotten in only one of the two functions.
//
//   state_.track("T", temperature_.values());
//   ...
//   void saveState()    { state_.capture(); }
//   void restoreState() { state_.apply(); }
//
// Registered objects are referenced, not copied: the owner must not be copied or moved after
// registration (the registry itself is non-copyable, so the compiler enforces this for owners
// that hold it as a member and have not defined their own copy/move).
// apply() before the first capture() is a no-op.
class StateRegistry {
public:
    StateRegistry() = default;
    StateRegistry(const StateRegistry&) = delete;
    StateRegistry& operator=(const StateRegistry&) = delete;

    template <typename T>
    void track(std::string name, T& value) {
        slots_.push_back(std::make_unique<Slot<T>>(std::move(name), value));
    }

    void capture() {
        for (auto& slot : slots_) slot->capture();
        captured_ = true;
    }
    void apply() {
        if (!captured_) return;
        for (auto& slot : slots_) slot->apply();
    }

    bool captured() const { return captured_; }
    std::size_t size() const { return slots_.size(); }
    std::vector<std::string> names() const {
        std::vector<std::string> result;
        for (const auto& slot : slots_) result.push_back(slot->name());
        return result;
    }

private:
    class SlotBase {
    public:
        explicit SlotBase(std::string name) : name_(std::move(name)) {}
        virtual ~SlotBase() = default;
        virtual void capture() = 0;
        virtual void apply() = 0;
        const std::string& name() const { return name_; }

    private:
        std::string name_;
    };

    template <typename T>
    class Slot final : public SlotBase {
    public:
        Slot(std::string name, T& live) : SlotBase(std::move(name)), live_(&live) {}
        void capture() override { saved_ = *live_; }
        void apply() override { *live_ = saved_; }

    private:
        T* live_;
        T saved_{};
    };

    std::vector<std::unique_ptr<SlotBase>> slots_;
    bool captured_ = false;
};

} // namespace mp
