#ifndef VDC_CYCLES_CYCLE_POSITIONS_H
#define VDC_CYCLES_CYCLE_POSITIONS_H

#include "cycles/cycle_types.h"
#include "vdc/mesh.h"

#include <cstddef>
#include <unordered_map>
#include <utility>
#include <vector>

namespace vdc::cycles {

struct CyclePosition {
    CycleAssignment assignment;
    Point3d position;
};

//! Contiguous cycle positions with a lookup index built only on demand.
class CyclePositions {
  public:
    using Entries = std::vector<CyclePosition>;

    [[nodiscard]] static CyclePositions from_unique_entries(Entries entries) {
        CyclePositions positions;
        positions.entries_ = std::move(entries);
        return positions;
    }

    void reserve(std::size_t count) {
        entries_.reserve(count);
        if (lookup_valid_) {
            lookup_.reserve(count);
        }
    }

    [[nodiscard]] bool insert(CycleAssignment assignment, Point3d position) {
        ensure_lookup();
        if (lookup_.find(assignment) != lookup_.end()) {
            return false;
        }
        const std::size_t index = entries_.size();
        entries_.push_back(CyclePosition{assignment, position});
        try {
            lookup_.emplace(assignment, index);
        } catch (...) {
            entries_.pop_back();
            throw;
        }
        return true;
    }

    [[nodiscard]] bool erase(CycleAssignment assignment) {
        ensure_lookup();
        const auto found = lookup_.find(assignment);
        if (found == lookup_.end()) {
            return false;
        }
        entries_.erase(entries_.begin() + static_cast<std::ptrdiff_t>(found->second));
        lookup_.clear();
        lookup_valid_ = false;
        return true;
    }

    [[nodiscard]] std::size_t size() const noexcept { return entries_.size(); }
    [[nodiscard]] bool empty() const noexcept { return entries_.empty(); }
    [[nodiscard]] const Entries &entries() const noexcept { return entries_; }

    [[nodiscard]] Point3d *find(CycleAssignment assignment) {
        ensure_lookup();
        const auto position = lookup_.find(assignment);
        return position == lookup_.end() ? nullptr : &entries_[position->second].position;
    }

    [[nodiscard]] const Point3d *find(CycleAssignment assignment) const {
        ensure_lookup();
        const auto position = lookup_.find(assignment);
        return position == lookup_.end() ? nullptr : &entries_[position->second].position;
    }

  private:
    void ensure_lookup() const {
        if (lookup_valid_) {
            return;
        }
        lookup_.clear();
        lookup_.reserve(entries_.size());
        for (std::size_t index = 0; index < entries_.size(); ++index) {
            lookup_.emplace(entries_[index].assignment, index);
        }
        lookup_valid_ = true;
    }

    Entries entries_;
    mutable std::unordered_map<CycleAssignment, std::size_t, CycleAssignmentHash> lookup_;
    mutable bool lookup_valid_ = false;
};

} // namespace vdc::cycles

#endif // VDC_CYCLES_CYCLE_POSITIONS_H
