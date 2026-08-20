#ifndef VDC_SITE_SELECTION_OPTIONS_H
#define VDC_SITE_SELECTION_OPTIONS_H

#include <array>
#include <vector>

namespace vdc {

enum class SitePlacement {
    IsoCrossingCentroid,
    GridCubeCenter,
    HermiteQef,
};

struct SeparationRegion {
    std::array<double, 3> minimum{};
    std::array<double, 3> maximum{};
    double distance = 1.0;
};

struct SiteSelectionOptions {
    bool multiple_isovertices = true;
    SitePlacement placement = SitePlacement::IsoCrossingCentroid;

    bool legacy_separation_enabled = false;
    int legacy_separation_distance = 1;
    int legacy_separation_splits = 0;

    bool maximal_separation_enabled = false;
    double maximal_separation_distance = 1.0;
    int subdivision = 0;
    std::vector<SeparationRegion> regions;
};

} // namespace vdc

#endif // VDC_SITE_SELECTION_OPTIONS_H
