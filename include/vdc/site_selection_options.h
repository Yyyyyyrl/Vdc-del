#ifndef VDC_SITE_SELECTION_OPTIONS_H
#define VDC_SITE_SELECTION_OPTIONS_H

#include <array>
#include <vector>

namespace vdc {

struct SeparationRegion {
    std::array<double, 3> minimum{};
    std::array<double, 3> maximum{};
    double distance = 1.0;
};

struct SiteSelectionOptions {
    bool multiple_isovertices = true;
    bool position_sites_on_isosurface = true;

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
