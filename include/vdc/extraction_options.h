#ifndef VDC_EXTRACTION_OPTIONS_H
#define VDC_EXTRACTION_OPTIONS_H

#include "vdc/cycle_options.h"
#include "vdc/dihedral_options.h"
#include "vdc/refinement_options.h"
#include "vdc/site_selection_options.h"

namespace vdc {

struct ExtractionOptions {
    double isovalue = 0.0;
    int supersample_factor = 1;
    SiteSelectionOptions site_selection;
    RefinementOptions refinement;
    CycleOptions cycles;
    DihedralOptions dihedral;
};

} // namespace vdc

#endif // VDC_EXTRACTION_OPTIONS_H
