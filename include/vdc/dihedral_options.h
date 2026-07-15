#ifndef VDC_DIHEDRAL_OPTIONS_H
#define VDC_DIHEDRAL_OPTIONS_H

namespace vdc {

struct DihedralOptions {
    bool flip_small_dihedral_cells = true;
    double angle_threshold_degrees = 5.0;
};

} // namespace vdc

#endif // VDC_DIHEDRAL_OPTIONS_H
