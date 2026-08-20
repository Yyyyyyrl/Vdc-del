#ifndef VDC_HERMITE_DATA_H
#define VDC_HERMITE_DATA_H

#include "vdc/mesh.h"
#include "vdc/result.h"

namespace vdc {

struct HermiteNormal {
    double x;
    double y;
    double z;
};

//! Supplies a surface normal at an isosurface/grid-edge intersection.
//!
//! The query point and returned normal are both expressed in the current
//! scalar grid's index-coordinate system.
class HermiteNormalSource {
  public:
    virtual ~HermiteNormalSource() = default;

    [[nodiscard]] virtual Result<HermiteNormal> normal_at(Point3d index_point) const = 0;
};

} // namespace vdc

#endif // VDC_HERMITE_DATA_H
