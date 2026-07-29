//! @file mesh_distance.cpp
//! @brief vdc-meshdist: sampled symmetric Hausdorff / mean distance between two OFF meshes.
//!
//! Samples points on the triangles of one mesh (barycentric lattice, level -sub)
//! and queries an AABB tree of the other mesh, in both directions. Reports the
//! one-sided sampled Hausdorff distances, their max (symmetric estimate), and
//! mean distances. Optional uniform scale per input aligns meshes generated on
//! grids of different resolution (e.g. -scale_b 0.125 for a 512^3 reference
//! compared against a 64^3 mesh).
//!
//! Usage: vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] meshA.off meshB.off

#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_triangle_primitive_3.h>
#include <CGAL/Simple_cartesian.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace vdc {
namespace {

using Kernel = CGAL::Simple_cartesian<double>;
using Point3 = Kernel::Point_3;
using Triangle3 = Kernel::Triangle_3;
using TriangleIterator = std::vector<Triangle3>::iterator;
using TrianglePrimitive = CGAL::AABB_triangle_primitive_3<Kernel, TriangleIterator>;
using TriangleTraits = CGAL::AABB_traits_3<Kernel, TrianglePrimitive>;
using TriangleTree = CGAL::AABB_tree<TriangleTraits>;

int parse_legacy_integer(const std::string &text) noexcept {
    try {
        return std::stoi(text);
    } catch (const std::exception &) {
        return 0;
    }
}

double parse_legacy_real(const std::string &text) noexcept {
    try {
        return std::stod(text);
    } catch (const std::exception &) {
        return 0.0;
    }
}

//! @brief Whitespace tokenizer over a stream that skips '#' comment lines.
class TokenReader {
  public:
    explicit TokenReader(std::istream &in) : in_(in) {}

    bool next(std::string &token) {
        while (true) {
            if (line_ >> token)
                return true;
            std::string raw;
            if (!std::getline(in_, raw))
                return false;
            const size_t hash = raw.find('#');
            if (hash != std::string::npos)
                raw.erase(hash);
            line_.clear();
            line_.str(raw);
        }
    }

    template <typename T> bool next_value(T &value) {
        std::string token;
        if (!next(token))
            return false;
        std::istringstream conv(token);
        return static_cast<bool>(conv >> value);
    }

  private:
    std::istream &in_;
    std::istringstream line_;
};

//! @brief Minimal OFF reader; skips comments, fan-triangulates polygons with > 3 vertices.
bool read_off_triangles(const std::string &filename, double scale,
                        std::vector<Triangle3> &triangles) {
    std::ifstream in(filename);
    if (!in) {
        std::cerr << "Error: cannot open " << filename << "\n";
        return false;
    }

    TokenReader reader(in);
    std::string token;
    if (!reader.next(token)) {
        std::cerr << "Error: empty file " << filename << "\n";
        return false;
    }
    if (token != "OFF") {
        std::cerr << "Error: " << filename << " is not an OFF file (header '" << token << "')\n";
        return false;
    }

    size_t nv = 0, nf = 0, ne = 0;
    if (!reader.next_value(nv) || !reader.next_value(nf) || !reader.next_value(ne) || nv == 0) {
        std::cerr << "Error: bad OFF counts in " << filename << "\n";
        return false;
    }

    std::vector<Point3> vertices;
    vertices.reserve(nv);
    for (size_t i = 0; i < nv; ++i) {
        double x, y, z;
        if (!reader.next_value(x) || !reader.next_value(y) || !reader.next_value(z)) {
            std::cerr << "Error: truncated vertex list in " << filename << "\n";
            return false;
        }
        vertices.emplace_back(x * scale, y * scale, z * scale);
    }

    triangles.reserve(triangles.size() + nf);
    for (size_t f = 0; f < nf; ++f) {
        size_t k = 0;
        if (!reader.next_value(k) || k < 3) {
            std::cerr << "Error: bad face record " << f << " in " << filename << "\n";
            return false;
        }
        std::vector<size_t> idx(k);
        for (size_t j = 0; j < k; ++j) {
            if (!reader.next_value(idx[j]) || idx[j] >= vertices.size()) {
                std::cerr << "Error: bad vertex index in face " << f << " of " << filename << "\n";
                return false;
            }
        }
        for (size_t j = 1; j + 1 < k; ++j) {
            const Triangle3 t(vertices[idx[0]], vertices[idx[j]], vertices[idx[j + 1]]);
            if (!t.is_degenerate()) {
                triangles.push_back(t);
            }
        }
    }
    return true;
}

struct DirectedResult {
    double hausdorff = 0.0;
    double mean = 0.0;
    size_t samples = 0;
};

// ---------------------------------------------------------------------------
// Implicit-surface mode: exact analytic level sets as the reference surface.
// ---------------------------------------------------------------------------

enum class ImplicitKind { None, Sphere, Torus, Plane };

struct ImplicitSurface {
    ImplicitKind kind = ImplicitKind::None;
    // sphere: center + radius. torus: center, major radius R (tube-center
    // circle in the z = cz plane), minor radius r. plane: unit normal +
    // offset with n.p = offset.
    double cx = 0.0, cy = 0.0, cz = 0.0;
    double radius = 0.0;
    double major_radius = 0.0;
    double nx = 0.0, ny = 0.0, nz = 1.0, offset = 0.0;
};

//! Exact Euclidean distance from a point to the analytic surface.
double implicit_distance(const ImplicitSurface &surface, const Point3 &p) {
    switch (surface.kind) {
    case ImplicitKind::Sphere: {
        const double dx = p.x() - surface.cx;
        const double dy = p.y() - surface.cy;
        const double dz = p.z() - surface.cz;
        return std::fabs(std::sqrt(dx * dx + dy * dy + dz * dz) - surface.radius);
    }
    case ImplicitKind::Torus: {
        const double dx = p.x() - surface.cx;
        const double dy = p.y() - surface.cy;
        const double dz = p.z() - surface.cz;
        const double ring = std::sqrt(dx * dx + dy * dy) - surface.major_radius;
        return std::fabs(std::sqrt(ring * ring + dz * dz) - surface.radius);
    }
    case ImplicitKind::Plane:
        return std::fabs(surface.nx * p.x() + surface.ny * p.y() + surface.nz * p.z() -
                         surface.offset);
    case ImplicitKind::None:
        break;
    }
    return 0.0;
}

//! Sample triangles of A on the barycentric lattice against the analytic surface.
DirectedResult directed_distance_to_implicit(const std::vector<Triangle3> &from_triangles,
                                             const ImplicitSurface &surface, int sub) {
    DirectedResult r;
    double sum = 0.0;
    const double n = static_cast<double>(sub);
    for (const Triangle3 &triangle : from_triangles) {
        for (int i = 0; i <= sub; ++i) {
            for (int j = 0; j <= sub - i; ++j) {
                const double a = i / n;
                const double b = j / n;
                const double c = 1.0 - a - b;
                const Point3 p(a * triangle[0].x() + b * triangle[1].x() + c * triangle[2].x(),
                               a * triangle[0].y() + b * triangle[1].y() + c * triangle[2].y(),
                               a * triangle[0].z() + b * triangle[1].z() + c * triangle[2].z());
                const double d = implicit_distance(surface, p);
                if (d > r.hausdorff)
                    r.hausdorff = d;
                sum += d;
                r.samples++;
            }
        }
    }
    r.mean = (r.samples > 0) ? sum / static_cast<double>(r.samples) : 0.0;
    return r;
}

//! Sample the analytic surface parametrically and query the mesh AABB tree.
//! For planes the sample patch covers the mesh bounding box projected onto
//! the plane (an infinite plane has no canonical parametric domain).
DirectedResult directed_distance_from_implicit(const ImplicitSurface &surface,
                                               const std::vector<Triangle3> &mesh_triangles,
                                               const TriangleTree &mesh_tree, int samples) {
    DirectedResult r;
    double sum = 0.0;
    const double two_pi = 6.283185307179586476925287;
    const auto add = [&](const Point3 &p) {
        const double d = std::sqrt(mesh_tree.squared_distance(p));
        if (d > r.hausdorff)
            r.hausdorff = d;
        sum += d;
        r.samples++;
    };

    switch (surface.kind) {
    case ImplicitKind::Sphere:
        for (int i = 0; i <= samples; ++i) {
            const double theta = 3.14159265358979323846 * i / samples;
            for (int j = 0; j < 2 * samples; ++j) {
                const double phi = two_pi * j / (2.0 * samples);
                add(Point3(surface.cx + surface.radius * std::sin(theta) * std::cos(phi),
                           surface.cy + surface.radius * std::sin(theta) * std::sin(phi),
                           surface.cz + surface.radius * std::cos(theta)));
            }
        }
        break;
    case ImplicitKind::Torus:
        for (int i = 0; i < samples; ++i) {
            const double u = two_pi * i / samples;
            for (int j = 0; j < samples; ++j) {
                const double v = two_pi * j / samples;
                const double ring = surface.major_radius + surface.radius * std::cos(v);
                add(Point3(surface.cx + ring * std::cos(u), surface.cy + ring * std::sin(u),
                           surface.cz + surface.radius * std::sin(v)));
            }
        }
        break;
    case ImplicitKind::Plane: {
        double lo[3] = {0.0, 0.0, 0.0};
        double hi[3] = {0.0, 0.0, 0.0};
        bool first = true;
        for (const Triangle3 &triangle : mesh_triangles) {
            for (int corner = 0; corner < 3; ++corner) {
                const Point3 &p = triangle[corner];
                const double coords[3] = {p.x(), p.y(), p.z()};
                for (int axis = 0; axis < 3; ++axis) {
                    lo[axis] = first ? coords[axis] : std::min(lo[axis], coords[axis]);
                    hi[axis] = first ? coords[axis] : std::max(hi[axis], coords[axis]);
                }
                first = false;
            }
        }
        // Orthonormal in-plane basis from any vector not parallel to n.
        const double ax = std::fabs(surface.nx) < 0.9 ? 1.0 : 0.0;
        const double ay = std::fabs(surface.nx) < 0.9 ? 0.0 : 1.0;
        double e1x = ay * surface.nz - 0.0 * surface.ny;
        double e1y = 0.0 * surface.nx - ax * surface.nz;
        double e1z = ax * surface.ny - ay * surface.nx;
        const double e1_len = std::sqrt(e1x * e1x + e1y * e1y + e1z * e1z);
        e1x /= e1_len;
        e1y /= e1_len;
        e1z /= e1_len;
        const double e2x = surface.ny * e1z - surface.nz * e1y;
        const double e2y = surface.nz * e1x - surface.nx * e1z;
        const double e2z = surface.nx * e1y - surface.ny * e1x;
        const double ox = surface.nx * surface.offset;
        const double oy = surface.ny * surface.offset;
        const double oz = surface.nz * surface.offset;
        double u_min = 0.0, u_max = 0.0, v_min = 0.0, v_max = 0.0;
        bool first_corner = true;
        for (int corner = 0; corner < 8; ++corner) {
            const double px = (corner & 1) != 0 ? hi[0] : lo[0];
            const double py = (corner & 2) != 0 ? hi[1] : lo[1];
            const double pz = (corner & 4) != 0 ? hi[2] : lo[2];
            const double u = (px - ox) * e1x + (py - oy) * e1y + (pz - oz) * e1z;
            const double v = (px - ox) * e2x + (py - oy) * e2y + (pz - oz) * e2z;
            u_min = first_corner ? u : std::min(u_min, u);
            u_max = first_corner ? u : std::max(u_max, u);
            v_min = first_corner ? v : std::min(v_min, v);
            v_max = first_corner ? v : std::max(v_max, v);
            first_corner = false;
        }
        for (int i = 0; i <= samples; ++i) {
            const double u = u_min + (u_max - u_min) * i / samples;
            for (int j = 0; j <= samples; ++j) {
                const double v = v_min + (v_max - v_min) * j / samples;
                add(Point3(ox + u * e1x + v * e2x, oy + u * e1y + v * e2y,
                           oz + u * e1z + v * e2z));
            }
        }
        break;
    }
    case ImplicitKind::None:
        break;
    }
    r.mean = (r.samples > 0) ? sum / static_cast<double>(r.samples) : 0.0;
    return r;
}

//! @brief Sample triangles of A on a barycentric lattice and query distance to tree(B).
DirectedResult directed_distance(const std::vector<Triangle3> &from_triangles,
                                 const TriangleTree &to_tree, int sub) {
    DirectedResult r;
    double sum = 0.0;
    const double n = static_cast<double>(sub);
    for (const Triangle3 &triangle : from_triangles) {
        for (int i = 0; i <= sub; ++i) {
            for (int j = 0; j <= sub - i; ++j) {
                const double a = i / n;
                const double b = j / n;
                const double c = 1.0 - a - b;
                const Point3 p(a * triangle[0].x() + b * triangle[1].x() + c * triangle[2].x(),
                               a * triangle[0].y() + b * triangle[1].y() + c * triangle[2].y(),
                               a * triangle[0].z() + b * triangle[1].z() + c * triangle[2].z());
                const double d = std::sqrt(to_tree.squared_distance(p));
                if (d > r.hausdorff)
                    r.hausdorff = d;
                sum += d;
                r.samples++;
            }
        }
    }
    r.mean = (r.samples > 0) ? sum / static_cast<double>(r.samples) : 0.0;
    return r;
}

} // namespace

int run_mesh_distance(int argc, char *argv[]) {
    int sub = 3;
    int implicit_samples = 64;
    double scale_a = 1.0, scale_b = 1.0;
    bool terse = false;
    ImplicitSurface surface;
    std::vector<std::string> files;

    const auto take_reals = [&](int &i, int count, double *out) {
        for (int k = 0; k < count; ++k) {
            if (i + 1 >= argc) {
                return false;
            }
            out[k] = parse_legacy_real(argv[++i]);
        }
        return true;
    };

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-sub" && i + 1 < argc) {
            sub = std::max(1, parse_legacy_integer(argv[++i]));
        } else if (arg == "-scale_a" && i + 1 < argc) {
            scale_a = parse_legacy_real(argv[++i]);
        } else if (arg == "-scale_b" && i + 1 < argc) {
            scale_b = parse_legacy_real(argv[++i]);
        } else if (arg == "-impl_samples" && i + 1 < argc) {
            implicit_samples = std::max(2, parse_legacy_integer(argv[++i]));
        } else if (arg == "-implicit" && i + 1 < argc) {
            const std::string kind = argv[++i];
            if (kind == "sphere") {
                double p[4];
                if (!take_reals(i, 4, p) || p[3] <= 0.0) {
                    std::cerr << "Error: -implicit sphere requires cx cy cz r (r > 0).\n";
                    return 1;
                }
                surface.kind = ImplicitKind::Sphere;
                surface.cx = p[0];
                surface.cy = p[1];
                surface.cz = p[2];
                surface.radius = p[3];
            } else if (kind == "torus") {
                double p[5];
                if (!take_reals(i, 5, p) || p[3] <= 0.0 || p[4] <= 0.0) {
                    std::cerr << "Error: -implicit torus requires cx cy cz R r (R, r > 0); the "
                                 "tube-center circle lies in the z = cz plane.\n";
                    return 1;
                }
                surface.kind = ImplicitKind::Torus;
                surface.cx = p[0];
                surface.cy = p[1];
                surface.cz = p[2];
                surface.major_radius = p[3];
                surface.radius = p[4];
            } else if (kind == "plane") {
                double p[4];
                if (!take_reals(i, 4, p)) {
                    std::cerr << "Error: -implicit plane requires nx ny nz d (with n.p = d).\n";
                    return 1;
                }
                const double length = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
                if (length <= 0.0) {
                    std::cerr << "Error: -implicit plane normal must be nonzero.\n";
                    return 1;
                }
                surface.kind = ImplicitKind::Plane;
                surface.nx = p[0] / length;
                surface.ny = p[1] / length;
                surface.nz = p[2] / length;
                surface.offset = p[3] / length;
            } else {
                std::cerr << "Error: unknown implicit surface kind '" << kind
                          << "' (expected sphere, torus, or plane).\n";
                return 1;
            }
        } else if (arg == "-terse") {
            terse = true;
        } else if (arg == "-help") {
            std::cout
                << "Usage: vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] meshA.off "
                   "meshB.off\n"
                << "       vdc-meshdist -implicit KIND PARAMS [-sub L] [-impl_samples N] "
                   "[-scale_a S] [-terse] meshA.off\n"
                << "  -sub L      Barycentric sampling lattice level per triangle (default: 3).\n"
                << "  -scale_a S  Multiply mesh A vertex coordinates by S (default: 1).\n"
                << "  -scale_b S  Multiply mesh B vertex coordinates by S (default: 1).\n"
                << "  -implicit sphere cx cy cz r     Analytic sphere reference surface.\n"
                << "  -implicit torus cx cy cz R r    Analytic z-axis torus reference surface.\n"
                << "  -implicit plane nx ny nz d      Analytic plane (n.p = d) reference.\n"
                << "  -impl_samples N  Parametric samples per angle/axis for the reverse\n"
                << "                   (surface-to-mesh) direction (default: 64).\n"
                << "  -terse      Print a single CSV line: hausdorff,meanAB,meanBA\n";
            return 0;
        } else if (!arg.empty() && arg[0] == '-') {
            std::cerr << "Unknown option: " << arg << "\n";
            return 1;
        } else {
            files.push_back(arg);
        }
    }

    if (surface.kind != ImplicitKind::None) {
        if (files.size() != 1) {
            std::cerr << "Usage: vdc-meshdist -implicit KIND PARAMS [-sub L] [-impl_samples N] "
                         "[-scale_a S] [-terse] meshA.off\n";
            return 1;
        }
        std::vector<Triangle3> triangles_a;
        if (!read_off_triangles(files[0], scale_a, triangles_a))
            return 1;
        if (triangles_a.empty()) {
            std::cerr << "Error: empty mesh (A: 0 tris)\n";
            return 1;
        }
        TriangleTree tree_a(triangles_a.begin(), triangles_a.end());
        tree_a.accelerate_distance_queries();

        const DirectedResult as = directed_distance_to_implicit(triangles_a, surface, sub);
        const DirectedResult sa =
            directed_distance_from_implicit(surface, triangles_a, tree_a, implicit_samples);
        const double h = std::max(as.hausdorff, sa.hausdorff);

        if (terse) {
            std::cout << h << "," << as.mean << "," << sa.mean << "\n";
        } else {
            std::cout << "A: " << files[0] << " (" << triangles_a.size() << " triangles, scale "
                      << scale_a << ")\n";
            std::cout << "S: analytic implicit surface\n";
            std::cout << "Sampling: lattice level " << sub << " (" << as.samples
                      << " mesh samples), parametric " << implicit_samples << " (" << sa.samples
                      << " surface samples)\n";
            std::cout << "H(A->S): " << as.hausdorff << "   mean: " << as.mean << "\n";
            std::cout << "H(S->A): " << sa.hausdorff << "   mean: " << sa.mean << "\n";
            std::cout << "Symmetric Hausdorff (sampled): " << h << "\n";
        }
        return 0;
    }

    if (files.size() != 2) {
        std::cerr << "Usage: vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] meshA.off "
                     "meshB.off\n";
        return 1;
    }

    std::vector<Triangle3> triangles_a;
    std::vector<Triangle3> triangles_b;
    if (!read_off_triangles(files[0], scale_a, triangles_a))
        return 1;
    if (!read_off_triangles(files[1], scale_b, triangles_b))
        return 1;
    if (triangles_a.empty() || triangles_b.empty()) {
        std::cerr << "Error: empty mesh (A: " << triangles_a.size()
                  << " tris, B: " << triangles_b.size() << " tris)\n";
        return 1;
    }

    TriangleTree tree_a(triangles_a.begin(), triangles_a.end());
    tree_a.accelerate_distance_queries();
    TriangleTree tree_b(triangles_b.begin(), triangles_b.end());
    tree_b.accelerate_distance_queries();

    const DirectedResult ab = directed_distance(triangles_a, tree_b, sub);
    const DirectedResult ba = directed_distance(triangles_b, tree_a, sub);
    const double h = std::max(ab.hausdorff, ba.hausdorff);

    if (terse) {
        std::cout << h << "," << ab.mean << "," << ba.mean << "\n";
    } else {
        std::cout << "A: " << files[0] << " (" << triangles_a.size() << " triangles, scale "
                  << scale_a << ")\n";
        std::cout << "B: " << files[1] << " (" << triangles_b.size() << " triangles, scale "
                  << scale_b << ")\n";
        std::cout << "Sampling lattice level: " << sub << " (" << ab.samples << " / " << ba.samples
                  << " samples)\n";
        std::cout << "H(A->B): " << ab.hausdorff << "   mean: " << ab.mean << "\n";
        std::cout << "H(B->A): " << ba.hausdorff << "   mean: " << ba.mean << "\n";
        std::cout << "Symmetric Hausdorff (sampled): " << h << "\n";
    }
    return 0;
}

} // namespace vdc

int main(int argc, char *argv[]) { return vdc::run_mesh_distance(argc, argv); }
