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
    double scale_a = 1.0, scale_b = 1.0;
    bool terse = false;
    std::vector<std::string> files;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-sub" && i + 1 < argc) {
            sub = std::max(1, parse_legacy_integer(argv[++i]));
        } else if (arg == "-scale_a" && i + 1 < argc) {
            scale_a = parse_legacy_real(argv[++i]);
        } else if (arg == "-scale_b" && i + 1 < argc) {
            scale_b = parse_legacy_real(argv[++i]);
        } else if (arg == "-terse") {
            terse = true;
        } else if (arg == "-help") {
            std::cout
                << "Usage: vdc-meshdist [-sub L] [-scale_a S] [-scale_b S] [-terse] meshA.off "
                   "meshB.off\n"
                << "  -sub L      Barycentric sampling lattice level per triangle (default: 3).\n"
                << "  -scale_a S  Multiply mesh A vertex coordinates by S (default: 1).\n"
                << "  -scale_b S  Multiply mesh B vertex coordinates by S (default: 1).\n"
                << "  -terse      Print a single CSV line: hausdorff,meanAB,meanBA\n";
            return 0;
        } else if (!arg.empty() && arg[0] == '-') {
            std::cerr << "Unknown option: " << arg << "\n";
            return 1;
        } else {
            files.push_back(arg);
        }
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
