#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Point = std::array<float, 3>;
using Vector = std::array<double, 3>;
using Index = std::uint32_t;

Vector difference(const Point& a, const Point& b) {
    return {double(a[0]) - b[0], double(a[1]) - b[1], double(a[2]) - b[2]};
}

Vector cross(const Vector& a, const Vector& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

double dot(const Vector& a, const Vector& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Vector normal(const Point& a, const Point& b, const Point& c) {
    return cross(difference(b, a), difference(c, a));
}

Point interpolate(const Point& a, const Point& b, double t) {
    return {float(a[0] + t * (double(b[0]) - a[0])), float(a[1] + t * (double(b[1]) - a[1])),
            float(a[2] + t * (double(b[2]) - a[2]))};
}

struct PointHash {
    std::size_t operator()(const Point& p) const {
        std::size_t seed = 0;
        for (float x : p) {
            seed ^= std::hash<float>{}(x) + 0x9e3779b9u + (seed << 6) + (seed >> 2);
        }
        return seed;
    }
};

// Symmetric homogeneous matrix storing the sum of squared distances to face planes.
struct Quadric {
    std::array<double, 10> q{};

    void addPlane(const Vector& n, const Point& p) {
        const std::array<double, 4> plane{n[0], n[1], n[2], -(n[0] * p[0] + n[1] * p[1] + n[2] * p[2])};
        std::size_t entry = 0;
        for (std::size_t row = 0; row < 4; ++row) {
            for (std::size_t column = row; column < 4; ++column) {
                q[entry++] += plane[row] * plane[column];
            }
        }
    }

    Quadric operator+(const Quadric& other) const {
        Quadric sum;
        for (std::size_t i = 0; i < q.size(); ++i) {
            sum.q[i] = q[i] + other.q[i];
        }
        return sum;
    }

    double error(const Point& p) const {
        const auto [x, y, z] = p;
        return std::max(0.0, q[0]*x*x + 2*q[1]*x*y + 2*q[2]*x*z + 2*q[3]*x +
                                 q[4]*y*y + 2*q[5]*y*z + 2*q[6]*y + q[7]*z*z + 2*q[8]*z + q[9]);
    }

    double optimumAlong(const Point& a, const Point& b) const {
        const auto [dx, dy, dz] = difference(b, a);
        const Vector direction{q[0]*dx+q[1]*dy+q[2]*dz, q[1]*dx+q[4]*dy+q[5]*dz,
                               q[2]*dx+q[5]*dy+q[7]*dz};
        const double curvature = dot(direction, {dx, dy, dz});
        if (curvature < 1e-13) {
            return 0.5;
        }
        const double slope = dot(direction, {a[0], a[1], a[2]}) + q[3]*dx + q[6]*dy + q[8]*dz;
        return std::clamp(-slope / curvature, 0.0, 1.0);
    }
};

struct Vertex {
    Point position;
    Quadric quadric;
    std::vector<Index> faces;
    Index version = 0;
    bool pinned = false;
    bool base_rim = false;
    bool alive = true;
};

struct Triangle {
    std::array<Index, 3> vertices;
    bool alive = true;
};

struct Candidate {
    double error;
    Index a, b, version_a, version_b;
    double t;

    bool operator<(const Candidate& other) const {
        return error > other.error;
    }
};

class Mesh {
public:
    void read(const char* filename) {
        std::ifstream input(filename, std::ios::binary);
        input.seekg(80);
        std::uint32_t face_count = 0;
        input.read(reinterpret_cast<char*>(&face_count), sizeof(face_count));
        if (face_count == 0) {
            throw std::runtime_error("Input must be a nonempty binary STL");
        }
        vertices.reserve(face_count / 2 + 16);
        faces.reserve(face_count);
        std::unordered_map<Point, Index, PointHash> point_index;
        point_index.reserve(face_count / 2 + 16);
        for (Index face_index = 0; face_index < face_count; ++face_index) {
            std::array<float, 12> record{};
            std::uint16_t attributes = 0;
            input.read(reinterpret_cast<char*>(record.data()), sizeof(record));
            input.read(reinterpret_cast<char*>(&attributes), sizeof(attributes));
            if (!input) {
                throw std::runtime_error("Truncated STL file");
            }
            Triangle face{};
            for (std::size_t corner = 0; corner < 3; ++corner) {
                const std::size_t offset = 3 + 3 * corner;
                Point point{record[offset], record[offset + 1], record[offset + 2]};
                const auto [entry, is_new] = point_index.try_emplace(point, Index(vertices.size()));
                if (is_new) {
                    vertices.push_back(Vertex{point});
                }
                face.vertices[corner] = entry->second;
                vertices[entry->second].faces.push_back(face_index);
            }
            const auto [a, b, c] = face.vertices;
            const Point p = vertices[a].position;
            auto n = normal(p, vertices[b].position, vertices[c].position);
            const double length = std::sqrt(dot(n, n));
            if (length == 0) {
                throw std::runtime_error("Input contains a zero-area triangle");
            }
            for (auto& coord : n) {
                coord /= length;
            }
            const bool is_base_face = std::all_of(face.vertices.begin(), face.vertices.end(), [&](Index index) {
                return base(index);
            });
            for (Index index : face.vertices) {
                vertices[index].quadric.addPlane(n, p);
                vertices[index].base_rim |= base(index) && !is_base_face;
            }
            faces.push_back(face);
        }
        active_faces = face_count;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            auto [low, high] = std::minmax_element(vertices.begin(), vertices.end(), [axis](const Vertex& a, const Vertex& b) {
                return a.position[axis] < b.position[axis];
            });
            low->pinned = high->pinned = true;
        }
    }

    void decimate(Index target) {
        for (Index a = 0; a < vertices.size(); ++a) {
            for (Index b : neighbors(a)) {
                if (a < b) {
                    schedule(a, b);
                }
            }
        }
        while (active_faces > target && !queue.empty()) {
            const auto edge = queue.top();
            queue.pop();
            const auto [a, b] = std::pair{edge.a, edge.b};
            if (!vertices[a].alive || !vertices[b].alive || vertices[a].version != edge.version_a ||
                vertices[b].version != edge.version_b) {
                continue;
            }
            auto shared_faces = collectSharedFaces(a, b);
            if (!canMergeLinks(a, b, shared_faces)) {
                continue;
            }
            const Point point = interpolate(vertices[a].position, vertices[b].position, edge.t);
            if (!keepsFaces(a, b, point) || !keepsFaces(b, a, point)) {
                continue;
            }
            collapse(a, b, point, shared_faces);
        }
        std::cout << "Simplified to " << active_faces << " triangles\n";
    }

    void write(const char* filename) const {
        std::ofstream output(filename, std::ios::binary);
        const std::array<char, 80> header{"Speaking Stone 1:6 | millimeters"};
        output.write(header.data(), header.size());
        output.write(reinterpret_cast<const char*>(&active_faces), sizeof(active_faces));
        for (const Triangle& face : faces) {
            if (!face.alive) {
                continue;
            }
            const auto [a, b, c] = face.vertices;
            const auto& p = vertices[a].position;
            const auto& q = vertices[b].position;
            const auto& r = vertices[c].position;
            const auto n = normal(p, q, r);
            const double length = std::sqrt(dot(n, n));
            const std::array<float, 12> record{float(n[0]/length), float(n[1]/length), float(n[2]/length),
                                                p[0], p[1], p[2], q[0], q[1], q[2], r[0], r[1], r[2]};
            const std::uint16_t attributes = 0;
            output.write(reinterpret_cast<const char*>(record.data()), sizeof(record));
            output.write(reinterpret_cast<const char*>(&attributes), sizeof(attributes));
        }
        if (!output) {
            throw std::runtime_error("Could not write binary STL");
        }
    }

private:
    bool base(Index i) const {
        return vertices[i].position[2] == 0;
    }

    std::vector<Index> neighbors(Index a) const {
        std::vector<Index> result;
        result.reserve(vertices[a].faces.size() * 2);
        for (Index face : vertices[a].faces) {
            for (Index b : faces[face].vertices) {
                if (a != b) {
                    result.push_back(b);
                }
            }
        }
        std::sort(result.begin(), result.end());
        result.erase(std::unique(result.begin(), result.end()), result.end());
        return result;
    }

    void schedule(Index a, Index b) {
        const Vertex& u = vertices[a];
        const Vertex& v = vertices[b];
        if ((u.pinned && v.pinned) || base(a) != base(b)) {
            return;
        }
        const auto q = u.quadric + v.quadric;
        double t = q.optimumAlong(u.position, v.position);
        if (u.pinned || (u.base_rim && !v.base_rim)) {
            t = 0;
        } else if (v.pinned || (v.base_rim && !u.base_rim)) {
            t = 1;
        }
        const Point point = interpolate(u.position, v.position, t);
        const auto span = difference(u.position, v.position);
        queue.push({q.error(point) + 0.000001 * dot(span, span), a, b, u.version, v.version, t});
    }

    std::vector<Index> collectSharedFaces(Index a, Index b) const {
        std::vector<Index> result;
        result.reserve(2);
        for (Index face : vertices[a].faces) {
            const auto& corners = faces[face].vertices;
            if (std::find(corners.begin(), corners.end(), b) != corners.end()) {
                result.push_back(face);
            }
        }
        return result;
    }

    bool canMergeLinks(Index a, Index b, const std::vector<Index>& shared_faces) const {
        if (shared_faces.size() != 2) {
            return false;
        }
        const auto first = neighbors(a);
        const auto second = neighbors(b);
        std::array<Index, 3> intersection{};
        std::size_t count = 0;
        for (Index index : first) {
            if (std::binary_search(second.begin(), second.end(), index)) {
                intersection[count++] = index;
                if (count == 3) {
                    return false;
                }
            }
        }
        if (count != 2) {
            return false;
        }
        const auto has_opposite_link_edge = [&](Index index) {
            return std::any_of(vertices[index].faces.begin(), vertices[index].faces.end(), [&](Index face) {
                const auto& corners = faces[face].vertices;
                return std::find(corners.begin(), corners.end(), intersection[0]) != corners.end() &&
                       std::find(corners.begin(), corners.end(), intersection[1]) != corners.end();
            });
        };
        return !(has_opposite_link_edge(a) && has_opposite_link_edge(b));
    }

    bool keepsFaces(Index a, Index b, const Point& point) const {
        for (Index id : vertices[a].faces) {
            const auto& corners = faces[id].vertices;
            if (std::find(corners.begin(), corners.end(), b) != corners.end()) {
                continue;
            }
            std::array<Point, 3> initial{};
            std::array<Point, 3> evolved{};
            for (std::size_t i = 0; i < 3; ++i) {
                initial[i] = vertices[corners[i]].position;
                evolved[i] = corners[i] == a ? point : initial[i];
            }
            const auto old_normal = normal(initial[0], initial[1], initial[2]);
            const auto new_normal = normal(evolved[0], evolved[1], evolved[2]);
            const double old_size = dot(old_normal, old_normal);
            const double new_size = dot(new_normal, new_normal);
            if (new_size < 1e-16 || dot(old_normal, new_normal) < 0.50 * std::sqrt(old_size * new_size)) {
                return false;
            }
        }
        return true;
    }

    void collapse(Index a, Index b, const Point& point, const std::vector<Index>& shared_faces) {
        for (Index face : shared_faces) {
            faces[face].alive = false;
            for (Index index : faces[face].vertices) {
                auto& membership = vertices[index].faces;
                membership.erase(std::find(membership.begin(), membership.end(), face));
            }
        }
        active_faces -= Index(shared_faces.size());
        Vertex& keep = vertices[a];
        Vertex& remove = vertices[b];
        keep.position = point;
        keep.quadric = keep.quadric + remove.quadric;
        keep.pinned |= remove.pinned;
        keep.base_rim |= remove.base_rim;
        ++keep.version;
        remove.alive = false;
        for (Index face : remove.faces) {
            auto& corners = faces[face].vertices;
            *std::find(corners.begin(), corners.end(), b) = a;
            keep.faces.push_back(face);
        }
        remove.faces.clear();
        for (Index neighbor : neighbors(a)) {
            schedule(a, neighbor);
        }
    }

    std::vector<Vertex> vertices;
    std::vector<Triangle> faces;
    std::priority_queue<Candidate> queue;
    std::uint32_t active_faces = 0;
};

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: decimate_stone_test INPUT.stl OUTPUT.stl TARGET_TRIANGLES\n";
        return 2;
    }
    try {
        Mesh mesh;
        mesh.read(argv[1]);
        mesh.decimate(static_cast<Index>(std::stoul(argv[3])));
        mesh.write(argv[2]);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
