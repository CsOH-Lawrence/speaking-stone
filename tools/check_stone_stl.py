"""Inspect the final STL as delivered, including edge incidence and volume."""

import argparse
from collections import Counter
from pathlib import Path
from struct import Struct

SIZE = Struct("<I")
TRIANGLE = Struct("<12fH")


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    ax, ay, az = a
    bx, by, bz = b
    return ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx


def subtract(a, b):
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def inspect(path, ignore_degenerate=False):
    data = path.read_bytes()
    faces = SIZE.unpack_from(data, 80)[0]
    assert len(data) == 84 + faces * TRIANGLE.size and faces > 0, "Invalid binary STL length"

    vertices = {}
    edges = {}
    parent = []
    low = [float("inf")] * 3
    high = [-float("inf")] * 3
    volume_times_six = 0.0
    degenerate = 0
    opposed_normals = 0
    planar_base = 0

    def vertex_id(point):
        index = vertices.get(point)
        if index is None:
            index = len(vertices)
            vertices[point] = index
            parent.append(index)
            for axis, value in enumerate(point):
                low[axis] = min(low[axis], value)
                high[axis] = max(high[axis], value)
        return index

    def root(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    # Each ordered edge contributes one count and one signed orientation.
    for triangle in TRIANGLE.iter_unpack(memoryview(data)[84:]):
        a, b, c = triangle[3:6], triangle[6:9], triangle[9:12]
        normal = cross(subtract(b, a), subtract(c, a))
        if dot(normal, normal) == 0:
            degenerate += 1
            if ignore_degenerate:
                continue
        if dot(normal, triangle[:3]) < 0:
            opposed_normals += 1
        volume_times_six += dot(a, cross(b, c))
        planar_base += a[2] == b[2] == c[2] == 0
        ia, ib, ic = map(vertex_id, (a, b, c))
        parent[root(ib)] = root(ia)
        parent[root(ic)] = root(ia)
        for source, destination in ((ia, ib), (ib, ic), (ic, ia)):
            low_id, high_id = min(source, destination), max(source, destination)
            edge_key = (low_id << 32) | high_id
            incidence, orientation = edges.get(edge_key, (0, 0))
            edges[edge_key] = incidence + 1, orientation + (1 if source < destination else -1)

    component_counts = Counter(root(i) for i in range(len(vertices)))
    components = len(component_counts)
    boundaries = Counter(incidence for incidence, _ in edges.values())
    flipped = sum(count == 2 and winding != 0 for count, winding in edges.values())
    chi = len(vertices) - len(edges) + faces - (degenerate if ignore_degenerate else 0)
    size = [round(hi - lo, 5) for lo, hi in zip(low, high)]
    stats = {
        "size_mm": size,
        "min_z_mm": low[2],
        "triangles": faces,
        "base_triangles": planar_base,
        "components": components,
        "edge_face_counts": dict(boundaries),
        "flipped_links": flipped,
        "opposed_stl_normals": opposed_normals,
        "degenerate_triangles": degenerate,
        "volume_mm3": round(volume_times_six / 6.0, 2),
        "surface_euler_characteristic": chi,
    }
    print(stats)
    if components > 1:
        component_bounds = {}
        for point, index in vertices.items():
            label = root(index)
            if label not in component_bounds:
                component_bounds[label] = list(point), list(point)
            component_low, component_high = component_bounds[label]
            for axis, value in enumerate(point):
                component_low[axis] = min(component_low[axis], value)
                component_high[axis] = max(component_high[axis], value)
        for label, count in component_counts.most_common():
            bounds = tuple(tuple(round(value, 4) for value in corner) for corner in component_bounds[label])
            print(f"Component with {count} vertices: {bounds}")
    assert components == 1, "STL is not one connected body"
    assert boundaries == {2: len(edges)} and flipped == 0, "STL is not closed and consistently wound"
    assert degenerate == 0 and opposed_normals == 0 and volume_times_six > 0
    assert planar_base and low[2] == 0, "Expected a planar build surface at Z=0"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("--ignore-degenerate", action="store_true")
    args = parser.parse_args()
    inspect(args.model, args.ignore_degenerate)
