"""Fit a bottom closure against cross-sections of the delivered small stone."""
import argparse
import math
import struct
from pathlib import Path

TRI = struct.Struct('<12fH')
ANGLES = 360
CENTER = (-0.5, -1.2)


def extract_segments(z, records):
    segments = []
    for tri in TRI.iter_unpack(records):
        points = (tri[3:6], tri[6:9], tri[9:12])
        if not min(p[2] for p in points) <= z < max(p[2] for p in points):
            continue
        hits = []
        for a, b in zip(points, points[1:] + points[:1]):
            if (a[2] <= z < b[2]) or (b[2] <= z < a[2]):
                t = (z - a[2]) / (b[2] - a[2])
                hits.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
        if len(hits) == 2:
            segments.append(hits)
    return segments


def ray_radius(theta, segments):
    ux, uy = math.cos(theta), math.sin(theta)
    hits = []
    for a, b in segments:
        dx, dy = b[0] - a[0], b[1] - a[1]
        ax, ay = a[0] - CENTER[0], a[1] - CENTER[1]
        determinant = ux * dy - uy * dx
        if abs(determinant) < 1e-10:
            continue
        radius = (ax * dy - ay * dx) / determinant
        fraction = (ax * uy - ay * ux) / determinant
        if radius > 0 and -1e-8 <= fraction <= 1 + 1e-8:
            hits.append(radius)
    return min(hits)


def read_profiles(source):
    data = source.read_bytes()
    if len(data) < 84 or len(data) != 84 + TRI.size * struct.unpack_from('<I', data, 80)[0]:
        raise ValueError('Expected a binary STL file')
    records = memoryview(data)[84:]
    profiles = []
    heights = [0.001] + [i * .2 for i in range(1, 24)]
    for height in heights:
        segments = extract_segments(height, records)
        radii = [ray_radius(i * 2 * math.pi / ANGLES, segments) for i in range(ANGLES)]
        profiles.append(radii)
    return heights, profiles


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def write_stl(path, triangles):
    records = bytearray()
    for a, b, c in triangles:
        n = cross(tuple(b[i]-a[i] for i in range(3)), tuple(c[i]-a[i] for i in range(3)))
        length = math.sqrt(sum(value*value for value in n))
        assert length > 1e-10
        n = tuple(value/length for value in n)
        records.extend(TRI.pack(*n, *a, *b, *c, 0))
    path.write_bytes(b'Small speaking stone bottom cover - mm'.ljust(80,b'\0') + struct.pack('<I',len(triangles)) + records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Small stone binary STL")
    parser.add_argument("output", type=Path, help="Output cap STL")
    args = parser.parse_args()
    heights, profiles = read_profiles(args.source)
    envelope = [min(p[i] for p,z in zip(profiles,heights) if z<=4.201) for i in range(ANGLES)]
    flange_r = [r+1.10 for r in profiles[0]]
    outer_r = [r-.28 for r in envelope]
    inner_r = [r-1.08 for r in envelope]

    def ring(radii,z):
        return [(CENTER[0]+r*math.cos(i*math.pi/180), CENTER[1]+r*math.sin(i*math.pi/180),z) for i,r in enumerate(radii)]

    flange_bottom = ring(flange_r,0)
    flange_top = ring(flange_r,1.2)
    skirt_root = ring(outer_r,1.2)
    inner_root = ring(inner_r,1.2)
    triangles=[]

    def quad(a,b,c,d):
        triangles.extend(((a,b,c),(a,c,d)))

    def kind(index):
        midpoint=index+.5
        distance=min(abs((midpoint-center+180)%360-180) for center in (0,90,180,270))
        return 'tab' if distance<10 else 'gap' if distance<14 else 'collar'

    states=[kind(i) for i in range(ANGLES)]
    tab_levels=[(0,0),(.8,0),(2.8,.38),(3.5,.38),(4.2,-.30)]
    collar_levels=[(0,0),(.8,0),(1.2,-.20)]
    surfaces={}
    for name,levels in (('tab',tab_levels),('collar',collar_levels)):
        surfaces[name]=[(ring([r+offset for r in outer_r],1.2+z),ring(inner_r,1.2+z)) for z,offset in levels]

    for i in range(ANGLES):
        j=(i+1)%ANGLES
        triangles.append(((CENTER[0],CENTER[1],0),flange_bottom[j],flange_bottom[i]))
        quad(flange_bottom[i],flange_bottom[j],flange_top[j],flange_top[i])
        quad(flange_top[i],flange_top[j],skirt_root[j],skirt_root[i])
        triangles.append(((CENTER[0],CENTER[1],1.2),inner_root[i],inner_root[j]))
        state=states[i]
        if state=='gap':
            quad(skirt_root[i],skirt_root[j],inner_root[j],inner_root[i])
            continue
        levels=surfaces[state]
        for (out_low,in_low),(out_high,in_high) in zip(levels,levels[1:]):
            quad(out_low[i],out_low[j],out_high[j],out_high[i])
            quad(in_low[j],in_low[i],in_high[i],in_high[j])
        out_top,in_top=levels[-1]
        quad(out_top[i],out_top[j],in_top[j],in_top[i])
        if states[(i-1)%ANGLES]=='gap':
            for (out_low,in_low),(out_high,in_high) in zip(levels,levels[1:]):
                quad(in_low[i],out_low[i],out_high[i],in_high[i])
        if states[j]=='gap':
            for (out_low,in_low),(out_high,in_high) in zip(levels,levels[1:]):
                quad(out_low[j],in_low[j],in_high[j],out_high[j])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_stl(args.output, triangles)
    print(f"Wrote {len(triangles)} triangles to {args.output}")



if __name__ == '__main__':
    main()
