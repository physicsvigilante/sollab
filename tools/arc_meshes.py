"""Generate the arc-band meshes used by Sollab.Visualizers.ArcSurfaceView (Sollab/Resources/Meshes/arcs/*.stl).

Each mesh is a closed annular sector: outer radius 1, inner radius 1 - t, sweep from angle 0 to P in the x-y plane,
extruded along z from 0 to 1 (OMEdit scales it by length, width, height on x, y, z). Binary STL, at most 1 degree per
facet: OMEdit's mesh loaders shade each triangle flat, so smoothness comes from density.

  spans P_j = 180 deg / 2^j, j = 0..8      (two overlapping copies of P_j draw any span S with P_j <= S <= 2 P_j)
  thickness tiers t_k, k = 1..4            (0.005, 0.02, 0.06, 0.15 of the outer radius)

Deterministic: rerunning reproduces the files byte for byte.  Usage: python tools/arc_meshes.py
"""
import math
import struct
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "Sollab" / "Resources" / "Meshes" / "arcs"
SPANS = [math.pi / 2 ** j for j in range(9)]
TIERS = [0.005, 0.02, 0.06, 0.15]


def sector(t, span):
    n = max(4, math.ceil(math.degrees(span)))
    k = 1 - t
    tris = []
    ring = []
    for i in range(n + 1):
        a = span * i / n
        c, s = math.cos(a), math.sin(a)
        ring.append(((c, s, 0.0), (c, s, 1.0), (k * c, k * s, 0.0), (k * c, k * s, 1.0)))  # outer z0, outer z1, inner z0, inner z1

    def quad(a, b, c, d):
        tris.extend([(a, b, c), (a, c, d)])

    for i in range(n):
        o0, o1, i0, i1 = ring[i]
        p0, p1, j0, j1 = ring[i + 1]
        quad(o0, p0, p1, o1)  # outer surface
        quad(i0, i1, j1, j0)  # inner surface
        quad(o0, i0, j0, p0)  # back face (z = 0)
        quad(o1, p1, j1, i1)  # front face (z = 1)
    o0, o1, i0, i1 = ring[0]
    quad(o0, o1, i1, i0)  # start cap
    o0, o1, i0, i1 = ring[-1]
    quad(o0, i0, i1, o1)  # end cap
    return tris


def normal(a, b, c):
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    m = math.sqrt(sum(x * x for x in n)) or 1.0
    return tuple(x / m for x in n)


def write_stl(path, tris):
    data = bytearray(b"Sollab arc band (tools/arc_meshes.py)".ljust(80, b" "))
    data += struct.pack("<I", len(tris))
    for a, b, c in tris:
        data += struct.pack("<12fH", *normal(a, b, c), *a, *b, *c, 0)
    path.write_bytes(bytes(data))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    total = 0
    for j, span in enumerate(SPANS):
        for k, t in enumerate(TIERS, 1):
            p = OUT / f"arc_s{j}_t{k}.stl"
            write_stl(p, sector(t, span))
            total += p.stat().st_size
    print(f"{len(SPANS) * len(TIERS)} meshes, {total / 1e3:.0f} kB in {OUT}")


if __name__ == "__main__":
    main()
