#!/usr/bin/env python3
"""
obj_to_viewer_mesh.py - turn the boom + CSAT3A CAD (OBJ, millimetres) into the compact mesh data that boom_viewer.html embeds.

    python3 obj_to_viewer_mesh.py boom_and_sonic.obj mesh.json

The CAD (Fusion 360 export) has two bodies: 'Body1:1' = the boom tube (along +y, 1652 mm) and 'Body1' = the CSAT3A, whose measuring
volume is at the CAD origin (y = 0, z = 0) with the boom axis at x = 76.2 mm. The tower end of the tube is at y = 2035.9 mm; the clamp
holds the last 8 in of the tube, so the clamp edge (the pivot) is 1830.2 mm from the sonic centre (the study's boom length).

Everything is moved into the BOOM'S OWN FRAME, in metres, with the origin at the clamp edge on the boom axis:
    x_b = (1830.2 - y_cad) / 1000      along the boom, toward the sonic head
    y_b = (x_cad - 76.2) / 1000        to the left of the boom
    z_b =  z_cad / 1000                up (assumed: the CSAT3A's long vertical strut is the CAD z axis; the viewer can roll the sonic by 90 degrees)
That is a proper rotation (no mirroring). Positions are stored as int16 in units of 0.1 mm, normals as int8, indices as uint16, all base64.
The IMU is not in the CAD; the viewer draws a marker where the lever arm puts it (0.495 m from the sonic centre toward the tower, on top of the tube).
"""
import base64
import json
import sys

import numpy as np

CLAMP_Y_MM, AXIS_X_MM = 1830.2, 76.2


def b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode("ascii")


def main(src, dst):
    V, N, groups, cur = [], [], {}, None
    with open(src, errors="ignore") as fh:
        for line in fh:
            if line.startswith("v "):
                V.append([float(x) for x in line.split()[1:4]])
            elif line.startswith("vn "):
                N.append([float(x) for x in line.split()[1:4]])
            elif line.startswith("g "):
                cur = line.strip()[2:]
                groups.setdefault(cur, [])
            elif line.startswith("f ") and cur is not None:
                tri = []
                for tok in line.split()[1:]:
                    p = tok.split("/")
                    tri.append((int(p[0]) - 1, int(p[2]) - 1 if len(p) > 2 and p[2] else -1))
                groups[cur].append(tri)
    V, N = np.array(V), np.array(N)
    out = {"units": "m", "frame": "boom axes: x toward the head, y left, z up, origin at the clamp edge", "bodies": {}}
    for name, tris in groups.items():
        key = {}
        pos, nrm, idx = [], [], []
        for tri in tris:
            for vi, ni in tri:
                if (vi, ni) not in key:
                    key[(vi, ni)] = len(pos)
                    p = V[vi]
                    n = N[ni] if ni >= 0 else np.array([0.0, 0.0, 1.0])
                    pos.append([(CLAMP_Y_MM - p[1]) / 1000.0, (p[0] - AXIS_X_MM) / 1000.0, p[2] / 1000.0])
                    nrm.append([-n[1], n[0], n[2]])
                idx.append(key[(vi, ni)])
        pos, nrm, idx = np.array(pos), np.array(nrm), np.array(idx)
        if len(pos) > 65535:
            sys.exit("%s has %d vertices: more than a uint16 index can address." % (name, len(pos)))
        nrm = nrm / np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
        out["bodies"][name] = {"n": int(len(pos)), "tris": int(len(idx) // 3), "pos": b64(np.round(pos * 1e4).astype("<i2")),
                               "nrm": b64(np.round(nrm * 127).astype("i1")), "idx": b64(idx.astype("<u2")),
                               "bbox_m": [pos.min(axis=0).round(4).tolist(), pos.max(axis=0).round(4).tolist()]}
        print("%-8s %6d vertices %6d triangles  x_b %.3f..%.3f  y_b %.3f..%.3f  z_b %.3f..%.3f m" % (
            name, len(pos), len(idx) // 3, pos[:, 0].min(), pos[:, 0].max(), pos[:, 1].min(), pos[:, 1].max(), pos[:, 2].min(), pos[:, 2].max()))
    with open(dst, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    print("wrote %s (%.0f kB)" % (dst, len(json.dumps(out)) / 1000.0))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
