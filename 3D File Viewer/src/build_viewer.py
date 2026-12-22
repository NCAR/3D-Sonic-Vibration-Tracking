#!/usr/bin/env python3
"""
build_viewer.py - rebuild boom_viewer.html (one self-contained file) from its parts. Run it in this folder:

    python3 obj_to_viewer_mesh.py boom_and_sonic.obj mesh.json        # only when the CAD changes
    python3 build_viewer.py ../boom_viewer.html ../viewer_clips/*.json

Parts: template.html (the viewer), three.min.js and OrbitControls.js (three.js r128, MIT licence), mesh.json (the CAD; only the CSAT3A body
is used, the boom tube is drawn by the viewer), and the clip files
written by ac001_export_animation.py (they become the built-in clips of the menu; the first one is shown at start).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
rd = lambda n: open(os.path.join(HERE, n)).read()


def main(out, clip_files):
    tpl, three, orbit = rd("template.html"), rd("three.min.js"), rd("OrbitControls.js")
    m = json.loads(rd("mesh.json"))
    m["bodies"].pop("Body1:1", None)          # the CAD boom tube is replaced by the viewer's own box tube, which stays fixed in the clamp and bends
    mesh = json.dumps(m, separators=(",", ":"))
    clips = {}
    for f in clip_files:
        d = json.load(open(f))
        m = d["meta"]
        key = os.path.splitext(os.path.basename(f))[0]
        clips[key] = {"label": "%s UTC, %.0f m/s%s" % (m["start_utc"][5:16], m["mean_speed_ms"], ", IMU at its noise floor" if m["imu_shaking_mms2"] < 20 else ""), "data": d}
    html = (tpl.replace("/*@@THREE@@*/", three.replace("</script>", "<\\/script>")).replace("/*@@ORBIT@@*/", orbit)
            .replace("/*@@MESH@@*/", mesh).replace("/*@@CLIPS@@*/", json.dumps(clips, separators=(",", ":"))))
    with open(out, "w") as fh:
        fh.write(html)
    print("built %s: %.0f kB with %d clip(s)" % (out, len(html) / 1000.0, len(clips)))


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
