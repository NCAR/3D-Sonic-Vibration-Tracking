# Sonic on the boom: wind and IMU motion

An interactive 3D view of a CSAT3A sonic anemometer on its boom and lattice tower, showing the wind flowing past it and how the tower and boom move, measured with an IMU on the boom (17 December 2026).

**Live page:** `[https://<your-username>.github.io/<repo-name>/boom-viewer/](https://aedwards-ncar.github.io/3D-Sonic-Sway-Viewer/)`

![preview](preview.png)

A short rendered clip is in [preview.mp4](preview.mp4).

## Using it

- Pick a clip, drag to orbit, wheel to zoom, space to pause. Buttons give preset views, a close-up of the sonic and of the clamp.
- **Load clip (.json)** plays your own clip (see below). **Record video** plays the clip once and saves a WebM.
- The motion is exaggerated by up to 10x (slider); the screen always says by how much.
- On a computer without a graphics card, add `?fast` to the address.

## What is real and what is schematic

- **Real:** the wind (the sonic's measurement, corrected for the platform's own velocity) and the motion of the sonic's measuring centre (from the IMU's acceleration and rotation rate; only 0.25 to 12 Hz is shown, because slower motion cannot be separated from accelerometer tilt and offset).
- **From CAD:** the CSAT3A and its mount.
- **Schematic:** the lattice tower (size and which side the third leg is on), the IMU marker, and the split of the motion: below 1 Hz the tower sways and carries the boom; above 1 Hz the clamped boom bends just beyond the clamp. A bend close to the clamp is what the IMU's rotation-per-displacement ratio fits (0.7 mrad/mm measured; rigid pivot 0.75; cantilever bending 1.26).

## Making your own clips

```
python3 tools/ac001_export_animation.py --imu AC001_20261217a.txt AC001_20261217b.txt --sonic-dir /path/to/sonic \
        --start "2026-12-17 20:41:17" --duration 60 --out clips/my_clip.json
```

Needs numpy and scipy, the IMU text logs and the sonic NetCDF files (instrument coordinates). Then use "Load clip" on the page, or rebuild the page with the clip built in:

```
cd src
python3 build_viewer.py ../index.html ../clips/*.json
```

`src/obj_to_viewer_mesh.py` turns the CAD (OBJ, millimetres) into the mesh data the page embeds.

## Contents

| | |
|---|---|
| `index.html` | the page (one self-contained file, works offline) |
| `clips/` | example clips: windy, moderate, calm |
| `tools/` | the clip exporter and the correction code it uses |
| `src/` | the page's parts and build script |

## Notes

- The page and clips contain real measurements and a mesh of the CSAT3A from your CAD; check you are happy to publish them before making the repository public.
- three.js (r128) and OrbitControls are included under the MIT licence (the notice is kept in the files).
- Add a licence for your own code before publishing.
