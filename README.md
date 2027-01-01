# <img src="docs/logo.svg" alt="Caracal logo" width="64" height="64" align="absmiddle">&nbsp; Caracal

Track a printed marker in 3D even when all four corners leave the camera view. Caracal can also read up to 64 bytes directly from a label, so a robot can recover a part’s settings without a database lookup.

**[Try the marker scanner](https://purrfec.com/demo/)** · **[Calibrate your camera](https://purrfec.com/calibrate/)** · [Quick Start](#quick-start)

![A 450 mm SC2 landing pad viewed from the side and the downward camera during a simulated drone descent](docs/images/caracal_drone_landing_showcase.gif)

## Why Caracal?

- **Follow an approach.** A 4 m SC2 pad yielded 96/96 clean near-center reads across 12 simulated depths from 50 m to 3 cm.
- **Read through a gap.** The XR example below recovers ID 42 from 72 of 160 coded cells with every corner hidden.
- **Track up to 64 targets per stream.** Persistent video streams accept grayscale, RGB and 4:2:0 camera planes directly and maintain separate tracking evidence for each target.
- **Ship one library.** Six marker families, calibration and tracking share a BSD-3-Clause library with a royalty-free grant for covered patent claims.

![Caracal examples showing motion blur, occlusion, a tilted marker and a multiscale landing pad](docs/images/01_caracal_stress_strip.png)

![A clean XR Anchor next to a camera view with 55% covered. The reader estimates the four missing corners from visible interior features.](docs/images/08_caracal_xr_profiles.png)

## Which print fits the job?

| Print | Use it for | Capacity |
| --- | --- | --- |
| FAR | A small, distant square | IDs 0–3663 |
| GRID | A framed marker that also works close up | IDs 0–3663 |
| ARRAY16 | A borderless measuring surface with 225 interior crossings | IDs 0–4095 |
| SC2 | A landing pad with a frame, rings and nested bullseyes | IDs 0–4095 |
| XR Anchor | A marker that hands or tools may cover | IDs 0–32767 |
| Data | A record stored on the print itself | 16, 32 or 64 bytes |

Data tags add 40 check bits and distribute the coded bits across the print. The 64-byte tag uses a **(1024, 552) QC-LDPC** code. In a simulated test with tilt, crop, blur and glare together, it delivered 72 verified payloads in 100 views.

![Example tags and verified recoveries for all three payload sizes](docs/images/09_caracal_data_tags.png)

## Quick Start

For a paper target, download **[GRID on A4](docs/printables/caracal_grid_a4.svg)** or **[GRID on US Letter](docs/printables/caracal_grid_us_letter.svg)**. Print at actual size and check the 100 mm bar with a ruler.

Both sheets carry ID 195 on a 180 mm square. Use `CARACAL_GRID` and `side_m = 0.180`.

For a first read without a camera, install `purrfec-caracal` with `python3 -m pip install purrfec-caracal` and run this example.

```python
import caracal

gray = caracal.render(caracal.GRID, 195, pixels=275)
reader = caracal.Detector(275, 275, caracal.GRID)
reader.config.side_m = 0.180
camera = reader.config.camera
camera.fx = camera.fy = 600
camera.cx = camera.cy = 137

for hit in reader.detect(gray):
    if hit.pose_valid:
        print(f"ID {hit.id} at {hit.translation[2]:.3f} m depth")
```

Expect `ID 195 at 0.491 m depth`. The extra light margin leaves 220 pixels for the marker. For a front-facing square, depth is approximately focal length × physical side / width in pixels, here 600 × 0.180 / 220.

Use your own lens parameters on camera images. Include the built-in rim in the measured side and exclude any extra margin. A 5% error in that measurement gives about a 5% error in distance.

For live video, pass each capture as a `caracal_image_t` to a persistent stream. Its eight formats cover grayscale, packed RGB and 4:2:0 video in up to three planes. A stream keeps evidence separate for each track, and the native detector reuses caller-owned scratch memory without heap allocations during a read. Data results carry verified bytes. Check `pose_valid` before using the pose.

### How do I build the native library?

Use CMake 3.22 or later and a C++20 compiler. The default build produces a static CPU library. These commands select a shared library, run the tests and create an A4 sheet with a different ID.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
build/caracal_gen --sheet a4 --profile GRID --id 42 --side-mm 180 grid-42.svg
```

## Integrate and learn more

The shared library exports 61 C99 functions under `CARACAL_1.0`, including 18 for video. Use CMake or pkg-config to link a native application. Browser builds provide scalar, SIMD128 and Relaxed SIMD modules with zero host imports.

[Usage and API](docs/USAGE.md) · [Camera integration](docs/INTEGRATION.md) · [Benchmarks](docs/BENCHMARKS.md) · [Math](math.md) · [17 Lean theorems](proofs/caracal_bounds/README.md)

[Codec design](codec_details.md) · [SIMD](simd_details.md) · [SC2 descent](docs/DRONE_LANDING_SHOOTOUT.md) · [PurrFEC](https://purrfec.com)

[Python](bindings/python/README.md) · [Rust](bindings/rust/README.md) · [Go](bindings/go/README.md) · [WebAssembly](bindings/wasm/README.md)

[BSD-3-Clause license](License.md) · [Patent pledge](PATENTS.md)
