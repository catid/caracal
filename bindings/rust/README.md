# Caracal for Rust

A `Detector` owns the scratch space for one image size. Give it a borrowed grayscale frame and a mutable output slice.

It returns the number of detections written. You can reuse both the detector and the slice on the next frame.

For a borderless Anchor, use [`xr::Detector`](#how-do-i-print-and-track-a-monochrome-xr-marker). For 16, 32 or 64-byte payloads, use [`data::Detector`](#how-do-i-print-and-decode-an-optical-data-tag).

## How do I read a real marker?

Use Rust 1.77 or newer. Add the package to a Rust project with `cargo add purrfec-caracal`. The import name is `purrfec_caracal`. To use a checkout, run `cargo add --path /path/to/caracal/bindings/rust` instead.

Here's a small test image you can generate from the Caracal repository. Run these commands at its root and put `grid.pgm` in your application's working directory.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target caracal_gen --parallel
build/caracal_gen --profile GRID --id 195 --pixels 275 grid.pgm
```

The program removes the exact header written by this command. A camera supplying raw pixels can skip the file and header entirely.

```rust
use purrfec_caracal::{Detection, Detector, Error, Point, Profile};

fn main() -> Result<(), Error> {
    let file = std::fs::read("grid.pgm").expect("generate grid.pgm first");
    let gray = file.strip_prefix(b"P5\n275 275\n255\n").expect("expected the test image");
    let mut reader = Detector::new(275, 275, Profile::Grid as u32)?;
    reader.config.side_m = 0.180;
    let camera = &mut reader.config.camera;
    camera.fx = 600.0;
    camera.fy = 600.0;
    camera.cx = 137.0;
    camera.cy = 137.0;

    let mut hits = [Detection::default(); 2];
    let mut points = [Point::default(); 49];
    let n = reader.detect(gray, 275, &mut hits)?;
    assert_eq!(n, 1);
    for hit in &hits[..n] {
        let count = reader.points(gray, 275, hit, &mut points)?;
        println!("ID {}, {} measured points", hit.id, count);
        if hit.pose_valid != 0 {
            println!("Depth {:.3} m", hit.translation[2]);
        }
    }
    Ok(())
}
```

Expect ID **195**, **49** points and a depth of about **0.491 m**. The default margin leaves 220 pixels for the marker. The depth check is 600 × 0.180 / 220.

For a real camera, use calibrated pixel intrinsics and the physical side of the whole marker in meters. The unit focal lengths in the default config are placeholders. Use `Model::Pinhole`, `Model::BrownConrady` or `Model::KannalaBrandt` as `camera.model`, cast to `u32`.

If you get `Status::InvalidArgument`, check the camera and `pose_options` first.

- Use finite `fx` and `fy` from 0.001 through 10⁸ px. Finite `cx` and `cy` may have absolute values up to 10⁸ px. All six distortion coefficients (`k1` through `k4`, `p1` and `p2`) must be finite with absolute values at most 100, including unused ones.
- Keep the absolute values of `offset_x_px` and `offset_y_px` strictly below 10⁷ px.
- Set `0 <= sigma_px < 10000` and `0 <= readout_time_s <= 1`. For positive readout, the lengths of `ang_vel_rad_s` and `lin_vel_m_s` must be strictly below 10⁴ rad/s and 10⁵ m/s, respectively. The reader uses the frame height.

## What can I reuse?

| Method | Who provides the output? | Result on success |
| --- | --- | --- |
| `Detector::new(width, height, profile)` | The constructor allocates scratch | A detector for that image size |
| `reader.detect(gray, stride, out)` | Your mutable `Detection` slice | Count written, possibly zero |
| `reader.detect_all(gray, stride, limit)` | The method allocates a `Vec` | A vector of hits. `None` sets a limit of 64. |
| `reader.points(gray, stride, hit, out)` | Your mutable `Point` slice | Count of features measured on the original image |

Detection accepts 1–65,536 output entries. Use a one-element slice or `Some(1)` for a single result. With capacity greater than one, ARRAY16 can mask detected regions and search again while space remains. Results are sorted by ID, then by the first printed corner's x and y. The first hit can differ from a single-result search. If the count equals the capacity, additional markers may have been missed.

The slice methods reuse the detector's scratch and initialize detection outputs for you. They need exclusive access to the reader. Use one reader per concurrent worker.

Use one byte per pixel. Each dimension must be 32–16,384.

Give the actual row stride in bytes, at least the width. The input slice must cover `(height - 1) * stride + width` bytes, with `stride * height` fitting in an `i32`.

## How big should the points slice be?

| `Profile` | IDs | Capacity to allow |
| --- | --- | ---: |
| `Far` | 0–3663 | 4 |
| `Grid` | 0–3663 | 49 |
| `Array16` | 0–4095 | 225 |
| `Sc2` | 0–4095 | 7,573 |

Keep the same frame and configuration for `points`. Each `Point` pairs `obj_x, obj_y` in meters with `img_x, img_y` in sensor pixels. For SC2, a reusable `vec![Point::default(); 7573]` keeps the large buffer off the stack.

`reader.points` rejects an empty output slice with `Error(Status::InvalidArgument as i32)`. If a nonempty slice is too short, `caracal_extract_points` reports the required count, but the Rust method returns only `Error(Status::BufferTooSmall as i32)`. Use `status_string(err.0)` to describe an error.

`hit.corners` refers to the whole print, which may extend beyond the image. In an extreme SC2 close-up with lens correction and no angular rolling-shutter prewarp, all four corners stay in pinhole coordinates if any x differs from `cx` or any y from `cy` by more than `6 × max(fx, fy)` pixels. Use `reader.points` for visible sensor measurements. [Chapter 3 explains the coordinate systems](https://github.com/catid/caracal/blob/main/docs/math/03-distortion-pose-and-rig.md#which-coordinates-belong-together).

Check `pose_valid` before reading pose and `covariance_valid` before using `pose_cov`. The standalone calibration and rig solvers are available through the [C API](https://github.com/catid/caracal/blob/main/docs/USAGE.md).

## How do I print and track a monochrome XR marker?

Pass `xr::Profile::Anchor` and the measured side in meters to `xr::marker`. Pack the 15-bit ID (0–32767) little-endian in a `[u8; 16]` with all unused bits zero.

```rust
use purrfec_caracal::{xr, Error};

fn main() -> Result<(), Error> {
    let marker = xr::marker(xr::Profile::Anchor, 0.140);
    let payload = 195_u128.to_le_bytes();
    let (cells, _ink) = xr::encode_grid(&marker, &payload)?;
    let _svg = xr::render_svg(&marker, &payload)?;
    let n = cells as i32 * 16;
    let gray = xr::render(&marker, &payload, n)?;

    let mut reader = xr::Detector::new(n, n, marker)?;
    let camera = &mut reader.config.camera;
    camera.fx = 1400.0;
    camera.fy = 1400.0;
    camera.cx = f64::from(n - 1) / 2.0;
    camera.cy = camera.cx;
    let hit = reader.detect(&gray, n)?.expect("expected Anchor 195");
    assert_eq!(hit.payload, payload);

    let seed = &mut reader.config.pose_options;
    seed.seed_rotation = hit.pose.pose.rotation;
    seed.seed_translation = hit.pose.pose.translation;
    seed.has_seed_pose = 1;
    if let Some(tracked) = reader.detect(&gray, n)? {
        println!("Depth {:.3} m", tracked.pose.pose.translation[2]);
    }
    Ok(())
}
```

`encode_grid` returns the padded side and row-major ink bytes (1 for ink). `render_svg` returns a `String` and `render` returns packed grayscale pixels. Choose an integer pitch of at least 12 px per cell.

Measure the 16-cell side of the borderless Anchor. The one-cell white margin on each edge brings the padded side to 18 cells. At 16 px per cell the image is 288 px wide, the marker spans 256 px and the expected depth is **0.766 m**.

`xr::marker` creates an `xr::Print` in `xr::KeyMode::Public` with a zero key. For secret mode, make the print mutable. Set `marker.tenant`, assign `marker.key_mode = xr::KeyMode::Secret as u32` and put a private, nonzero 16-byte key in `marker.key` before rendering. Pass the same print to the detector, which takes ownership of it.

`reader.detect(&gray, stride)` reuses scratch and returns `Result<Option<xr::Detection>, Error>`. A miss returns `Ok(None)`. The detector's `xr::Config` holds the camera and pose options. Use calibrated intrinsics on real frames and clear `has_seed_pose` when you lose the association.

Use `&hit.points[..hit.point_count as usize]` for measured points. `hit.extrapolated_mask` flags projected `corners`. Inspect `visible_cells`, `hard_errors` (at most four) and `tests` (at most 64 exact 40-bit checks). See the [XR print and result contract](../../docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker).

## How do I print and decode an optical data tag?

Pass `data::Size::Data16B`, `Data32B` or `Data64B` and the outer-frame `side_m` (excluding the 2-cell white quiet zone) to `data::marker`. Supply an exact 16, 32 or 64-byte payload slice and at least 8 whole pixels per padded cell (`26`, `32` or `40` cells).

```rust
use purrfec_caracal::{data, Error};

fn main() -> Result<(), Error> {
    let marker = data::marker(data::Size::Data32B, 0.140);
    let payload = b"Caracal-tag-rust-data-tag-32B!!!";
    let (cells, _ink) = data::encode_grid(&marker, payload)?;
    let _svg = data::render_svg(&marker, payload)?;
    let n = cells as i32 * 12;
    let gray = data::render(&marker, payload, n)?;

    let mut reader = data::Detector::new(n, n, marker)?;
    let camera = &mut reader.config.camera;
    camera.fx = 1200.0;
    camera.fy = 1200.0;
    camera.cx = f64::from(n - 1) / 2.0;
    camera.cy = camera.cx;
    let hit = reader.detect(&gray, n)?.expect("expected verified 32 B tag");
    assert_eq!(data::payload_slice(&hit), payload);
    println!("Depth {:.3} m", hit.pose.pose.translation[2]);
    Ok(())
}
```

For private tenant tags, set `marker.tenant`, `marker.key_mode = data::KeyMode::Secret as u32` and a nonzero 16-byte `marker.key` before encoding and detecting. Adjust `reader.config.effort` (`data::Effort::UltraFast` through `Deep`) to bound list-search effort. See the [data-tag contract](../../docs/USAGE.md#how-do-i-print-and-decode-an-optical-data-tag).

<details>
<summary>How does Cargo build the native library?</summary>

The [low-level crate](https://github.com/catid/caracal/tree/main/bindings/rust/caracal-sys) invokes a C++20 compiler and archiver directly. CMake above builds the image generator. Cargo can build the reader without it.

Set `CARACAL_SRC_DIR` to a Caracal source root to select the sources. To link an existing library, set `CARACAL_LIB_DIR` to its directory before building and make the shared library visible to the runtime loader.

The default backend is `Backend::Auto`. Inspect it with `backend_name(active_backend(Backend::Auto))` or test a specific choice with `backend_available`. The `sys` module reexports the raw bindings.

From the repository root, run the Rust checks with

```sh
cd bindings/rust
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

</details>

[Caracal](https://github.com/catid/caracal) · [How the marker works](https://github.com/catid/caracal/blob/main/codec_details.md) · [Printable sheets](https://github.com/catid/caracal/tree/main/docs/printables)
