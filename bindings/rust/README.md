# Caracal for Rust

A `Detector` owns the scratch space for one image size. Give it a borrowed grayscale frame and a mutable output slice.

It returns the number of detections written. You can reuse both the detector and the slice on the next frame.

## How do I read a real marker?

Add the package to a Rust project with `cargo add purrfec-caracal`. The import name is `purrfec_caracal`. To use a checkout, run `cargo add --path /path/to/caracal/bindings/rust` instead.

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
