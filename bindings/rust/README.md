# `purrfec-caracal` & `purrfec-caracal-sys` — Safe Rust Bindings for Caracal (`CARACAL_1.0`)

Safe, reusable, zero-hot-allocation Rust bindings (`v1.0.0`, `CARACAL_1.0` ABI) for [Caracal](https://github.com/catid/caracal) soft-decision 3D fiducial marker detection, subpixel corner extraction, and 6-DoF camera pose estimation.

## Quick Start

```toml
[dependencies]
purrfec-caracal = "1.0"
```

```rust
use purrfec_caracal::{Detection, Detector, Profile};

fn main() {
    let mut detector = Detector::new(640, 480, Profile::M3 as u32).unwrap();
    let gray = vec![128u8; 640 * 480]; // uniform blank frame -> 0 detections expected
    let mut hits = [Detection::default(); 8];
    let count = detector.detect(&gray, 640, &mut hits).unwrap();
    assert_eq!(count, 0);
}
```

## Highlights

- **Self-contained zero-CMake build:** Compiles bundled C++20 sources automatically (`AVX2`, `AVX-512BW`, `NEON`, `WASM SIMD128`, and `Scalar` with strict per-TU ISA isolation and zero external build dependencies), or links a prebuilt library when `CARACAL_LIB_DIR` is set.
- **6 Marker Profiles:** `Far`, `Grid`, `Array16`, `M1`, `M3`, and `Sc2` with Pinhole, Brown–Conrady, and Kannala–Brandt fisheye camera models.
