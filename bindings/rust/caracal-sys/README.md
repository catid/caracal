# Caracal C bindings for Rust

The crate `purrfec-caracal-sys` exposes the C records and functions needed by the [safe Rust detector](https://github.com/catid/caracal/tree/main/bindings/rust). Use the safe crate for ordinary detection. Use `purrfec_caracal_sys` directly when you need to own the workspace or pass pointers across another C interface.

## How do I make one call?

This example checks ABI 1 and reads a uniform image. A normal miss returns status 0 and count 0.

```rust
use purrfec_caracal_sys as ffi;

fn main() {
    // This call takes no pointers. Check compatibility before initializing records.
    assert_eq!(unsafe { ffi::caracal_abi_version() }, 1);
    let (width, height) = (320, 240);
    let config = ffi::Config::default();
    let mut hit = ffi::Detection::default();
    let mut count = 0;
    let gray = vec![128_u8; (width * height) as usize];
    let bytes = unsafe { ffi::caracal_workspace_size(width, height) };
    assert_ne!(bytes, 0);
    let mut scratch = vec![0_u8; bytes];
    let ws = ffi::Workspace { data: scratch.as_mut_ptr(), bytes };

    // The buffers are disjoint, live for the call and cover every row.
    // The one output entry was initialized and count is writable.
    let status = unsafe {
        ffi::caracal_detect(&config, ws, &ffi::Image::gray(&gray, width, height, width),
                            &mut hit, 1, &mut count)
    };
    assert_eq!((status, count), (0, 0));
}
```

`Camera::default()`, `Config::default()` and `Detection::default()` call the native initializers. They fill fields such as `struct_size`.

Initialize every detection in an output array. A zeroed record lacks the ABI header.

For `CARACAL_INVALID_ARGUMENT` (1), check these limits on `Config`.

- In `camera`, use finite `fx` and `fy` from 0.001 through 10⁸ px, and finite `cx` and `cy` with absolute values at most 10⁸ px. Each of `k1` through `k4`, `p1` and `p2` must be finite with absolute value at most 100, even if unused.
- Keep the absolute values of `offset_x_px` and `offset_y_px` strictly below 10⁷ px.
- In `pose_options`, use `0 <= sigma_px < 10000` and `0 <= readout_time_s <= 1`. With positive readout, the lengths of `ang_vel_rad_s` and `lin_vel_m_s` must be strictly below 10⁴ rad/s and 10⁵ m/s, respectively. Detection and point extraction take the height from the frame.

## Which parts of the C interface are declared?

| Task | Functions or records |
| --- | --- |
| Inspect the library | ABI number, status strings, backend names, availability and dispatch |
| Configure a reader | `Camera`, `Config`, `PoseOptions`, `Workspace` and `caracal_workspace_size` |
| Read a frame | `caracal_detect`, `Detection`, `caracal_extract_points` and `Point` |
| Sample a printed pattern | `caracal_ink` |
| Monochrome XR & optical data tags | `XRPrint`, `XRConfig`, `XRDetection`, `caracal_xr_*`, `DataPrint`, `DataConfig`, `DataDetection`, `caracal_data_*` |

The Linux and Android shared libraries export 61 functions under the unified `CARACAL_1.0` symbol version. This crate declares 29 of them.

For example, detection can include a pose, while the standalone pose, rig, calibration and image rendering functions require other bindings. See the [C header](https://github.com/catid/caracal/blob/main/include/caracal/caracal.h) for the full interface.

<details>
<summary>Which sizes and ownership rules matter?</summary>

| Record | Bytes on 64-bit Linux |
| --- | ---: |
| `Camera` | 96 |
| `PoseOptions` | 168 |
| `Config` | 320 |
| `Detection` | 4,192 |
| `Point` | 32 |
| `DataPrint` | 48 |
| `DataConfig` | 336 |
| `DataDetection` | 576 |

The frame has one byte per pixel. Supply a stride at least as large as the width and a buffer covering all rows.

Use a separate writable workspace and output array for each concurrent call. A `Workspace` carries a pointer and length. Its backing allocation must stay live and stationary during use.

Pass `caracal_extract_points` the original frame and a matching detection. A null output pointer or zero capacity returns `CARACAL_INVALID_ARGUMENT` (1). With sufficient scratch, a nonempty but undersized point slice gives `CARACAL_BUFFER_TOO_SMALL` (3) and the required count in `*count`. No partial list is copied. The header's `CARACAL_MAX_POINTS` is 7,573.

</details>

## How does the library get linked?

1. A nonempty `CARACAL_LIB_DIR` selects an existing `caracal` library. Supply a **directory**, and configure your loader if the library is shared.
2. Otherwise the build script looks for sources under `CARACAL_SRC_DIR`, then the crate's `_csrc` directory, then the repository root in a checkout.
3. The source build invokes a C++20 compiler and an archiver to make a static library. It compiles the architecture-specific files separately. The target and compiler determine which ones are included.

For a native build, `CXX` and `AR` select tools. For a cross-build use target-specific names such as `CXX_aarch64_unknown_linux_gnu` and `AR_aarch64_unknown_linux_gnu`, with a matching target toolchain.

These variables name executables. For the standalone WebAssembly modules, see the [WebAssembly build instructions](https://github.com/catid/caracal/blob/main/docs/USAGE.md).

[Build script](https://github.com/catid/caracal/blob/main/bindings/rust/caracal-sys/build.rs) · [Rust declarations](https://github.com/catid/caracal/blob/main/bindings/rust/caracal-sys/src/lib.rs) · [C layout checks](https://github.com/catid/caracal/blob/main/abi/layout.c)
