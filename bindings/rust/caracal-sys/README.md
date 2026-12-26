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
        ffi::caracal_detect(&config, ws, gray.as_ptr(), width, height, width,
                            &mut hit, 1, &mut count)
    };
    assert_eq!((status, count), (0, 0));
}
```

`Camera::default()`, `Config::default()` and `Detection::default()` call the native initializers. They fill fields such as `struct_size`.

Initialize every detection in an output array. A zeroed record lacks the ABI header.

## Which parts of the C interface are declared?

| Task | Functions or records |
| --- | --- |
| Inspect the library | ABI number, status strings, backend names, availability and dispatch |
| Configure a reader | `Camera`, `Config`, `PoseOptions`, `Workspace` and `caracal_workspace_size` |
| Read a frame | `caracal_detect`, `Detection`, `caracal_extract_points` and `Point` |
| Sample a printed pattern | `caracal_ink` |

The Linux and Android shared libraries export 27 functions under `CARACAL_1.0`. This crate declares 13 of them.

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

The frame has one byte per pixel. Supply a stride at least as large as the width and a buffer covering all rows.

Use a separate writable workspace and output array for each concurrent call. A `Workspace` carries a pointer and length. Its backing allocation must stay live and stationary during use.

Pass `caracal_extract_points` the original frame and a matching detection. With sufficient scratch but too few point records, it returns `CARACAL_BUFFER_TOO_SMALL` and reports the required point count. The header's `CARACAL_MAX_POINTS` is 7,573.

</details>

## How does the library get linked?

1. A nonempty `CARACAL_LIB_DIR` selects an existing `caracal` library. Supply a **directory**, and configure your loader if the library is shared.
2. Otherwise the build script looks for sources under `CARACAL_SRC_DIR`, then the crate's `_csrc` directory, then the repository root in a checkout.
3. The source build invokes a C++20 compiler and an archiver to make a static library. It compiles the architecture-specific files separately. The target and compiler determine which ones are included.

For a native build, `CXX` and `AR` select tools. For a cross-build use target-specific names such as `CXX_aarch64_unknown_linux_gnu` and `AR_aarch64_unknown_linux_gnu`, with a matching target toolchain.

These variables name executables. For the standalone WebAssembly modules, see the [WebAssembly build instructions](https://github.com/catid/caracal/blob/main/docs/USAGE.md).

[Build script](https://github.com/catid/caracal/blob/main/bindings/rust/caracal-sys/build.rs) · [Rust declarations](https://github.com/catid/caracal/blob/main/bindings/rust/caracal-sys/src/lib.rs) · [C layout checks](https://github.com/catid/caracal/blob/main/abi/layout.c)
