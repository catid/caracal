# Caracal engineering guide

### Repo Spec Anchor (Compaction-Proof — Edit Only on Explicit User Instruction)

Ship one unified `libcaracal` (`1.0.0`) with the C99 header `include/caracal/caracal.h` (`CARACAL_ABI_VERSION = 1`). Match the header's release macros to `CMakeLists.txt`. Keep the exact `61`-symbol export set under the single `CARACAL_1.0` version node in `src/caracal.map` and `src/caracal.exports` (`27` fiducial/calibration symbols, `8` `caracal_xr_*` symbols, `8` Data symbols, and `18` video symbols, with `0` leaked `bobcat_*` exports).

Build all marker families in the same library. `caracal_profile_t` contains `CARACAL_FAR`, `CARACAL_GRID`, `CARACAL_ARRAY16` and `CARACAL_SC2`. `caracal_xr_profile_t` contains only `CARACAL_XR_ANCHOR`. `caracal_data_size_t` contains `CARACAL_DATA_16B`, `CARACAL_DATA_32B` and `CARACAL_DATA_64B` printable optical data tags (`16 / 32 / 64 B`) backed privately by `Bobcat 1.0` (`-DBOBCAT_SLIM_ZT=ON`, `bobcat_glare_filter_quads224_q4`, `bobcat_encode`, `bobcat_decode_soft` with `BOBCAT_FLAG_LOW_RAM_32K`, and `bobcat_sip40_seal` / `bobcat_sip40_open`). Exclude split artifacts and experimental profiles. Preserve printed dictionaries, D4 tie rules, the asymmetric `erasure_mask` scorer, the five lattice acceptance checks, exact two-offset additive upper-bound registration search and the multilevel tilt fit.

A detection must use only the supplied workspace and output (`0` hot-path heap allocations, `0` `.bss`). Keep per-function stack frames within `12,288 B` (`12 KiB`) and the core free of exceptions, RTTI and LTO. Preserve baseline ISA boundaries (`x86-64` SSE2 baseline, `AVX2`, `AVX-512BW`, `ARMv8.0-A` NEON, freestanding `WASM SIMD128` + `Scalar` with `0` imports) and verify hot SIMD leaves and zero weak text COMDATs via `tests/audit_caracal.py` (including under `python3 -O`). Treat layout (`abi/layout.c`), symbol lists and Rust/Go/Python/WASM binding offsets as one contract.

## Geometry, printables and formal proofs contract

Use marker-centered meters, sensor pixels with integer centers and row-major `SO(3)` rotations (`det(R) = +1`). Maintain raw subpixel observations (`caracal_extract_points`) separately from extrapolated print corners across `CARACAL_PINHOLE`, `CARACAL_BROWN_CONRADY` and `CARACAL_KANNALA_BRANDT`. Cover single-camera calibration (`caracal_calibrate`), stereo calibration (`caracal_calibrate_stereo`, including disjoint synchronized board views), rigid 3D multi-marker rigs (`caracal_localize_rig`), both hand-eye modes (`caracal_calibrate_hand_eye`), IPPE planar ambiguity, temporal branch priors, `6x6` tangent covariance and row-compensated IMU rolling shutter. Keep calibration scratch caller-owned.

With the shared library and `caracal_gen` built on Linux, run `python3 -B tests/printables.py build` with Python assertions enabled. It checks byte identity and rasterized pose recovery for the 12 metrology sheets in `docs/printables/`. It also checks that `targets/*.svg` contains exactly the four matching SC2 copies for US Letter, A4, A3 and the 500 mm landing pad. Use `python3 -B tests/printables.py build --write` to refresh both directories, review physical dimensions and the 100 mm verification scale, then repeat the check.

Check the 17 Lean 4 theorems that use no Mathlib dependencies. From the repository root, run

```sh
cd proofs/caracal_bounds
lake --wfail build
lake env lean -DwarningAsError=true AxiomAudit.lean
```

Follow the [proof checks](proofs/caracal_bounds/README.md#how-do-i-check-the-proofs) for `leanchecker` and `con-ron --verified`.

## Changes and checks

- Build GCC and Clang Release with `cmake -S . -B build -DBUILD_SHARED_LIBS=ON` and `cmake --build build`. Run `PYTHONOPTIMIZE=1 ctest --test-dir build --output-on-failure`, `tests/consumer.sh build`, `python3 -B tests/printables.py build` and `python3 -B -O scripts/verify_perf_gates.py --self-test --check-source .`.
- Inspect `PYTHONOPTIMIZE=1 python3 -B -O tests/audit_caracal.py build/libcaracal.so`. Check ABI struct layouts, allocation hooks, negative images, camera ground truth, multi-marker recovery and steep-tilt sweeps.
- Run the metrology fixture, `ASan+UBSan` and all four `libFuzzer` targets (`fuzz_api`, `fuzz_detect`, `fuzz_generate`, `fuzz_geometry`). Exercise `scripts/build_wasm.sh`, Node (`bindings/wasm/test_node.mjs`), Python (`normal` and `-O`), Cargo (`clippy -D warnings` + `cargo test`) and Go (`-race` and `GOEXPERIMENT=cgocheck2`).
- Benchmark before and after on the same machine and pinned cores. Record the command, workload, compiler, failures and uncertainty. Keep historical studies clearly labeled.
- Use independent read-only review and track unresolved findings. Obtain explicit permission for external publication, pushes, deployment or destructive operations.

## Markdown

Keep `README.md`, `docs/USAGE.md`, `codec_details.md` and `simd_details.md` free of dollar signs and internal process labels. Keep `math.md` below `18 KiB` and each chapter under `docs/math/` below `22 KiB`. Use backtick-protected inline math with a dollar on each side and flush-left fenced `math` blocks. Separate italics from delimiters, use `\lt` and `\gt` for comparisons and `\mathbin{\&}` for bitwise AND. Use `\mid`, `\lvert` or `\rvert` in tables. Run the 3-stage live GitHub GFM and MathJax v3 verifier (`verify_github_math.py`) across all tracked `.md` files with `0/0/0` errors before publishing.
