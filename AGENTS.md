# Caracal engineering guide

### Repo Spec Anchor (Compaction-Proof — Edit Only on Explicit User Instruction)

Ship one unified `libcaracal`, the C99 header `include/caracal/caracal.h` (`CARACAL_ABI_VERSION = 1`), version `2.0.0` and the exact `27`-symbol `CARACAL_1.0` export set (`src/caracal.map`, `src/caracal.exports`). Keep `CARACAL_FAR`, `CARACAL_GRID`, `CARACAL_ARRAY16` and `CARACAL_SC2` in the same build with zero legacy `libcaracal_ms` or `nested` split artifacts or experimental profiles. Preserve printed dictionaries, D4 tie rules, the asymmetric `erasure_mask` scorer, the five lattice acceptance checks, exact two-phase additive upper-bound registration search and the multilevel tilt fit.

A detection must use only the supplied workspace and output (`0` hot-path heap allocations, `0` `.bss`). Keep per-function stack frames within `12,288 B` (`12 KiB`) and the core free of exceptions, RTTI and LTO. Preserve baseline ISA boundaries (`x86-64` SSE2 baseline, `AVX2`, `AVX-512BW`, `ARMv8.0-A` NEON, freestanding `WASM SIMD128` + `Scalar` with `0` imports) and verify hot SIMD leaves and zero weak text COMDATs via `tests/audit_caracal.py` (including under `python3 -O`). Treat layout (`abi/layout.c`), symbol lists and Rust/Go/Python/WASM binding offsets as one contract.

## Geometry, printables and formal proofs contract

Use marker-centered meters, sensor pixels with integer centers and row-major `SO(3)` rotations (`det(R) = +1`). Maintain raw subpixel observations (`caracal_extract_points`) separately from extrapolated print corners across `CARACAL_PINHOLE`, `CARACAL_BROWN_CONRADY` and `CARACAL_KANNALA_BRANDT`. Cover single-camera calibration (`caracal_calibrate`), stereo calibration (`caracal_calibrate_stereo`, including disjoint synchronized board views), rigid 3D multi-marker rigs (`caracal_localize_rig`), both hand-eye modes (`caracal_calibrate_hand_eye`), IPPE planar ambiguity, temporal branch priors, `6x6` tangent covariance and row-compensated IMU rolling shutter. Keep calibration scratch caller-owned.

Regenerate the `12` metrology SVGs (`FAR`, `GRID`, `ARRAY16` and `SC2` across US Letter, A4, A3, Tabloid and `500 mm` landing pad) with `python3 -B tests/printables.py build --write`. Review physical dimensions and the `100 mm` verification scale, then run `python3 -B tests/printables.py build` to verify byte identity and end-to-end rasterized pose recovery on all `12` sheets. Keep the `17` Zero-Mathlib Lean 4 theorems under `proofs/caracal_bounds/` verified across `lake build -DwarningAsError=true`, `leanchecker` and `con-ron --verified`.

## Changes and checks

- Build GCC and Clang Release with `cmake -S . -B build -DBUILD_SHARED_LIBS=ON` and `cmake --build build`. Run `PYTHONOPTIMIZE=1 ctest --test-dir build --output-on-failure`, `tests/consumer.sh build`, `python3 -B tests/printables.py build` and `python3 -B -O scripts/verify_perf_gates.py --self-test --check-source .`.
- Inspect `PYTHONOPTIMIZE=1 python3 -B -O tests/audit_caracal.py build/libcaracal.so`. Check ABI struct layouts, allocation hooks, negative images, camera ground truth, multi-marker recovery and steep-tilt sweeps.
- Run the metrology fixture, `ASan+UBSan` and all four `libFuzzer` targets (`fuzz_api`, `fuzz_detect`, `fuzz_generate`, `fuzz_geometry`). Exercise `scripts/build_wasm.sh`, Node (`bindings/wasm/test_node.mjs`), Python (`normal` and `-O`), Cargo (`clippy -D warnings` + `cargo test`) and Go (`-race` and `GOEXPERIMENT=cgocheck2`).
- Benchmark before and after on the same machine and pinned cores. Record the command, workload, compiler, failures and uncertainty. Keep historical studies clearly labeled.
- Use independent read-only review and track unresolved findings. Obtain explicit permission for external publication, pushes, deployment or destructive operations.

## Markdown

Keep `README.md` and `docs/USAGE.md` free of dollar signs and internal process labels. Keep `math.md` below `18 KiB` and each chapter under `docs/math/` below `22 KiB`. Use backtick-protected inline math with a dollar on each side and flush-left fenced `math` blocks. Separate italics from delimiters, use `\lt` and `\gt` for comparisons and `\mathbin{\&}` for bitwise AND. Use `\mid`, `\lvert` or `\rvert` in tables. Run the 3-stage live GitHub GFM and MathJax v3 verifier (`verify_github_math.py`) across all tracked `.md` files with `0/0/0` errors before publishing.
