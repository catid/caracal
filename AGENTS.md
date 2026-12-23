# Caracal engineering guide

## Chris’s spec anchor for catid/caracal v1.0

Ship one `libcaracal`, the C99 header `include/caracal/caracal.h`, version 1.0.0 and the `CARACAL_1.0` export set. Keep FAR, GRID, ARRAY16, M1 and M3 in the same build. Preserve printed dictionaries, D4 tie rules, the asymmetric erasure scorer, the five lattice acceptance checks and the multilevel tilt fit.

A detection must use only the supplied workspace and output. Keep per-function frames within 12 KiB and the core free of exceptions, RTTI and LTO. Preserve baseline ISA boundaries and verify hot SIMD leaves by disassembly. Treat layout, symbol lists and binding offsets as one contract.

## Geometry contract

Use marker-centered meters, sensor pixels with integer centers and row-major rotations. Maintain raw subpixel observations separately from extrapolated print corners. Cover both lenses, sensor corners, disjoint synchronized board regions, full and partial 3D rigs, both hand-eye modes and motion at the measured row. Check prior-independent ambiguity, all six covariance axes, degeneracy, weak coverage and tilt diversity. Keep calibration scratch caller-owned.

Regenerate the seven SVGs with `python3 -B tests/printables.py build --write`. Review physical dimensions and the 100 mm scale. Run again without the write option to compare bytes and decode each page.

## Changes and checks

- Build GCC and Clang Release with `cmake -S . -B build -G Ninja -DBUILD_SHARED_LIBS=ON` and `cmake --build build`. Run `ctest --test-dir build --output-on-failure` and `tests/consumer.sh build`.
- Inspect `python3 -B tests/audit_caracal.py build/libcaracal.so`. Check ABI offsets, allocation hooks, negative images, camera ground truth, multi-marker recovery and the 33° sweep.
- Run the metrology fixture and all four fuzzers including geometry. Exercise `scripts/build_wasm.sh`, Node, Python, offline Cargo and Go after ABI changes. Use the CI sanitizer and fuzzer commands for changes to input handling.
- Benchmark before and after on the same machine and pinned cores. Record the command, workload, compiler, failures and uncertainty. Keep historical studies clearly labeled.
- Use independent read-only review and track unresolved findings. Obtain explicit permission for external publication, pushes, deployment or destructive operations.

## Markdown

Keep README and usage free of dollar signs and internal process labels. Keep the math guide below 18 KiB. Use backtick-protected inline math with a dollar on each side and unindented fenced math blocks. Separate italics from delimiters, use `\lt` and `\gt` for comparisons and `\mathbin{\&}` for bitwise AND. Use `\mid`, `\lvert` or `\rvert` in tables. Check live GitHub rendering and MathJax before publishing.
