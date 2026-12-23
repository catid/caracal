# Caracal 1.0 • Astra engineering and verification report

Branch `v1.0/astra` builds on `b0b556043303636c50d17133dfb74988fcd10ba0` in `catid/caracal`. This is an independent candidate for comparison by Carbon. No other track was inspected, no remote branch was updated and no release was published.

## Merge assessment

Keep the five production prints together. The single library is smaller than the two old shared objects combined, exposes one versioned set of 20 C functions and has one scratch allocation contract. The biggest measured changes were the reduction in maximum GCC stack frame from 263,920 to 10,048 bytes and the faster route to a successful coarse M1 read. ARRAY16 showed the smallest gain at 1.029× in the primary comparison and 1.014× in the fresh archive repeat.

The negative tests changed the design. An expanded run of the original GRID clutter generator found false ARRAY16 locks in both 0.1 and an early 1.0 build. An additional stream also fooled GRID. Requiring a saddle and the predicted unique edge dot in the **same** cells removed these locks. The most important remaining validation is on physical prints and off-axis camera footage. Severe obliquity still causes misses.

## Gap matrix

Severity reflects consequences for this release. Critical items affect the binary contract, wrong answers or memory safety. High items affect accuracy, latency or platform viability. Medium items concern adoption and reproducibility.

| Area in 0.1 | Severity | Change in this branch | Evidence or boundary |
| --- | --- | --- | --- |
| Two version nodes, optional second library, competing headers | Critical | One artifact, SONAME 1, version 1.0.0, C ABI 1, one Swift package and module | ELF export equality and C99 layout tests |
| Experimental print selectors in the deployable multiscale surface | High | Keep only M1 and M3 alongside the original three profiles | Inventory below, flags and selectors validated |
| Caller layouts lacked size/version checks | Critical | Initialized camera, config, render options and per-slot detection headers | Exact sizes, offsets and alignment in `abi/layout.c` |
| Count and failure shared one integer, inconsistent validation | Critical | Status plus separate count, finite bounded calibration, dimension/stride/size checks | Invalid-input tests and instrumented fuzzing. Caller still owns readable buffer extent |
| Multiscale translation assumed a half-meter sheet | Critical | Meters supplied once through `side_m`, shared pose output | 300 mm camera tests and 500 mm distance sweep |
| No common calibrated lens model | High | Pinhole bypass, Brown–Conrady, Kannala–Brandt, forward sampling and inverse point API | Fifteen render/warp/detect cases, inverse branch and horizon tests |
| Pose residual absent, coarse similarity can misreport tilt | High | Guard or lattice refinement, normalized pose iterations, original-image corner RMSE | Errors tabulated below, no field accuracy claim |
| Inconsistent single and multiple result handling | High | Bounded collection, geometric suppression, same-ID duplicates distinguished spatially, deterministic sort | Four different IDs and two equal IDs per profile |
| No uniform backend control or search policy | Medium | Capability mask, resolution, names, explicit override, seven flags | Native scalar/AVX and Node scalar/SIMD checks |
| Huge stack frames in both mesh families | Critical | Typed aligned scratch regions, reused after prior lifetimes end | Per-function compiler reports and 12 KiB audit |
| Allocation and instruction guarantees could drift at unification | Critical | Allocation wrapping, object and dynamic symbol scan, isolated target leaves, constrained NEON unrolling | Native disassembly, ARM cross-build and WASM audit |
| High cost for full-frame proposals, refinement and early lattice search | High | Skip impossible low-contrast crossings, thin refinement samples, order coarse and local searches by scene texture | Timed positive reads below. Failures and other scenes can behave differently |
| Five-axis gate had only narrow public clutter coverage | Critical | Preserve the five axes, add within-cell dot evidence, extend the same corpus to every public reader | Original seed, extra regression seed and held-out streams |
| Grazing and discontinuous ARRAY16 crossings could be missed | High | Extra crossing pass, normalized basis tests and supported grazing recovery | 320 px recovery, 65° test and wider sweep with misses reported |
| Point ink sampler alone was awkward for printing | High | 4 × 4 antialiased raster sampling, measured SVG in mm, safe center cutouts, CLI | Five-profile round trips, length queries, PGM and XML checks |
| Installation, downstream discovery and C++ ownership incomplete | Medium | Relocatable CMake package, pkg-config file, move-only C++20 detector | Staged external builds and executed consumers |
| Two JS APIs, no matching Python, Rust or Go package | High | One WASM entry module and three native bindings | Actual runs below. Feature coverage varies |
| WASM build depended on old toolchain setup | High | Clang 20 freestanding compilation, local math and memory functions, explicit linker export list | No module imports, Node positive reads |
| No uniform sanitizer/fuzzer or cross-platform release gates | High | Three libFuzzer targets and CI matrix | Linux and cross-compilation evidence only for platforms exercised here |
| Research results and current product behavior mixed together | Medium | New README, usage, math, measurements and engineering guide, historical study labeled | Rendering checks below |

## Contract and migration

`include/caracal/caracal.h` is the installed C interface. `include/caracal/caracal.hpp` uses a move-only owner, `std::span` and `status()`. Construction provisions scratch once. One workspace serves any selected profile at a given resolution. Separate concurrent calls require separate storage. No process-global session or mutable dictionary is needed.

Use the initializers, select one profile per call, set physical size and camera, and initialize each output slot. Inputs, workspace and outputs must be disjoint. A miss returns success and zero hits. A short workspace, unknown flags, bad ABI, unavailable backend or invalid geometry reports an error. The v1 contract checks **exact** sizes because array stride is part of the ABI. Future 1.x releases can use reserved fields and new entry points. Appending members to an array element without a new stride contract is unsafe.

The native audit measured 96-byte cameras, 136-byte configs, 64-byte render options, 20-byte scores and 3,824-byte detections with 8-byte detection alignment. Key offsets in bytes are config side 24, erasure mask 32, camera 40, then detection ID 8, corners 32, rotation 96, translation 168, RMSE 192 and mesh 224. The 225-point mesh accounts for most of the output size. The workspace pair is pointer plus byte count.

Output corners follow the printed square in clockwise order from top left in input pixel coordinates. Rotation is row-major object to camera, with object x reflected first for a mirrored marker. Translation is in meters. Tier 1 denotes a whole print, tier 3 a lattice. Confidence is profile-specific. The nested path does not synthesize missing classic margins or evidence bits. The reader stops at capacity and sorts discoveries by ID and first corner with discovery order as the final tie break. This is not a global top-K search.

The pinhole path bypasses image resampling. For a calibrated lens the reader projects each desired rectified center through the forward model, bilinearly samples the input, then maps fitted points back to the input sensor. Point queries use safeguarded scalar inversion on the first increasing radial branch or Newton steps for tangential Brown distortion. A folded calibration can be ambiguous. The caller must establish a usable one-to-one domain. Pose uses two seeds and an iterative fit to a 3 × 3 grid induced by the refined warp. The four-corner RMSE measures agreement with that warp, independent of physical scale correctness.

### Retirement inventory

- Removed the separate `caracal_ms` library, `caracal_ms_obj` target and `CARACAL_ENABLE_MULTISCALE` switch. `CARACAL_0.1` and `CARACAL_MS_0.1` have no compatibility aliases. Rebuild all callers. `src/caracal.map` and `src/caracal.exports` now describe the same `CARACAL_1.0` surface. Removed `src/caracal_ms.map` and `src/caracal_ms.exports`. Updated `Package.swift` and `include/caracal/module.modulemap` in place.
- Removed the forwarding `include/caracal/caracal_ms.h`. Moved the necessary parts of `include/caracal_ms/caracal_ms.h` to private `src/caracal/nested/types.hpp`. Retired public types `cms_design`, `cms_backend`, `cms_print`, `cms_config`, `cms_detection`, `cms_score`. The old `CMS_AUTO`, `CMS_SCALAR`, `CMS_AVX2`, `CMS_AVX512BW`, `CMS_NEON` and `CMS_WASM_SIMD128` names become the corresponding `CARACAL_` constants. `CMS_M1` and `CMS_M3` become `CARACAL_M1` and `CARACAL_M3`. Do not copy old numeric design selectors.
- Removed public `cms_available`, `cms_ink`, `cms_workspace_size` and `cms_detect` in favor of their `caracal_` counterparts. `cms_coarse` has no public replacement. The nested coarse dictionary differs from FAR/GRID. Private C++ helpers retain these names where used. The old fill experiments and gamma setting are absent from the public surface. Use the standard print and provide calibrated grayscale pixels.
- All six original classic symbols remain by name under the new node. `caracal_detect` gains an output count and returns a status. `caracal_workspace_size` covers all profiles. `caracal_available`, `caracal_ink`, `caracal_print_width` and `caracal_score` accept integer selectors for validation. The configuration moves intrinsics into the camera, replaces `multiple` with a flag and drops experimental detector `print_width`. The low-level sampler still accepts a width. The other 14 exports are version, ABI, status, four initializers, three backend queries, inverse projection, two renderers and logo mask derivation.
- Moved these files from `src/caracal_ms/` under `src/caracal/nested/` as private implementation units and tables, retaining the two production codebooks and vector kernels. The full list is `avx2.cpp`, `avx512.cpp`, `coarse.cpp`, `code.cpp`, `code.hpp`, `fwht.cpp`, `mesh.cpp`, `ms_tables.hpp`, `neon.cpp`, `quad.cpp`, `reader.cpp`, `reader.hpp`, `vector.hpp`, `wasm_simd128.cpp`. Deleted `headliners.hpp` and `repair.inc` in that original directory with the experimental decoders and repair lookup. Removed unused private `linearDetect`, `saddleCount` and `latticeBases` paths.
- Replaced `tests/caracal_abi.c` and `tests/caracal_ms_abi.c` with `abi/layout.c`, public integration and external consumer tests. Moved `tests/caracal_ms_tests.cpp` to `tests/nested.cpp`, retaining the production tilt and SIMD checks. Only the cross-version benchmark conditionally includes the legacy header when compiled against the old checkout.
- Removed `cmake/wasi_freestanding_stubs.c` and `cmake/wasm32.toolchain.cmake`. The build script invokes LLVM directly with `cmake/wasm_runtime.c`. The old JS factory `loadCaracalWasm`, `CaracalWasmModule`, `CaracalDetector`, `CaracalMultiscaleDetector`, their frame-view and destroy methods, score/ink helpers, `cmsAvailable`, `cmsInk`, `cmsCoarse`, `createDetector` and `createMultiscaleDetector` give way to `createCaracal`, `render`, `detect` and the resolved backend. Old JS/TS names `CaracalProfile`, `CaracalBackend`, `CaracalFlags`, `CmsDesign`, `CmsBackend`, `CaracalScore`, `CmsScore`, `CaracalDetectConfig`, `CaracalDetection`, `CmsDetectConfig` and `CmsDetection` are retired. All 20 C exports remain callable directly in WASM.

| Retired design | Reason to leave it in history |
| --- | --- |
| `CMS_M2` | Extra 22-cell middle tier and 88-cell fine tier require a third decoder path and additional transition tests |
| `CMS_M2_10` | Separate 10/20/80 geometry adds incompatible print dimensions, permutation and lookup tables |
| `CMS_RS8` | Experimental 96-cell rim-symbol construction relies on a distinct row-parity index |
| `CMS_RS6` | The 72-cell variant adds another rim dictionary and repair cases |
| `CMS_CSHC64` | Sparse slot experiment adds a different synchronization mask and decoder |
| `CMS_CSHC12` | Its 12-pitch sparse layout uses another 96-cell mapping and guard convention |

These choices constrain the supported print set. They imply no performance ranking of the retired designs. Removed intermediate masks, `kMsPat20`, `kMsPat22`, `kMsPat80`, `kMsPermMid`, triple-tier selection, RS repair/index and sparse-slot logic have no remaining production caller. The old comparison charts and [drone study](docs/DRONE_LANDING_SHOOTOUT.md) remain historical evidence.

## Measurement protocol and results

All builds and performance runs used `ripper`, AMD Ryzen Threadripper PRO 9985WX, 64 cores and 128 hardware threads, Linux x86-64. The build and parallel test affinity was CPUs 56–63 with eight build jobs. Every timed single-thread run used CPU 56. The baseline was built with multiscale enabled, shared libraries and GCC stack reports **before editing**. Its seven CTests passed. The final implementation commit is `89016ce19787b3b1e9f19d7ecd5b0494bbf81ac0`. Rebuilding from a Git archive after the documentation commit produced the identical shared object, SHA-256 `c2fa5740003dc5367e933019dd7417bc431c4f341e33bba494fd77af4ce27e80`.

### One successful detection including decode, refinement and pose

GCC 13.3.0, Release, shared, automatic dispatch. The native capability mask was 14, allowing scalar, AVX2 and AVX-512BW. The harness used a 480 × 480 grayscale image, center (239.5, 239.5), focal length 600 px, print 500 mm, ID 195, background 128, ink 12/235. Print width was 220 px except ARRAY16 at 192 px. An exploratory 320 px ARRAY16 frame missed in 0.1, so 192 px was chosen for both successful-read timings before changing code. The new reader also recovered the original 320 px example at 2,515.187 µs median.

`tests/bench.cpp` uses one warm-up and nine batches of twelve API calls. Timings exclude image preparation and allocation. Each hit must have the expected ID and, where the ABI has it, a valid pose flag. Latency is the median batch mean in microseconds and throughput is its reciprocal. This is end-to-end time, with no inferred timings for individual stages. The first comparison uses the pre-edit baseline and the implementation built for the release tests.

| Profile | 0.1 µs | 1.0 µs | 0.1 fps | 1.0 fps | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| FAR | 8,593.261 | 2,618.786 | 116.37 | 381.86 | 3.281× |
| GRID | 15,152.292 | 4,557.522 | 66.00 | 219.42 | 3.325× |
| ARRAY16 | 265.180 | 257.825 | 3,771.03 | 3,878.60 | 1.029× |
| M1 | 18,754.439 | 1,100.055 | 53.32 | 909.05 | 17.049× |
| M3 | 5,198.326 | 994.905 | 192.37 | 1,005.12 | 5.225× |

| Profile | Pre-edit batch range µs | Release batch range µs | Repeat baseline µs immediately before release run | Fresh archive repeat, old → new µs |
| --- | ---: | ---: | ---: | ---: |
| FAR | 8,383.150–8,628.647 | 2,610.817–2,637.609 | 8,607.899 | 9,580.409 → 2,634.020 |
| GRID | 14,913.882–15,161.892 | 4,544.409–4,562.401 | 15,179.125 | 16,697.611 → 4,587.412 |
| ARRAY16 | 264.114–279.089 | 255.989–272.742 | 265.217 | 262.555 → 258.831 |
| M1 | 18,672.673–18,861.606 | 1,093.968–1,132.860 | 18,732.704 | 18,928.276 → 1,100.587 |
| M3 | 5,167.832–5,219.542 | 991.097–1,041.606 | 5,182.880 | 5,265.880 → 995.203 |

All five medians improved in both comparisons. CPU frequency and other machine activity were not fixed. The ARRAY16 batch ranges overlap. These numbers establish behavior for this fixture only. The time to exhaust a negative frame, rectify an entire lens view or search repeatedly for other prints needs a separate budget.

A later rerun of the same binaries saw higher latencies across the board. Old → new medians in µs were FAR 11,737.259 → 3,781.582, GRID 20,236.265 → 6,305.643, ARRAY16 426.442 → 429.458, M1 27,905.629 → 1,532.282 and M3 8,331.000 → 1,370.325. ARRAY16 was **0.7% slower** in that sequential repeat. To separate a small difference from changes over time, I restricted the benchmark loop to profile 2, kept CPU 56 and alternated baseline-first and candidate-first for 40 consecutive pairs. Each invocation retained the warm-up and nine timed batches. ARRAY16 was faster in 40/40 pairs. Median latencies across the runs were 262.9175 → 258.5080 µs. The median paired new/old time ratio was 0.98106. Both timings dropped sharply after pair ten. I would budget for near parity on this workload.

Key changes include early pixel rejection, a sparser staggered refinement grid, continuous saddle fitting and a texture test that can try a coarse M read before paying for a local FFT. The multi-level projective fit is retained. The asymmetric `kD4Words` path still builds transposed nibble tables and scores in canonical orientation with vector leaves. The previously reported 20× figure for that optimization was not independently remeasured against a pre-optimization scorer. Both sides here already contain it.

### False locks and difficult positive reads

The original eight-family generator uses 96 × 96 images, 32 trials per family and seed `0x517CC1B727220A95`. I ran the same pixel generator through both public interfaces with one slot, 500 px focal lengths, center 47.5, physical side 0.5 m and mirror/inversion enabled where selectable. The nested 0.1 interface has no flag selector. A temporary comparison harness used the original API for the old objects. The expanded 1.0 check lives in `tests/caracal_tests.cpp`.

| Profile | 0.1 original 256 | 1.0 original 256 | 1.0 extra 8 × 256 | 1.0 short suite 64 |
| --- | ---: | ---: | ---: | ---: |
| FAR | 0 | 0 | 0 | 0 |
| GRID | 0 | 0 | 0 | 0 |
| ARRAY16 | 2 | 0 | 0 | 0 |
| M1 | 0 | 0 | 0 | 0 |
| M3 | 0 | 0 | 0 | 0 |

The old ARRAY16 failures were fake-saddle family 3 trials 12 and 30. Before the final check this branch also locked at trial 22. GRID failed at trial 15 on seed 20035. In the final implementation at least one quarter of retained cells must each have corner response above 0.30, signed predicted pip below −0.20 and separation above 0.20 from all seven alternative slots. The original saddle support, pip and sync, stripe, normalized match and margin, and evidence checks all remain. The baseline and final 2 × 2 noisy-glare window recall were both 59/64 with zero wrong IDs. The two-island ARRAY16 test still returns 2718 from eight vertices at 32.01 evidence bits.

The eight extra seeds were 20261223, 39723079, 14817661, 20035, 356409, 395899, 238971 and 100073. The last four were held out until the common rule was frozen. The 32 seed-20035 regression frames in CTest overlap that run and are counted once. The short suite uses eight additional pattern families including repeating deterministic textures. Total public test calls across the three disjoint run columns were **11,840 with zero locks**. Of these calls, 1,760 run directly in the committed suite (288 + 64 per profile). The other 10,080 come from the supplemental seed sweeps after accounting for overlap. These are synthetic calls with correlated pixels, reused scenes across profiles and some repeated patterns. They give no independent-sample guarantee of a field false-alarm rate.

- All five profiles returned the expected ID in all nine integration challenges, 45/45. These include a 3 × 3 binomial blur, 3-pixel horizontal motion average, noise with a gradient, saturated spot, occlusion, circular and rectangular cutouts, and 33° and 65° tilt. These tests check identification. Pose thresholds apply separately below.
- Every profile found IDs 39–42 in sorted order in a four-marker frame and two distinct instances of ID 42 in a second frame. The inherited three-profile two-marker checks passed too.
- The retained nested sweep passed 132/132 reads combined, 66/66 for each of M1 and M3, at 120, 160, 200, 220, 260 and 320 px, 12° in-plane rotation and tilt angles 0°, 15°, 25°, 30°, **33°**, 35°, 40°, 45°, 50°, 60° and 70°. The 0.30 m fixture now uses its true size. The old sweep compensated for fixed scale.
- In the public 0.5 m, 900 px focal-length sequence, both M profiles decoded all ten depths. Tier 3 covered 0.15, 0.3, 0.6 and 1 m. Tier 1 covered 1.5, 2, 3, 5, 10 and 15 m. At and beyond 3 m the generator sampled at the projected pixel resolution. These were separate centered frames.

An additional paired ARRAY16 run used identical 880 px textures for IDs 93, 195 and 2718, 480 px frames, projected sides 144, 192, 240 and 320 px, and four conditions per size and tilt. The conditions were unmodified, 3 × 3 binomial blur, horizontal reflection plus contrast inversion, and a central 80 × 120 px gray occluder. The two corrected reflected/inverted examples are permanent regressions in `tests/integration.cpp`. The complete exploratory matrix used a separate driver based on its ray tracer.

| Tilt | 0.1 correct / 48 | 0.1 wrong | 1.0 correct / 48 | 1.0 wrong |
| --- | ---: | ---: | ---: | ---: |
| 0° | 36 | 0 | 48 | 0 |
| 33° | 46 | 1 | 47 | 0 |
| 55° | 18 | 1 | 31 | 0 |
| 65° | 0 | 0 | 14 | 0 |
| Total | 100 / 192 | 2 | 140 / 192 | 0 |

That leaves 52 misses in 1.0. The 65° result is a concrete limitation for grazing views, especially when a projected pitch collapses to a few pixels.

### Camera and pose measurements

`tests/integration.cpp` renders the print into an 880 × 880 texture, independently inverts the synthetic lens mapping and intersects rays with a 300 mm plane tilted 20°. Image size is 480 × 480, principal point 239.5 on each axis, nominal undistorted side 220 px. Focal lengths are 600 px for pinhole and Brown, 180 px for KB. Brown uses radial (−0.19, 0.025, −0.001) and tangential (0.002, −0.001). KB uses (0.035, 0.025, −0.001, 0.0001).

Each table entry is **translation error norm in mm / relative rotation angle in degrees / four-corner reprojection RMSE in input pixels**. All 15 reads returned ID 195 with valid pose. Test limits are 1.5 mm, 0.75° and 0.4 px. There is no comparable 0.1 calibrated lens API.

| Profile | Pinhole | Brown–Conrady | Kannala–Brandt |
| --- | --- | --- | --- |
| FAR | 0.2669 / 0.0729 / 0.0303 | 0.2795 / 0.4750 / 0.0690 | 0.0795 / 0.0558 / 0.0864 |
| GRID | 0.3210 / 0.2070 / 0.1729 | 0.9144 / 0.1945 / 0.1291 | 0.0555 / 0.0133 / 0.0716 |
| ARRAY16 | 0.3086 / 0.0203 / 0.0338 | 0.3211 / 0.0980 / 0.0787 | 0.0250 / 0.0317 / 0.0284 |
| M1 | 0.7830 / 0.1345 / 0.1466 | 0.9509 / 0.2937 / 0.1005 | 0.4669 / 0.0831 / 0.1151 |
| M3 | 0.4318 / 0.2565 / 0.1304 | 0.7922 / 0.1377 / 0.0749 | 0.4663 / 0.1087 / 0.0681 |

A supplemental compiled driver translated the target 40 mm along camera x and used KB coefficients (0.01, −0.003, 0.0002, 0.00001). It solved the angle polynomial at a 240 px radius to compute the nominal horizontal lens field. Three concurrent readers used separate scratch buffers and forced scalar, AVX2 and AVX-512BW, each making three calls per case. The last IDs agreed on all 15 profile/lens combinations. The following independent maxima are for the scalar result.

| Focal length | Nominal field | Max mm | Max degrees | Max RMSE px |
| ---: | ---: | ---: | ---: | ---: |
| 220 px | 124.02° | 0.4517 | 0.1285 | 0.1459 |
| 200 px | 136.32° | 0.5974 | 0.2996 | 0.1567 |
| 160 px | 170.21° | 0.4999 | 0.1256 | 0.0834 |

This exercises lenses with wide nominal fields on a target near the center. The virtual pinhole image has the same dimensions and focal lengths as the input and crops peripheral rays. A marker at the far edge of a 170° image can be invisible to this detector.

## Resource, ABI and release checks

### Stack and scratch

Release `-fstack-usage` reports were scanned per object. The GCC static build also used `-Wstack-usage=12288`. Large fixture functions in the test executables are outside the library frame budget. No production frame exceeded 12,288 bytes on the measured native or ARM cross-builds. Inlining changes the symbol responsible for a translation unit’s maximum.

| Maximum frame in bytes | 0.1 GCC x86 | 1.0 GCC x86 | 1.0 Clang x86 | 1.0 Clang AArch64 |
| --- | ---: | ---: | ---: | ---: |
| Classic `mesh.cpp` | 71,312 | 8,128 | 8,056 | 9,232 |
| Nested `mesh.cpp` | 263,920 | 10,048 | 9,896 | 9,584 |
| Nested `coarse.cpp` | 74,592 | 2,896 | 3,288 | 3,288 |
| Classic `detect.cpp` | 23,504 | 9,056 | 9,992 | 10,384 |
| All library functions | **263,920** | **10,048** | **9,992** | **10,384** |

GCC's largest old frame was nested `bases`, followed by other large temporaries in coarse search and mesh linking. The new maximum was nested `joint`. The classic `linkMesh` arrays now use typed, aligned workspace regions with compile-time bounds. The nested scratch arena holds large feature, FFT, pattern and candidate buffers. Detection reuses free space for sorting indices and moving results one record at a time. The budget is per function. A thread stack also needs room for its whole call chain and platform overhead.

`caracal_workspace_size` returned 1,739,840 bytes at 480 × 480, 1,970,240 at 640 × 480 and 9,915,584 at 1920 × 1080. This includes a frame for optional rectification and suppression and enough room for the larger reader. Three concurrent 480-square sessions therefore reserve 5,219,520 bytes of requested workspace, excluding outputs, inputs and host object overhead.

### Symbols, dispatch and allocation

- The GCC Linux shared objects measured 452,976 bytes for 0.1 classic and 615,936 for 0.1 multiscale, versus 999,504 for the combined 1.0 artifact. File sizes include object metadata. `readelf` shows SONAME `libcaracal.so.1` and dependencies `libm.so.6`, `libgcc_s.so.1` and `libc.so.6`. No libstdc++ or libc++ dependency. The weak C startup finalizer `__cxa_finalize` resolves to glibc.
- On both native shared builds `tests/audit_caracal.py` checked all 20 exported functions against the map and macOS list, exact default version, load alignment, constructor and BSS checks, forbidden allocator, C++ runtime, exception and RTTI references, stack reports and disassembly. Strict C99 compilation used `-Wall -Wextra -Werror -pedantic`. The static archive passed its object audit too.
- The native core uses `-fno-exceptions -fno-rtti -fno-lto`. Baseline x86 units disable AVX. Separate AVX2 and AVX-512F/BW/VL leaves contain the expected packed add/subtract butterflies. No detected AVX leakage, VNNI, or XMM/YMM/ZMM stack operands in the audited vector leaves. Scalar selection controls scoring. It does not disable baseline pixel instructions.
- All 15 AArch64 production units compiled with Clang 20 targeting `aarch64-linux-gnu -march=armv8-a`. The disassembly audit found no prohibited SVE, dot-product, Crypto, PMULL or SHA-family extensions and no Q-register stack operands in NEON leaves. No native ARM benchmark was run. The stack-operand checks are compiler-output heuristics for the designated kernels. They do not characterize JIT register allocation on arbitrary WASM hosts.
- Linux wrapped `malloc`, `calloc`, `realloc` and `aligned_alloc`, with C++ allocation interposition in the classic and nested tests. Native integration reported **0 allocation calls**, including multi-marker and distorted reads. Classic and nested hot-path counters were also zero. Object import checks provide a second guard. This covers the core. Bindings can allocate host-language objects, and the CLI owns file and output storage.

### Execution ledger

All numerical results above use GCC 13.3.0 unless identified otherwise. Clang was 20.1.8. The following counts are separate executions with overlapping cases.

| Check | Result |
| --- | --- |
| Baseline GCC shared, multiscale enabled | 7/7 CTests |
| GCC shared Release | 6/6 in 27.25 s, including OpenMP exhaustive windows |
| Clean archive repeat | 6/6 in 27.80 s, same library SHA-256 and external consumers passed |
| Clang shared Release | 5/5 in 21.00 s, OpenMP unavailable in that configuration |
| GCC static and stack warnings | 5/5 in 22.38 s with the separately covered windows test excluded |
| Clang ASan and UBSan | 4/4 in 47.65 s, no diagnostics, release disassembly audit run on unsanitized builds |
| Installed GCC and Clang packages | Both installed to isolated prefixes, `find_package(caracal 1 REQUIRED)` C and C++20 consumers compiled and ran, C99 pkg-config consumer compiled and ran |
| Usage examples | C99 program ran and returned GRID 195 at 0.491 m. C++20 snippet passed syntax checking with exceptions disabled |
| Generator | CLI produced PGM and parsed SVG. Supplemental XML and 225 mm outer-size checks passed 15/15 combinations of five profiles and three cutout choices on 180 mm prints |
| WebAssembly | 880,168 bytes, 16 objects, 3,341 SIMD128 instructions, 0 imports, 20 C functions plus memory and heap base. Node 18.19.1 passed all five profiles with both backends |
| Python | Standard-library ctypes tests 2/2, including all profiles, writable memoryviews, read-only inputs and malformed frames |
| Rust | Rust 1.90, offline Cargo test 1/1, valid FAR ID and short slice rejection. No dependencies from crates.io |
| Go | Go 1.22, preamble syntax passed, package test 1/1 across five blank and short inputs. An additional offline consumer read all five CLI-generated 275 px PGM prints as ID 195 with valid pose |
| Live Markdown | Requested five files and 26 expressions, `local_errs=0, gfm_errs=0, mathjax_tex_errs=0`. README and usage each have zero dollar signs. Math guide is 6,210 bytes |

The WASM script uses Clang and wasm-ld 20 with wasm32 libc++ and WASI **header declarations**. The freestanding link contains local memory and math code and no WASI, Emscripten or libc runtime. The module SHA-256 was `5336cf2675017616f4d02363d332cee68320cff388e91ece7c00aae0345a407e`. Scalar objects and SIMD leaves were checked separately, including absence of relaxed SIMD. The local math approximations deserve wider cross-architecture accuracy testing.

The final Clang libFuzzer campaign instrumented the library with fuzzer coverage, ASan and UBSan. Each executable used `-max_total_time=16 -max_len=9216 -seed=4567` on the permitted CPU set. Each reported 17 seconds. An earlier development run is excluded from the totals.

| Target | Executions | Inputs exercised |
| --- | ---: | --- |
| `fuzz_api` | 61,165 | Malformed headers, camera values, strides, dimensions, flags and backend |
| `fuzz_detect` | 2,788 | Arbitrary grayscale content, all profiles, unaligned workspace, variable search flags |
| `fuzz_generate` | 12,806 | Render settings, logo validation, SVG length reporting, constrained output buffers |
| Total | **76,759** | Zero reported crashes, leaks or undefined behavior |

### Reproduction notes

Use separate directories for baseline and current binaries. `tests/bench.cpp` selects the 0.1 ABI when compiled with only the original headers. Link that build to both old libraries. Compile the current tree normally. Run timing commands sequentially on a single idle core. The 192-view positive sweep, additional seed sweeps, supplementary fisheye and Go consumers were separate experiments. Their full drivers are outside the shipped test targets. The committed tests preserve the principal camera, clutter, tilt and wrong-ID regressions.

```sh
taskset -c 56-63 cmake -G Ninja -S . -B build/gcc -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
taskset -c 56-63 cmake --build build/gcc -j8
taskset -c 56-63 ctest --test-dir build/gcc -j8 -V
taskset -c 56-63 python3 -B tests/audit_caracal.py build/gcc/libcaracal.so
taskset -c 56-63 tests/consumer.sh build/gcc
taskset -c 56 build/gcc/bench
CC=clang-20 CXX=clang++-20 taskset -c 56-63 cmake -G Ninja -S . -B build/clang -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
taskset -c 56-63 cmake --build build/clang -j8
taskset -c 56-63 ctest --test-dir build/clang -j8 --output-on-failure
taskset -c 56-63 tests/consumer.sh build/clang
taskset -c 56-63 scripts/build_wasm.sh
taskset -c 56-63 node bindings/wasm/test_node.mjs
```

The [CI workflow](.github/workflows/ci.yml) records compiler, binding, sanitizer and fuzzer commands. On the measurement host, locally extracted toolchain headers were selected through `HEADER_ROOT` and the Go tools through `GOROOT`. Builds, tests and benchmarks ran in the dedicated ripper staging directory. The work benchmark lock was free when the live verifier ran on work with CPU affinity 32–63. A separate cmark-gfm and MathJax 3.2.2 pass on ripper also found eight display and eighteen inline expressions.

## Review notes and remaining risks for Carbon

Independent read-only Codex reviews covered the initial plan, supplied implementation changes, follow-up fixes and the later joint clutter gate. Findings led to aligned scratch bounds, normalized basis tests, suppression progress and duplicate handling, indirect sorting, consistent mask boundaries, lens inverse safeguards and regression checks. The last follow-up reviews found no remaining issues in their supplied scopes. These reviews were scoped, with deterministic tests run separately.

1. **Calibration and recall.** Check surveyed physical targets, rolling shutter, defocus, harsh lighting and real fisheye peripheries. At 65° the larger ARRAY16 run still missed 34 of 48. Do not use the 45/45 smaller stress suite as a guarantee.
2. **Scene selection.** Multiple prints share one profile and physical side. Suppression can remove pixels from a nearby or overlapping print. The first accepted subset may depend on discovery order. Measure crowded, mixed-size scenes before increasing the supported scope.
3. **False locks.** The extra dot test can reduce recall on poorly resolved pips. Keep the historical GRID glare and split-island tests alongside much larger field-negative corpora. A finite zero count cannot certify a deployment rate.
4. **Resource tradeoffs.** One common scratch size simplifies reuse but costs memory on small devices. Peak call-chain usage, failure-path latency and memory pressure under many simultaneous streams still need device measurements.
5. **Integration.** Apple ARM64, SwiftPM, Windows MSVC, Android and iOS were not executed natively here. CI definitions are present for macOS and Windows. The MSVC build selects scalar scoring. Validate platform exports, compiler-specific spills and binding layouts on the intended targets. No CI run on a remote service was requested.
6. **Compatibility.** This is a major ABI transition. There is no second legacy library. Keep public types, symbol maps, module, package metadata and all binding offsets together when merging. The fixed profile guard is part of the print geometry. Contrast, extra quiet border and bounded centered cutouts are configurable. Arbitrary guard redesigns and arbitrary logo placement are outside the API.
