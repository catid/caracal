# Caracal for WebAssembly

The JavaScript wrapper supports `scalar`, `simd128` and `relaxed_simd128`. All three modules export the 61 `CARACAL_1.0` functions and have zero host imports. See [module sizes](../../docs/BENCHMARKS.md#detection-records-and-module-sizes) for the raw and Brotli-compressed byte counts.

Use [`detect`](../../docs/USAGE.md#7-which-language-interface-should-i-use) for FAR, GRID, ARRAY16 and SC2, `xrDetect` for a single monochrome XR print, or `dataDetect` for 16, 32 and 64-byte printable optical data tags.

From the repository root, build and test the two standard modules with Clang, LLVM tools, `wasm-ld` and WASI headers. Set `WASI_SYSROOT` if the build script needs help finding the headers.

```sh
scripts/build_wasm.sh
node bindings/wasm/test_node.mjs
```

Run `WASM_RELAXED_SIMD=ON scripts/build_wasm.sh` to add `build/wasm/caracal_relaxed_simd128.wasm`. Call `loadCaracalWasmAuto(readBytes)` with an async function that returns bytes for a filename or `null` if the file is missing. It tries Relaxed SIMD, SIMD128 and scalar in order and returns `{ tier, codec }`.

## How do I print and track a monochrome XR marker?

Save this as `xr.mjs` at the repository root and run `node xr.mjs`. On an engine without SIMD128, load `build/wasm/caracal_scalar.wasm`. In a browser, import `loadCaracalWasm` and call `await loadCaracalWasm(url)` with the URL of the chosen module.

```js
import { readFile } from 'node:fs/promises';
import { createCaracal, XRProfile } from './bindings/wasm/caracal.mjs';

const api = await createCaracal(await readFile('build/wasm/caracal_simd128.wasm'));
try {
    const marker = { print: XRProfile.ANCHOR, side_m: 0.140 };
    const payload = new Uint8Array(16);
    new DataView(payload.buffer).setUint16(0, 195, true);
    const { cells, ink } = api.xrEncodeGrid(marker, payload);
    const svg = api.xrRenderSvg(marker, payload);
    const n = cells * 16;
    const gray = api.xrRender(marker, payload, n);
    const camera = { fx: 1400, fy: 1400, cx: (n - 1) / 2, cy: (n - 1) / 2 };
    const hit = api.xrDetect(gray, n, n, { marker, camera });
    if (!hit || !hit.payload.every((v, i) => v === payload[i])) {
        throw new Error('expected Anchor 195');
    }
    const tracked = api.xrDetect(gray, n, n, { marker, camera, seed: hit });
    if (tracked) console.log('Depth', tracked.translation[2].toFixed(3), 'm');
} finally {
    api.destroy();
}
```

Use `XRProfile.ANCHOR` with a 16-byte `Uint8Array`. Write the 15-bit ID (0–32767) little-endian in the first two bytes and leave all unused bits zero.

`xrEncodeGrid` returns the padded side and row-major ink bytes (1 for ink). `xrRenderSvg` returns a string. `xrRender` returns a grayscale `Uint8Array`. Use an integer pitch of at least 12 pixels per cell.

Measure `side_m` across the 16 cells of the borderless Anchor. The one-cell white margin on each edge brings the padded side to 18 cells. At 16 pixels per cell the marker spans 256 pixels and the expected depth is **0.766 m**.

By default `keyMode` is `XRKeyMode.PUBLIC` and you omit `key`. For secret mode, import `XRKeyMode`, set `keyMode: XRKeyMode.SECRET` and supply a private, nonzero 16-byte `Uint8Array` as `key`. Use the same `tenant` and key settings for rendering and detection.

## How do I read live frames?

Reuse the instance and pass `api.xrDetect(gray, width, height, { marker, camera, stride })` a grayscale `Uint8Array` and calibrated intrinsics. The byte stride defaults to the width. The wrapper copies the frame into its arena. Invalid arguments throw. A miss returns `null`.

For tracking, supply `seed` with a nine-element row-major `rotation` and a three-element `translation` in meters. A recent `XRDetection` has both arrays. Omit the seed when you lose the marker. The [TypeScript declarations](caracal.d.ts) list the optional backend, rolling-shutter and measurement noise settings.

`points` holds measured sensor observations. `extrapolated_mask` flags projected `corners`. `visible_cells` counts coded cells with evidence, `hard_errors` counts disagreements (at most four) and `tests` counts exact 40-bit checks (at most 64).

[C API](../../docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) · [XR timings](../../docs/BENCHMARKS.md#monochrome-xr--2d-toroidal-ztcc-32-benchmarks)

## How do I print and decode an optical data tag?

Import `DataSize` (`DATA_16B`, `DATA_32B`, `DATA_64B`) and pass `side_m` measured across the dark outer frame (excluding the 2-cell white quiet zone). Use at least 8 whole pixels per padded cell (`26`, `32` or `40` cells) in `dataRender`.

```js
import { readFile } from 'node:fs/promises';
import { createCaracal, DataSize } from './bindings/wasm/caracal.mjs';

const api = await createCaracal(await readFile('build/wasm/caracal_simd128.wasm'));
try {
    const marker = { size: DataSize.DATA_32B, side_m: 0.140 };
    const payload = new TextEncoder().encode('Caracal-tag-wasm-data-tag-32B!!!');
    const { cells } = api.dataEncodeGrid(marker, payload);
    const n = cells * 12;
    const gray = api.dataRender(marker, payload, n);
    const camera = { fx: 1200, fy: 1200, cx: (n - 1) / 2, cy: (n - 1) / 2 };
    const hit = api.dataDetect(gray, n, n, { marker, camera });
    if (!hit || hit.payload_bytes !== 32) throw new Error('expected 32 B tag');
    console.log('Depth', hit.translation[2].toFixed(3), 'm');
} finally {
    api.destroy();
}
```

[C99 contract](../../docs/USAGE.md#how-do-i-print-and-decode-an-optical-data-tag)
