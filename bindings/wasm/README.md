# Caracal for WebAssembly

The [JavaScript wrapper](caracal.mjs) loads a freestanding SIMD128 or scalar module. Both have zero host imports. Choose the module before instantiation. Use [`detect`](../../docs/USAGE.md#7-which-language-interface-should-i-use) for FAR, GRID, ARRAY16 and SC2, or `xrDetect` for a single monochrome XR print.

From the repository root, build and test both modules with Clang, LLVM tools, `wasm-ld` and WASI headers. Set `WASI_SYSROOT` if the [build script](../../scripts/build_wasm.sh) needs help finding the headers.

```sh
scripts/build_wasm.sh
node bindings/wasm/test_node.mjs
```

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
    const tracked = api.xrDetect(gray, n, n, { marker, camera, prior: hit });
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

For tracking, supply `prior` with a nine-element row-major `rotation` and a three-element `translation` in meters. A previous `XRDetection` has both arrays. Omit the prior when you lose the marker. The [TypeScript declarations](caracal.d.ts) list the optional backend, rolling-shutter and measurement noise settings.

`points` holds measured sensor observations. `extrapolated_mask` flags projected `corners`. `visible_cells` counts coded cells with evidence, `hard_errors` counts disagreements (at most four) and `tests` counts exact 40-bit checks (at most 64).

[XR tests](test_xr.mjs) · [C API](../../docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) · [XR timings](../../docs/BENCHMARKS.md#monochrome-xr--2d-toroidal-ztcc-32-benchmarks)
