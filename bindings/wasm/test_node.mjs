import {testVideo} from "./test_video.mjs";
import {readFile} from 'node:fs/promises';
import assert from 'node:assert/strict';
import {
  createCaracal,
  loadCaracalWasm,
  Status,
  Profile,
  XRKeyMode,
  XRProfile,
  DataSize,
  DataKeyMode,
  DataEffort,
  Backend,
  Model,
  Flag,
  DEFAULT_FLAGS,
  Logo,
  HandMode,
} from './caracal.mjs';
import {testNativeXR, testXR} from './test_xr.mjs';
import {testData} from './test_data.mjs';
import {testGeometry} from './test_geometry.mjs';

const wasmDir = new URL('../../build/wasm/', import.meta.url);
const simdPath = process.argv[2] ?? new URL('caracal_simd128.wasm', wasmDir);
const scalarPath = process.argv[3] ?? new URL('caracal_scalar.wasm', wasmDir);

const [simdBinary, scalarBinary, cHeader, dtsText, exportsText] = await Promise.all([
  readFile(simdPath),
  readFile(scalarPath),
  readFile(new URL('../../include/caracal/caracal.h', import.meta.url), 'utf8'),
  readFile(new URL('./caracal.d.ts', import.meta.url), 'utf8'),
  readFile(new URL('../../src/caracal.exports', import.meta.url), 'utf8'),
]);

// 1. Raw wasm32 C99 geometry suite on BOTH SIMD128 and Scalar modules
await testGeometry(simdBinary);
await testGeometry(scalarBinary);

const apiSimd = await createCaracal(simdBinary);
const apiScalar = await createCaracal(scalarBinary);
assert.equal(apiSimd.backend, Backend.WASM_SIMD128);
assert.equal(apiScalar.backend, Backend.SCALAR);
assert.equal(apiSimd.version, '1.1.0');
assert.equal(apiSimd.abiVersion, 1);
assert.equal(apiSimd.available(Backend.WASM_SIMD128), true);
assert.equal(apiScalar.available(Backend.WASM_SIMD128), false);

// 2. Header, .exports, and .d.ts enum & symbol parity check
{
  const {instance: simdInst} = await WebAssembly.instantiate(simdBinary, {});
  const {instance: scalarInst} = await WebAssembly.instantiate(scalarBinary, {});
  const expectedExports = exportsText
    .trim()
    .split(/\s+/)
    .map(s => s.replace(/^_/, ''));
  assert.equal(expectedExports.length, 61);
  assert.equal(
    expectedExports.filter(x => !x.startsWith('caracal_xr_') && !x.startsWith('caracal_data_')).length,
    33,
  );
  assert.equal(expectedExports.filter(x => x.startsWith('caracal_xr_')).length, 14);
  assert.equal(expectedExports.filter(x => x.startsWith('caracal_data_')).length, 14);
  for (const sym of expectedExports) {
    assert.equal(typeof simdInst.exports[sym], 'function', `missing SIMD128 export ${sym}`);
    assert.equal(typeof scalarInst.exports[sym], 'function', `missing Scalar export ${sym}`);
    assert.match(cHeader, new RegExp(`\\b${sym}\\b`), `export ${sym} missing from caracal.h`);
  }

  const parseEnum = typeName => {
    const m = cHeader.match(new RegExp(`typedef\\s+enum\\s*\\{([^}]*)\\}\\s*${typeName}\\s*;`));
    assert.ok(m, `enum ${typeName} not found in caracal.h`);
    const entries = {};
    let nextVal = 0;
    for (const raw of m[1].replace(/\/\*[\s\S]*?\*\//g, '').split(',')) {
      const tok = raw.trim();
      if (!tok) continue;
      const parts = tok.split('=').map(x => x.trim());
      if (parts.length === 2) nextVal = Number(parts[1]);
      entries[parts[0]] = nextVal++;
    }
    return entries;
  };

  assert.deepEqual(parseEnum('caracal_status_t'), {
    CARACAL_OK: Status.OK,
    CARACAL_INVALID_ARGUMENT: Status.INVALID_ARGUMENT,
    CARACAL_ABI_MISMATCH: Status.ABI_MISMATCH,
    CARACAL_BUFFER_TOO_SMALL: Status.BUFFER_TOO_SMALL,
    CARACAL_UNSUPPORTED_BACKEND: Status.UNSUPPORTED_BACKEND,
    CARACAL_DEGENERATE: Status.DEGENERATE,
    CARACAL_NO_CONVERGENCE: Status.NO_CONVERGENCE,
  });
  assert.deepEqual(parseEnum('caracal_profile_t'), {
    CARACAL_FAR: Profile.FAR,
    CARACAL_GRID: Profile.GRID,
    CARACAL_ARRAY16: Profile.ARRAY16,
    CARACAL_SC2: Profile.SC2,
  });
  assert.deepEqual(parseEnum('caracal_xr_profile_t'), {
    CARACAL_XR_ANCHOR: XRProfile.ANCHOR,
  });
  assert.deepEqual(parseEnum('caracal_xr_key_mode_t'), {
    CARACAL_XR_PUBLIC: XRKeyMode.PUBLIC, CARACAL_XR_SECRET: XRKeyMode.SECRET,
  });
  assert.deepEqual(parseEnum('caracal_data_size_t'), {
    CARACAL_DATA_16B: DataSize.DATA_16B,
    CARACAL_DATA_32B: DataSize.DATA_32B,
    CARACAL_DATA_64B: DataSize.DATA_64B,
  });
  assert.deepEqual(parseEnum('caracal_data_key_mode_t'), {
    CARACAL_DATA_PUBLIC: DataKeyMode.PUBLIC,
    CARACAL_DATA_SECRET: DataKeyMode.SECRET,
  });
  assert.deepEqual(parseEnum('caracal_data_effort_t'), {
    CARACAL_DATA_ULTRA_FAST: DataEffort.ULTRA_FAST,
    CARACAL_DATA_FAST: DataEffort.FAST,
    CARACAL_DATA_BALANCED: DataEffort.BALANCED,
    CARACAL_DATA_DEEP: DataEffort.DEEP,
  });
  assert.deepEqual(parseEnum('caracal_backend_t'), {
    CARACAL_AUTO: Backend.AUTO,
    CARACAL_SCALAR: Backend.SCALAR,
    CARACAL_AVX2: Backend.AVX2,
    CARACAL_AVX512BW: Backend.AVX512BW,
    CARACAL_NEON: Backend.NEON,
    CARACAL_WASM_SIMD128: Backend.WASM_SIMD128,
  });
  assert.deepEqual(parseEnum('caracal_model_t'), {
    CARACAL_PINHOLE: Model.PINHOLE,
    CARACAL_BROWN_CONRADY: Model.BROWN_CONRADY,
    CARACAL_KANNALA_BRANDT: Model.KANNALA_BRANDT,
  });
  assert.deepEqual(parseEnum('caracal_detect_flags_t'), {
    CARACAL_FLAG_NONE: Flag.NONE,
    CARACAL_FLAG_ALLOW_MIRRORED: Flag.ALLOW_MIRRORED,
    CARACAL_FLAG_ALLOW_INVERTED: Flag.ALLOW_INVERTED,
    CARACAL_FLAG_POSE: Flag.POSE,
    CARACAL_FLAG_REFINE: Flag.REFINE,
    CARACAL_FLAG_UNDISTORT: Flag.UNDISTORT,
    CARACAL_FLAG_FAST: Flag.FAST,
    CARACAL_FLAG_MOTION_BLUR: Flag.MOTION_BLUR,
  });
  assert.equal(DEFAULT_FLAGS, Flag.POSE | Flag.REFINE | Flag.UNDISTORT);
  assert.deepEqual(parseEnum('caracal_logo_t'), {
    CARACAL_LOGO_NONE: Logo.NONE,
    CARACAL_LOGO_RECT: Logo.RECT,
    CARACAL_LOGO_CIRCLE: Logo.CIRCLE,
  });
  assert.deepEqual(parseEnum('caracal_hand_mode_t'), {
    CARACAL_EYE_IN_HAND: HandMode.EYE_IN_HAND,
    CARACAL_EYE_TO_HAND: HandMode.EYE_TO_HAND,
  });

  for (const name of [
    'Status',
    'Profile',
    'XRProfile',
    'XRKeyMode',
    'XRDetection',
    'DataSize',
    'DataKeyMode',
    'DataEffort',
    'DataPrint',
    'DataOptions',
    'DataDetection',
    'dataDetect',
    'Backend',
    'Model',
    'Flag',
    'Logo',
    'HandMode',
    'meshXy',
  ]) {
    assert.ok(dtsText.includes(name), `caracal.d.ts missing ${name}`);
  }
  for (let s = 0; s <= 6; ++s) {
    assert.ok(apiSimd.statusString(s).length > 0 && apiSimd.statusString(s) !== 'unknown status');
  }
  for (let b = 0; b <= 5; ++b) {
    assert.ok(apiSimd.backendName(b).length > 0 && apiSimd.backendName(b) !== 'unknown');
  }
}

testXR(apiSimd, apiScalar);
testData(apiSimd, apiScalar);
await testVideo(simdBinary, apiSimd);
await testVideo(scalarBinary, apiScalar);
if (process.env.CARACAL_XR_PARITY) {
  const vectors = await readFile(process.env.CARACAL_XR_PARITY);
  await testNativeXR(simdBinary, vectors);
  await testNativeXR(scalarBinary, vectors);
  console.log('PASS 6 native XR Anchor detections byte-for-byte in both WASM modules');
}

// 3. Bit-exact SIMD128 == Scalar parity across all 4 profiles + meshXy exposure
for (const profile of Object.values(Profile)) {
  const n = profile === Profile.ARRAY16 ? 240 : 275;
  const imgSimd = apiSimd.render(profile, 195, n);
  const imgScalar = apiScalar.render(profile, 195, n);
  assert.deepEqual(imgSimd, imgScalar);

  const svgSimd = apiSimd.renderSvg(profile, 195, 120.0);
  const svgScalar = apiScalar.renderSvg(profile, 195, 120.0);
  assert.equal(svgSimd, svgScalar);
  assert.ok(svgSimd.startsWith('<svg') && svgSimd.includes('</svg>'));

  const camera = {fx: 600, fy: 600, cx: (n - 1) / 2, cy: (n - 1) / 2};
  const rSimd = apiSimd.detect(imgSimd, n, n, {profile, camera, points: true, side_m: 0.3});
  const rSimdScalarBackend = apiSimd.detect(imgSimd, n, n, {
    profile,
    camera,
    backend: Backend.SCALAR,
    points: true,
    side_m: 0.3,
  });
  const rScalar = apiScalar.detect(imgScalar, n, n, {profile, camera, points: true, side_m: 0.3});

  assert.equal(rSimd.length, 1);
  assert.deepEqual(rSimd, rSimdScalarBackend);
  assert.deepEqual(rSimd, rScalar);
  assert.equal(rSimd[0].id, 195);
  assert.ok(rSimd[0].points.length >= 4 && rSimd[0].covariance_valid && rSimd[0].pose_ambiguity >= 1);
  assert.ok(rSimd[0].pose_valid && Math.abs(rSimd[0].translation[2] - 180 / (n * 0.8)) < 0.03);
  if (profile === Profile.ARRAY16) {
    assert.ok(rSimd[0].mesh_count >= 16);
    assert.equal(rSimd[0].meshXy.length, rSimd[0].mesh_count * 2);
    assert.deepEqual(rSimd[0].meshXy, rSimd[0].mesh_xy);
  }
}

// 3b. Asymmetric erasureMask (0x0303n 2x2 corner glare) SIMD128 == Scalar parity exercising scoreAsymD4
for (const profile of [Profile.FAR, Profile.GRID]) {
  const n = 264;
  const img = apiSimd.render(profile, 195, n);
  // Burn a 2x2 cell asymmetric glare block over top-left payload cells (0,0),(1,0),(0,1),(1,1)
  const wCells = profile === Profile.FAR ? 12 : 11;
  const quiet = 0.125;
  const cellPx = n / (wCells * (1 + 2 * quiet));
  const payloadStart = Math.floor((n - 8 * cellPx) / 2);
  const glareEnd = Math.ceil(payloadStart + 2 * cellPx);
  for (let y = payloadStart; y < glareEnd; ++y) {
    for (let x = payloadStart; x < glareEnd; ++x) {
      img[y * n + x] = 255;
    }
  }
  const camera = {fx: 600, fy: 600, cx: (n - 1) / 2, cy: (n - 1) / 2};
  const erasureMask = 0x0000000000000303n;
  const dSimd = apiSimd.detect(img, n, n, {profile, camera, erasureMask, side_m: 0.3});
  const dSimdScalar = apiSimd.detect(img, n, n, {
    profile,
    camera,
    erasureMask,
    backend: Backend.SCALAR,
    side_m: 0.3,
  });
  const dScalar = apiScalar.detect(img, n, n, {profile, camera, erasure_mask: erasureMask, side_m: 0.3});
  assert.equal(dSimd.length, 1);
  assert.equal(dSimd[0].id, 195);
  assert.deepEqual(dSimd, dSimdScalar);
  assert.deepEqual(dSimd, dScalar);
}

// 4. Hostile WASM Contract Suite
{
  const n = 128;
  const validGray = new Uint8Array(n * n);

  // (a) Undersized AND oversized Uint8Array rejection before C write
  assert.throws(() => apiSimd.detect(validGray.subarray(1), n, n), RangeError);
  assert.throws(() => apiSimd.detect(new Uint8Array(n * n + 1), n, n), RangeError);
  const stride = 160;
  assert.equal(apiSimd.detect(new Uint8Array((n - 1) * stride + n), n, n, {stride}).length, 0);
  assert.equal(apiSimd.detect(new Uint8Array(n * stride), n, n, {stride}).length, 0);
  assert.throws(() => apiSimd.detect(new Uint8Array((n - 1) * stride + n - 1), n, n, {stride}), RangeError);
  assert.throws(() => apiSimd.detect(new Uint8Array(n * stride + 1), n, n, {stride}), RangeError);
  assert.throws(() => apiSimd.detect([1, 2, 3], n, n), TypeError);

  // (b) allocAligned & 32-bit ToInt32 overflow rejection + >>> 0 unsigned pointer check
  for (const badSize of [-1, 0, 1.5, NaN, Infinity, 0x7fffff01, 0x80000000, 0x100000000]) {
    assert.throws(() => apiSimd.allocAligned(badSize, 64), RangeError);
  }
  for (const badAlign of [-8, 0, 3, 7, 48, 131072, NaN]) {
    assert.throws(() => apiSimd.allocAligned(256, badAlign), RangeError);
  }
  assert.throws(() => apiSimd.detect(validGray, n, n, {stride: 0x2000000}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {capacity: 70000}), RangeError);

  const blk = apiSimd.allocAligned(1024, 64);
  assert.equal(blk.ptr % 64, 0);
  assert.ok(blk.ptr > 0 && Number.isInteger(blk.ptr));
  assert.equal(blk.bytes, 1024);
  blk.view()[0] = 0x5a;
  assert.equal(blk.view()[0], 0x5a);
  blk.free();
  assert.throws(() => blk.view(), /freed/);
  assert.throws(() => blk.ptr, /freed/);
  assert.throws(() => blk.bytes, /freed/);
  assert.throws(() => blk.free(), /double free/);

  // (e) Invalid selectors, non-finite camera values, and mismatched arguments
  assert.throws(() => apiSimd.detect(validGray, n, n, {profile: 4}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {backend: 6}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {flags: 128}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {extraFlags: 128}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {stride: n - 1}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {side_m: NaN}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {camera: {fx: NaN, fy: 500, cx: 63.5, cy: 63.5}}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {camera: {fx: Infinity, fy: 500, cx: 63.5, cy: 63.5}}), RangeError);
  assert.throws(() => apiSimd.detect(validGray, n, n, {seed: {rotation: [1, 2], translation: [0, 0, 1]}}), RangeError);
  assert.throws(() => apiSimd.score(new Int8Array(63)), RangeError);
  assert.throws(() => apiSimd.undistortPoint({fx: 500, fy: 500, cx: 50, cy: 50}, NaN, 10), RangeError);

  // Valid score, undistortPoint, and logoMask smoke checks
  const samples = new Int8Array(64);
  for (let k = 0; k < 64; ++k) {
    samples[k] = apiSimd.ink(Profile.FAR, 42, 0, (k % 8 - 3.5) / 12, (Math.floor(k / 8) - 3.5) / 12) ? 90 : -90;
  }
  const sc = apiSimd.score(samples);
  assert.equal(sc.id, 42);
  const uv = apiSimd.undistortPoint({fx: 500, fy: 500, cx: 64, cy: 64}, 64, 64);
  assert.equal(uv.u, 64);
  assert.equal(uv.v, 64);
  assert.equal(apiSimd.logoMask({profile: Profile.FAR, logo: Logo.CIRCLE, logo_width: 0.2}), 0x0000183c3c180000n);

  // (b2) Motion blur flag, allocAligned memory.grow detachment safety, and erasureMask validation
  {
    const freshApi = await createCaracal(simdBinary);
    const sz = 256;
    const sharpTile = freshApi.render(Profile.GRID, 195, sz, 0.16);
    // Apply 9-tap horizontal motion blur so MOTION_BLUR flag is exercised!
    const blurTile = new Uint8Array(sz * sz);
    for (let y = 0; y < sz; ++y) {
      for (let x = 0; x < sz; ++x) {
        let s = 0;
        for (let d = -4; d <= 4; ++d) {
          const xx = Math.max(0, Math.min(sz - 1, x + d));
          s += sharpTile[y * sz + xx];
        }
        blurTile[y * sz + x] = Math.round(s / 9);
      }
    }
    const mbHits = freshApi.detect(blurTile, sz, sz, {
      profile: Profile.GRID,
      extraFlags: Flag.MOTION_BLUR,
      camera: {fx: 500, fy: 500, cx: 127.5, cy: 127.5},
    });
    assert.equal(mbHits.length, 1);
    assert.equal(mbHits[0].id, 195);
    assert.equal(mbHits[0].pose_valid, true);

    // Multi-marker capacity > 1 works out of the box without any extra flag
    const twoCanvas = new Uint8Array(560 * 280).fill(235);
    const tileA = freshApi.render(Profile.GRID, 41, 240);
    const tileB = freshApi.render(Profile.GRID, 219, 240);
    for (let y = 0; y < 240; ++y) {
      twoCanvas.set(tileA.subarray(y * 240, (y + 1) * 240), (20 + y) * 560 + 20);
      twoCanvas.set(tileB.subarray(y * 240, (y + 1) * 240), (20 + y) * 560 + 300);
    }
    const twoHits = freshApi.detect(twoCanvas, 560, 280, {
      profile: Profile.GRID,
      capacity: 4,
      camera: {fx: 500, fy: 500, cx: 279.5, cy: 139.5},
    });
    assert.deepEqual(twoHits.map(h => h.id), [41, 219]);

    // Pass allocAligned().view() directly into a detect() call whose
    // large capacity forces WebAssembly.Memory.grow() (detaching the previous view)
    const freshGrow = await createCaracal(simdBinary);
    const aligned = freshGrow.allocAligned(sz * sz, 64);
    const wasmView = aligned.view();
    wasmView.set(sharpTile);
    const growHits = freshGrow.detect(wasmView, sz, sz, {
      profile: Profile.GRID,
      capacity: 512,
      points: true,
      camera: {fx: 500, fy: 500, cx: 127.5, cy: 127.5},
    });
    assert.equal(growHits.length, 1);
    assert.equal(growHits[0].id, 195);
    aligned.free();

    // Unsafe JS number > 2^53-1 or negative/overflow BigInt erasureMask
    assert.throws(
      () => freshApi.detect(sharpTile, sz, sz, {erasureMask: Number.MAX_SAFE_INTEGER + 1}),
      RangeError,
    );
    assert.throws(
      () => freshApi.detect(sharpTile, sz, sz, {erasureMask: -1n}),
      RangeError,
    );
    assert.throws(
      () => freshApi.detect(sharpTile, sz, sz, {erasureMask: 1n << 64n}),
      RangeError,
    );
    const farTile = freshApi.render(Profile.FAR, 195, sz, 0.16);
    const emHits = freshApi.detect(farTile, sz, sz, {
      profile: Profile.FAR,
      erasureMask: 0x0000001818000000n,
      camera: {fx: 500, fy: 500, cx: 127.5, cy: 127.5},
    });
    assert.equal(emHits.length, 1);
    assert.equal(emHits[0].id, 195);
    freshApi.destroy();
    freshGrow.destroy();
  }

  // (c) Post-destroy UAF protection on EVERY method and getter
  const postAlloc = apiSimd.allocAligned(256, 64);
  apiSimd.destroy();
  assert.throws(() => postAlloc.view(), /destroyed/);
  assert.throws(() => postAlloc.ptr, /destroyed/);
  assert.throws(() => postAlloc.free(), /destroyed/);
  assert.throws(() => apiSimd.backend, /destroyed/);
  assert.throws(() => apiSimd.version, /destroyed/);
  assert.throws(() => apiSimd.abiVersion, /destroyed/);
  assert.throws(() => apiSimd.availableBackends, /destroyed/);
  assert.throws(() => apiSimd.activeBackend(0), /destroyed/);
  assert.throws(() => apiSimd.backendName(0), /destroyed/);
  assert.throws(() => apiSimd.available(1), /destroyed/);
  assert.throws(() => apiSimd.statusString(0), /destroyed/);
  assert.throws(() => apiSimd.printWidth(0), /destroyed/);
  assert.throws(() => apiSimd.ink(0, 0, 0, 0, 0), /destroyed/);
  assert.throws(() => apiSimd.score(samples), /destroyed/);
  assert.throws(() => apiSimd.undistortPoint({fx: 500, fy: 500, cx: 0, cy: 0}, 0, 0), /destroyed/);
  assert.throws(() => apiSimd.logoMask({profile: 0}), /destroyed/);
  assert.throws(() => apiSimd.render(0, 0, 64), /destroyed/);
  assert.throws(() => apiSimd.renderSvg(0, 0), /destroyed/);
  assert.throws(() => apiSimd.detect(validGray, n, n), /destroyed/);
  assert.throws(() => apiSimd.dataEncodeGrid({size: 1}, new Uint8Array(16)), /destroyed/);
  assert.throws(() => apiSimd.dataRender({size: 1}, new Uint8Array(16), 260), /destroyed/);
  assert.throws(() => apiSimd.dataRenderSvg({size: 1}, new Uint8Array(16)), /destroyed/);
  assert.throws(
    () => apiSimd.dataDetect(validGray, n, n, {marker: {size: 1}, camera: {fx: 500, fy: 500, cx: 63.5, cy: 63.5}}),
    /destroyed/,
  );
  assert.throws(() => apiSimd.allocAligned(64, 16), /destroyed/);
  apiScalar.free();
  assert.throws(() => apiScalar.backend, /destroyed/);
}

// 5. loadCaracalWasm HTTP resp.ok rejection check
{
  const origFetch = globalThis.fetch;
  globalThis.fetch = async () => ({ok: false, status: 404, statusText: 'Not Found', arrayBuffer: async () => new ArrayBuffer(0)});
  try {
    await assert.rejects(() => loadCaracalWasm('https://example.invalid/caracal.wasm'), /404/);
  } finally {
    globalThis.fetch = origFetch;
  }
}
console.log('PASS all 6 Caracal 1.0 profiles (FAR, GRID, ARRAY16, SC2, XR Anchor, Data 16/32/64B) bit-exact SIMD128 == Scalar, 9-view geometry, and WASM contract suite');
