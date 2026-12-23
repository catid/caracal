import assert from "node:assert/strict";
import { performance } from "node:perf_hooks";
import path from "node:path";
import { fileURLToPath } from "node:url";
import {
  loadCaracalWasm,
  CaracalProfile,
  CaracalBackend,
  CaracalFlags,
  CmsDesign,
  CmsBackend,
} from "./caracal.mjs";

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const distDir = process.argv[2] || path.resolve(__dirname, "../../build-wasm/dist");
const simdPath = path.join(distDir, "caracal_simd128.wasm");
const scalarPath = path.join(distDir, "caracal_scalar.wasm");

function assertFloat64BitExact(a, b, label) {
  assert.equal(a.length, b.length, `${label}: length mismatch`);
  const ba = new BigUint64Array(a.buffer, a.byteOffset, a.length);
  const bb = new BigUint64Array(b.buffer, b.byteOffset, b.length);
  for (let i = 0; i < a.length; ++i) {
    assert.equal(ba[i], bb[i], `${label}[${i}] bit mismatch: ${a[i]} vs ${b[i]}`);
  }
}

function renderCaracalScene(mod, dst, w, h, profile, id, tagPx, opts = {}) {
  const { bg = 128, lo = 12, hi = 235, mirror = false, invert = false, glare = false } = opts;
  dst.fill(bg);
  const x0 = Math.floor((w - tagPx) / 2);
  const y0 = Math.floor((h - tagPx) / 2);
  for (let ty = 0; ty < tagPx; ++ty) {
    const v = (ty + 0.5) / tagPx - 0.5;
    const rowOff = (y0 + ty) * w + x0;
    for (let tx = 0; tx < tagPx; ++tx) {
      let u = (tx + 0.5) / tagPx - 0.5;
      if (mirror) u = -u;
      let bit = mod.ink(profile, id, 0.0, u, v);
      if (invert) bit ^= 1;
      dst[rowOff + tx] = bit ? hi : lo;
    }
  }
  if (glare) {
    // 2x2 interior payload-cell specular glare patch (254 DN) to exercise
    // asymmetric-mask scoreAsymD4 (fwht_asym_wasm_simd128 vs fwht_asym_scalar).
    const gx0 = x0 + Math.floor(tagPx * (4.0 / 12.0));
    const gx1 = x0 + Math.floor(tagPx * (6.0 / 12.0));
    const gy0 = y0 + Math.floor(tagPx * (4.0 / 12.0));
    const gy1 = y0 + Math.floor(tagPx * (6.0 / 12.0));
    for (let gy = gy0; gy < gy1; ++gy)
      for (let gx = gx0; gx < gx1; ++gx)
        dst[gy * w + gx] = 254;
  }
}

function renderCmsScene(mod, dst, w, h, design, fill, id, tagPx, bg = 128) {
  const cx = (w - 1) * 0.5;
  const cy = (h - 1) * 0.5;
  for (let y = 0; y < h; ++y) {
    const v = (y - cy) / tagPx;
    const rowOff = y * w;
    for (let x = 0; x < w; ++x) {
      const u = (x - cx) / tagPx;
      if (Math.abs(u) > 0.5 || Math.abs(v) > 0.5) {
        dst[rowOff + x] = bg;
      } else {
        const bit = mod.cmsInk(design, fill, id, u, v);
        dst[rowOff + x] = bit < 0 ? bg : bit * 223 + 12;
      }
    }
  }
}

function benchLoop(fn, minMs = 220, warmup = 6) {
  for (let i = 0; i < warmup; ++i) fn();
  let iters = 0;
  const t0 = performance.now();
  while (performance.now() - t0 < minMs || iters < 5) {
    fn();
    ++iters;
  }
  const dtMs = performance.now() - t0;
  return { msPerCall: dtMs / iters, callsPerSec: (iters * 1000.0) / dtMs, iters };
}

async function main() {
  const simd = await loadCaracalWasm(simdPath);
  const scal = await loadCaracalWasm(scalarPath);

  assert.equal(simd.available(CaracalBackend.WASM_SIMD128), true);
  assert.equal(simd.available(CaracalBackend.SCALAR), true);
  assert.equal(scal.available(CaracalBackend.WASM_SIMD128), false);
  assert.equal(scal.available(CaracalBackend.SCALAR), true);

  assert.equal(simd.cmsAvailable(CmsBackend.WASM_SIMD128), true);
  assert.equal(simd.cmsAvailable(CmsBackend.SCALAR), true);
  assert.equal(scal.cmsAvailable(CmsBackend.WASM_SIMD128), false);
  assert.equal(scal.cmsAvailable(CmsBackend.SCALAR), true);

  // 1. Exhaustive random + codeword bit-exact parity on caracal_score & cms_coarse
  let rng = 0x9e3779b9 >>> 0;
  const nextRand = () => {
    rng ^= rng << 13;
    rng ^= rng >>> 17;
    rng ^= rng << 5;
    return rng >>> 0;
  };
  const samples = new Int8Array(64);
  for (let t = 0; t < 256; ++t) {
    if (t === 0) {
      samples.fill(0);
    } else if (t <= 32) {
      const id = (t * 113) % 3664;
      for (let i = 0; i < 64; ++i) {
        const bit = simd.ink(CaracalProfile.FAR, id, 0.0, ((i % 8) + 2.5) / 12.0 - 0.5, (Math.floor(i / 8) + 2.5) / 12.0 - 0.5);
        samples[i] = bit ? 104 : -104;
      }
    } else {
      for (let i = 0; i < 64; ++i) samples[i] = (nextRand() % 221) - 110;
    }
    const sSimd = simd.score(samples, CaracalBackend.WASM_SIMD128);
    const sScal = scal.score(samples, CaracalBackend.SCALAR);
    assert.deepEqual(sSimd, sScal, `caracal_score mismatch at trial ${t}`);

    const cSimd = simd.cmsCoarse(samples, CmsBackend.WASM_SIMD128);
    const cScal = scal.cmsCoarse(samples, CmsBackend.SCALAR);
    assert.deepEqual(cSimd, cScal, `cms_coarse mismatch at trial ${t}`);
  }
  console.log("[PASS] caracal_score & cms_coarse 256/256 bit-exact SIMD128 vs Scalar parity");

  // 2. Full-frame bit-exact parity + benchmarks for libcaracal (FAR, GRID, ARRAY16)
  const caracalCases = [
    { name: "CARACAL_FAR 720p (1280x720, far 168px)",  w: 1280, h: 720, profile: CaracalProfile.FAR,     id: 1337, tagPx: 168,  bg: 235, flags: CaracalFlags.NONE, mirror: false, invert: false },
    { name: "CARACAL_FAR 720p (1280x720, mir+inv)",    w: 1280, h: 720, profile: CaracalProfile.FAR,     id: 2491, tagPx: 180,  bg: 12,  flags: CaracalFlags.ALLOW_MIRRORED | CaracalFlags.ALLOW_INVERTED, mirror: true, invert: true },
    { name: "CARACAL_FAR VGA (640x480, 2x2 glare)",    w: 640,  h: 480, profile: CaracalProfile.FAR,     id: 1337, tagPx: 192,  bg: 235, flags: CaracalFlags.NONE, mirror: false, invert: false, glare: true },
    { name: "CARACAL_GRID 720p (1280x720, far 220px)", w: 1280, h: 720, profile: CaracalProfile.GRID,    id: 907,  tagPx: 220,  bg: 235, flags: CaracalFlags.NONE, mirror: false, invert: false },
    { name: "CARACAL_GRID VGA (640x480, closeup)",     w: 640,  h: 480, profile: CaracalProfile.GRID,    id: 907,  tagPx: 960,  bg: 235, flags: CaracalFlags.NONE, mirror: false, invert: false },
    { name: "CARACAL_ARRAY16 VGA (640x480, closeup)",  w: 640,  h: 480, profile: CaracalProfile.ARRAY16, id: 4011, tagPx: 640,  bg: 128, flags: CaracalFlags.NONE, mirror: false, invert: false },
  ];

  console.log("\n=== Node V8 Caracal + Multiscale M1/M3 Benchmarks (SIMD128 vs Scalar) ===");

  // Micro-benchmarks on 8-coset D4x{+-1} ML scorers
  for (let i = 0; i < 64; ++i) samples[i] = (nextRand() % 201) - 100;
  const bScoreScal = benchLoop(() => { for (let k = 0; k < 64; ++k) scal.score(samples, CaracalBackend.SCALAR); }, 180);
  const bScoreSimd = benchLoop(() => { for (let k = 0; k < 64; ++k) simd.score(samples, CaracalBackend.WASM_SIMD128); }, 180);
  console.log(
    `caracal_score (8-coset D4 ML)      | Scalar: ${(bScoreScal.callsPerSec * 64 / 1e3).toFixed(1)} k/s | ` +
    `SIMD128: ${(bScoreSimd.callsPerSec * 64 / 1e3).toFixed(1)} k/s (${(bScoreSimd.callsPerSec / bScoreScal.callsPerSec).toFixed(2)}x)`
  );

  const bCoarseScal = benchLoop(() => { for (let k = 0; k < 64; ++k) scal.cmsCoarse(samples, CmsBackend.SCALAR); }, 180);
  const bCoarseSimd = benchLoop(() => { for (let k = 0; k < 64; ++k) simd.cmsCoarse(samples, CmsBackend.WASM_SIMD128); }, 180);
  console.log(
    `cms_coarse (M1/M3 8-coset D4 ML)   | Scalar: ${(bCoarseScal.callsPerSec * 64 / 1e3).toFixed(1)} k/s | ` +
    `SIMD128: ${(bCoarseSimd.callsPerSec * 64 / 1e3).toFixed(1)} k/s (${(bCoarseSimd.callsPerSec / bCoarseScal.callsPerSec).toFixed(2)}x)`
  );

  for (const tc of caracalCases) {
    const detSimd = simd.createDetector(tc.w, tc.h);
    const detScal = scal.createDetector(tc.w, tc.h);
    renderCaracalScene(simd, detSimd.frameView(), tc.w, tc.h, tc.profile, tc.id, tc.tagPx, { bg: tc.bg, mirror: tc.mirror, invert: tc.invert, glare: !!tc.glare });
    detScal.frameView().set(detSimd.frameView());

    const cfg = { profile: tc.profile, fx: tc.w * 0.9, fy: tc.w * 0.9, sideM: 0.5, detectFlags: tc.flags };
    const rSimd = detSimd.detect(cfg);
    const rScal = detScal.detect(cfg);
    assert.equal(rSimd.length, 1, `${tc.name}: expected 1 detection`);
    assert.equal(rScal.length, 1, `${tc.name}: scalar expected 1 detection`);
    assert.equal(rSimd[0].id, tc.id, `${tc.name}: wrong id ${rSimd[0].id}`);
    assert.equal(rSimd[0].mirrored, tc.mirror ? 1 : 0);
    assert.equal(rSimd[0].inverted, tc.invert ? 1 : 0);
    assert.equal(rSimd[0].id, rScal[0].id);
    assert.equal(rSimd[0].poseValid, rScal[0].poseValid);
    assertFloat64BitExact(rSimd[0].corners, rScal[0].corners, `${tc.name} corners`);
    assertFloat64BitExact(rSimd[0].rotation, rScal[0].rotation, `${tc.name} rotation`);
    assertFloat64BitExact(rSimd[0].translation, rScal[0].translation, `${tc.name} translation`);

    const bScal = benchLoop(() => detScal.detect(cfg), 200, 4);
    const bSimd = benchLoop(() => detSimd.detect(cfg), 200, 4);
    console.log(
      `${tc.name.padEnd(34)} | Scalar: ${bScal.msPerCall.toFixed(2)} ms (${bScal.callsPerSec.toFixed(1)} FPS) | ` +
      `SIMD128: ${bSimd.msPerCall.toFixed(2)} ms (${bSimd.callsPerSec.toFixed(1)} FPS, ${(bSimd.callsPerSec / bScal.callsPerSec).toFixed(2)}x)`
    );

    detSimd.destroy();
    detScal.destroy();
  }

  // 3. Single-code multi-scale M1 & M3 bit-exact parity + benchmarks (Band 1 far + Band 3 close crop)
  const cmsCases = [
    { name: "CMS_M1 VGA (640x480, Band-1 far)",   w: 640, h: 480, design: CmsDesign.M1, fill: 80, id: 195, tagPx: 220,  expectBand: 1 },
    { name: "CMS_M1 VGA (640x480, Band-3 close)", w: 640, h: 480, design: CmsDesign.M1, fill: 80, id: 195, tagPx: 2700, expectBand: 3 },
    { name: "CMS_M3 VGA (640x480, Band-1 far)",   w: 640, h: 480, design: CmsDesign.M3, fill: 0,  id: 357, tagPx: 220,  expectBand: 1 },
    { name: "CMS_M3 VGA (640x480, Band-3 close)", w: 640, h: 480, design: CmsDesign.M3, fill: 0,  id: 357, tagPx: 2700, expectBand: 3 },
  ];

  for (const tc of cmsCases) {
    const msSimd = simd.createMultiscaleDetector(tc.w, tc.h);
    const msScal = scal.createMultiscaleDetector(tc.w, tc.h);
    renderCmsScene(simd, msSimd.frameView(), tc.w, tc.h, tc.design, tc.fill, tc.id, tc.tagPx);
    msScal.frameView().set(msSimd.frameView());

    const cfg = { design: tc.design, fill: tc.fill, fx: 600.0, fy: 600.0, cx: (tc.w - 1) * 0.5, cy: (tc.h - 1) * 0.5, gamma: 1.0 };
    const dSimd = msSimd.detect(cfg);
    const dScal = msScal.detect(cfg);
    assert.ok(dSimd !== null, `${tc.name}: SIMD128 failed to detect`);
    assert.ok(dScal !== null, `${tc.name}: Scalar failed to detect`);
    assert.equal(dSimd.id, tc.id, `${tc.name}: wrong id ${dSimd.id}`);
    assert.equal(dSimd.band, tc.expectBand, `${tc.name}: expected band ${tc.expectBand}, got ${dSimd.band}`);
    assert.equal(dSimd.id, dScal.id);
    assert.equal(dSimd.band, dScal.band);
    assert.equal(dSimd.mirrored, dScal.mirrored);
    assert.equal(dSimd.inverted, dScal.inverted);
    assertFloat64BitExact(dSimd.corners, dScal.corners, `${tc.name} corners`);
    assertFloat64BitExact(dSimd.rotation, dScal.rotation, `${tc.name} rotation`);
    assertFloat64BitExact(dSimd.translation, dScal.translation, `${tc.name} translation`);

    const bScal = benchLoop(() => msScal.detect(cfg), 200, 4);
    const bSimd = benchLoop(() => msSimd.detect(cfg), 200, 4);
    console.log(
      `${tc.name.padEnd(34)} | Scalar: ${bScal.msPerCall.toFixed(2)} ms (${bScal.callsPerSec.toFixed(1)} FPS) | ` +
      `SIMD128: ${bSimd.msPerCall.toFixed(2)} ms (${bSimd.callsPerSec.toFixed(1)} FPS, ${(bSimd.callsPerSec / bScal.callsPerSec).toFixed(2)}x)`
    );

    msSimd.destroy();
    msScal.destroy();
  }

  simd.destroy();
  scal.destroy();
  console.log("\n[PASS] All Caracal + Caracal-MS (M1/M3) WASM SIMD128 bit-exact parity & Node V8 benchmarks succeeded.");
}

main().catch((err) => {
  console.error(err);
  process.exit(1);
});
