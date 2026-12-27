import assert from 'node:assert/strict';
import {Backend, XRKeyMode, XRProfile} from './caracal.mjs';

export function testXR(simd, scalar) {
  const id = Uint8Array.from({length: 16}, (_, i) => (i * 19 + 42) & 255);
  const key = Uint8Array.from({length: 16}, (_, i) => i);
  for (const print of Object.values(XRProfile)) {
    const cells = [0, 18, 16, 20][print];
    const bits = [0, 15, 32, 128][print];
    const coded = [0, 160, 128, 240][print];
    const payload = id.slice();
    payload.fill(0, Math.ceil(bits / 8));
    const pitch = 24;
    const n = cells * pitch;
    const camera = {fx: 1400, fy: 1400, cx: (n - 1) / 2, cy: (n - 1) / 2};
    const side_m = 0.14;
    const prior = {
      rotation: [1,0,0,0,1,0,0,0,1],
      translation: [0, 0, side_m * camera.fx / ((cells - 2) * pitch)],
    };
    for (const secret of [false, true]) {
      const marker = {print, side_m, tenant: 0xfedcba98};
      if (secret) Object.assign(marker, {keyMode: XRKeyMode.SECRET, key});
      const encoded = simd.xrEncodeGrid(marker, payload);
      assert.equal(encoded.cells, cells);
      assert.equal(encoded.ink.length, cells * cells);
      assert.deepEqual(encoded, scalar.xrEncodeGrid(marker, payload));
      const svg = simd.xrRenderSvg(marker, payload);
      assert.ok(svg.includes('mm') && svg.includes('</svg>'));
      assert.equal(svg, scalar.xrRenderSvg(marker, payload));
      const image = simd.xrRender(marker, payload, n);
      assert.deepEqual(image, scalar.xrRender(marker, payload, n));
      for (let i = 0; i < cells * cells; ++i) {
        const offset = pitch * (Math.floor(i / cells) * n + i % cells);
        assert.equal(image[offset], encoded.ink[i] ? 0 : 255);
      }
      for (const occluded of [false, true]) {
        if (occluded) {
          const gap = print === XRProfile.ANCHOR ? 1 : 2;
          const fraction = [0, .55, .33, .25][print];
          const end = Math.round(pitch * (gap + fraction * (cells - 2 * gap)));
          for (let row = 0; row < n; ++row) image.fill(98, row * n, row * n + end);
        }
        for (const tracked of [false, true]) {
          const options = {marker, camera, prior: tracked ? prior : undefined};
          const hit = simd.xrDetect(image, n, n, options);
          assert.ok(hit, JSON.stringify({print, secret, occluded, tracked}));
          assert.deepEqual(hit, scalar.xrDetect(image, n, n, options));
          assert.deepEqual(hit, simd.xrDetect(image, n, n, {...options, backend: Backend.SCALAR}));
          assert.equal(hit.print, print);
          assert.equal(hit.tenant, marker.tenant);
          assert.equal(hit.payload_bits, bits);
          assert.deepEqual(hit.payload, payload);
          assert.equal(hit.visible.length, 30);
          assert.equal(hit.visible_cells < coded, occluded);
          assert.equal(hit.hard_errors, 0);
          assert.ok(hit.tests > 0 && hit.tests <= 64);
          assert.equal(hit.iterations, 2);
          assert.equal(hit.matched_markers, 1);
          assert.ok(hit.covariance_valid && hit.pose_cov[0] > 0);
          assert.ok(hit.points.length >= 6 && hit.points.length === hit.inliers);
          assert.ok(Math.abs(hit.translation[2] - prior.translation[2]) < .001);
        }
      }
      assert.equal(simd.xrDetect(image, n, n, {marker: {...marker, tenant: 3}, camera, prior}), null);
      assert.throws(() => simd.xrRender(marker, payload, n - 1), RangeError);
      assert.throws(() => simd.xrDetect(image, n, n, {marker, stride: n + 1, camera}), RangeError);
      assert.throws(() => simd.xrEncodeGrid(marker, payload.slice(1)), TypeError);
    }
  }
  const marker = {print: XRProfile.UUID128};
  assert.throws(() => simd.xrEncodeGrid({...marker, key}, id), RangeError);
  assert.throws(() => simd.xrEncodeGrid({...marker, keyMode: XRKeyMode.SECRET}, id), RangeError);
  assert.deepEqual(simd.xrEncodeGrid(marker, id), scalar.xrEncodeGrid(marker, id));
}

// Replay test_caracal_xr --parity on the raw C ABI. Compare every byte,
// including floating point, on clean, covered and tilted noisy frames.
export async function testNativeXR(binary, data) {
  const {instance: {exports: e}} = await WebAssembly.instantiate(binary, {});
  const config = Math.ceil(Number(e.__heap_base.value) / 64) * 64;
  const ws = config + 328, count = ws + 8, out = ws + 16, src = out + 2616;
  let pos = 0;
  for (let i = 0; i < 18; ++i) {
    const w = data.readUInt32LE(pos);
    pos += 4;
    const size = e.caracal_xr_workspace_size(w, w), scratch = src + w*w;
    const pages = Math.ceil((scratch + size - e.memory.buffer.byteLength) / 65536);
    if (pages > 0) e.memory.grow(pages);
    const bytes = new Uint8Array(e.memory.buffer);
    bytes.set(data.subarray(pos, pos + 328), config);
    pos += 328;
    bytes.set(data.subarray(pos, pos + w*w), src);
    pos += w*w;
    const v = new DataView(e.memory.buffer);
    v.setUint32(ws, scratch, true);
    v.setUint32(ws + 4, size, true);
    e.caracal_xr_detection_init(out);
    assert.equal(e.caracal_xr_detect(config, ws, src, w, w, w, out, count), 0);
    assert.equal(v.getInt32(count, true), 1);
    const expected = data.subarray(pos, pos + 2616);
    const actual = bytes.subarray(out, out + 2616);
    assert.deepEqual(actual, new Uint8Array(expected), 'native XR record ' + i);
    pos += 2616;
  }
  assert.equal(pos, data.length);
}
