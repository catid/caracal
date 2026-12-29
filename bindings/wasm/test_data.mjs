import assert from 'node:assert/strict';
import {Backend, DataEffort, DataKeyMode, DataSize} from './caracal.mjs';

export function testData(simd, scalar) {
  const specs = [
    {size: DataSize.DATA_16B, bytes: 16, cells: 26, frameCells: 22},
    {size: DataSize.DATA_32B, bytes: 32, cells: 32, frameCells: 28},
    {size: DataSize.DATA_64B, bytes: 64, cells: 40, frameCells: 36},
  ];
  const key = Uint8Array.from({length: 16}, (_, i) => 0x21 + 13 * i);

  for (const sp of specs) {
    const payload = Uint8Array.from({length: sp.bytes}, (_, i) => (0x80 + i * 29 + sp.bytes) & 0xff);
    const pitch = 12;
    const n = sp.cells * pitch;
    const camera = {fx: 900, fy: 900, cx: (n - 1) / 2, cy: (n - 1) / 2};
    const side_m = 0.12;
    const expectedZ = (side_m * camera.fx) / (sp.frameCells * pitch);

    for (const secret of [false, true]) {
      const marker = {size: sp.size, side_m, tenant: 0x13572468};
      if (secret) Object.assign(marker, {keyMode: DataKeyMode.SECRET, key});

      const encoded = simd.dataEncodeGrid(marker, payload);
      assert.equal(encoded.cells, sp.cells);
      assert.equal(encoded.ink.length, sp.cells * sp.cells);
      assert.deepEqual(encoded, scalar.dataEncodeGrid(marker, payload));

      const svg = simd.dataRenderSvg(marker, payload);
      assert.ok(svg.startsWith('<svg ') && svg.includes('mm') && svg.includes('</svg>'));
      assert.equal(svg, scalar.dataRenderSvg(marker, payload));

      const image = simd.dataRender(marker, payload, n);
      assert.deepEqual(image, scalar.dataRender(marker, payload, n));
      for (let i = 0; i < sp.cells * sp.cells; ++i) {
        const offset = pitch * (Math.floor(i / sp.cells) * n + (i % sp.cells));
        assert.equal(image[offset], encoded.ink[i] ? 0 : 255);
      }

      for (const effort of [
        DataEffort.ULTRA_FAST,
        DataEffort.FAST,
        DataEffort.BALANCED,
        DataEffort.DEEP,
      ]) {
        const options = {marker, camera, effort, maxVerifyCalls: 32};
        const hit = simd.dataDetect(image, n, n, options);
        assert.ok(hit, JSON.stringify({size: sp.size, secret, effort}));
        assert.deepEqual(hit, scalar.dataDetect(image, n, n, options));
        assert.deepEqual(hit, simd.dataDetect(image, n, n, {...options, backend: Backend.SCALAR}));
        assert.equal(hit.size, sp.size);
        assert.equal(hit.tenant, marker.tenant);
        assert.equal(hit.payload_bytes, sp.bytes);
        assert.deepEqual(hit.payload, payload);
        assert.ok(hit.verify_calls >= 1 && hit.verify_calls <= 32);
        assert.ok(hit.mask_id >= 0 && hit.mask_id < 4);
        assert.equal(hit.matched_markers, 1);
        assert.ok(hit.inliers >= 4 && hit.inliers <= 9);
        assert.ok(hit.covariance_valid && hit.pose_cov[0] > 0);
        assert.ok(Math.abs(hit.translation[2] - expectedZ) < 0.01);
      }

      // Strided frame & rejections
      const stride = n + 9;
      const strided = new Uint8Array(n * stride).fill(235);
      for (let y = 0; y < n; ++y) {
        strided.set(image.subarray(y * n, (y + 1) * n), y * stride);
      }
      const sHit = simd.dataDetect(strided, n, n, {marker, camera, stride});
      assert.ok(sHit && sHit.payload_bytes === sp.bytes);
      assert.deepEqual(sHit.payload, payload);

      assert.equal(simd.dataDetect(image, n, n, {marker: {...marker, tenant: 9}, camera}), null);
      const otherSize = sp.size === DataSize.DATA_16B ? DataSize.DATA_32B : DataSize.DATA_16B;
      assert.equal(simd.dataDetect(image, n, n, {marker: {...marker, size: otherSize}, camera}), null);
      assert.throws(() => simd.dataRender(marker, payload, n - 1), RangeError);
      assert.throws(() => simd.dataDetect(image, n, n, {marker, stride: n + 1, camera}), RangeError);
      assert.throws(() => simd.dataEncodeGrid(marker, payload.slice(1)), TypeError);
    }
  }

  const baseMarker = {size: DataSize.DATA_16B};
  const p16 = new Uint8Array(16);
  assert.throws(() => simd.dataEncodeGrid({size: 0}, p16), RangeError);
  assert.throws(() => simd.dataEncodeGrid({size: 4}, p16), RangeError);
  assert.throws(() => simd.dataEncodeGrid({...baseMarker, key}, p16), RangeError);
  assert.throws(() => simd.dataEncodeGrid({...baseMarker, keyMode: DataKeyMode.SECRET}, p16), RangeError);
}
