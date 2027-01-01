import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createCaracal, createVideo, PixelFormat} from './caracal.mjs';

for (const path of process.argv.slice(2)) {
  const module = new WebAssembly.Module(readFileSync(path));
  const api = await createCaracal(module);
  const w = 272, gray = api.render(0, 195, w);
  const video = await createVideo(module, w, w);
  const [first] = video.push(gray);
  assert.equal(first.id, 195);
  assert.throws(() => video.push(gray, PixelFormat.RGBA32), RangeError);
  const rgba = new Uint8ClampedArray(w*w*4);
  gray.forEach((x, i) => rgba.set([x,x,x,255], i*4));
  const [next] = video.push(rgba, PixelFormat.RGBA32);
  assert.equal(next.trackId, first.trackId);
  assert.equal(next.ageFrames, 2);
  const yuv = new Uint8Array(w*w*1.5).fill(128);
  yuv.set(gray);
  for (const fmt of [5,6,7]) assert.equal(video.push(yuv, fmt, true)[0].ageFrames, 1);
  const payload = new Uint8Array(16);
  payload[0] = 1;
  for (const [kind, side, tag] of [
    ['xr', 216, api.xrRender({print: 1}, payload, 216)],
    ['data', 208, api.dataRender({size: 1}, payload, 208)],
  ]) {
    const reader = await createVideo(module, side, side, {kind, tracks: 1,
      camera: {fx: 1100, fy: 1100, cx: (side-1)/2, cy: (side-1)/2}});
    const [hit] = reader.push(tag);
    assert.deepEqual(hit.payload, payload);
    assert.ok(hit.corners.some(Boolean));
  }
  for (const kind of ['data','xr']) {
    const other = await createVideo(module, w, w, {kind});
    assert.deepEqual(other.push(new Uint8Array(w*w)), []);
    other.reset();
  }
  console.log(path, 'video PASS');
}
