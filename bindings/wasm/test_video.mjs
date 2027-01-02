import assert from 'node:assert/strict';

// Raw C99 streams on wasm32. Keep one arena per instance and refresh
// JavaScript views after growing memory.
export async function testVideo(binary, render) {
  const {instance: {exports: e}} = await WebAssembly.instantiate(binary, {});
  const cfg = Math.ceil(Number(e.__heap_base.value) / 64) * 64;
  const view = cfg + 352, ptr = view + 40, count = ptr + 4;
  const out = cfg + 448, src = out + 2 * 4200;
  function reserve(end) {
    const n = Math.ceil((end - e.memory.buffer.byteLength) / 65536);
    if (n > 0) e.memory.grow(n);
    return new DataView(e.memory.buffer);
  }
  // Only the ABI prefix fits before the end of linear memory. Packed
  // conversion must not read a backend field past that prefix.
  {
    const w = 64, h = 64, arena = src + 4 * w * h, ws = cfg;
    const bytes = e.caracal_data_workspace_size(w, h);
    const mem = reserve(arena + bytes + 8);
    const prefix = mem.byteLength - 8;
    new Uint32Array(mem.buffer, prefix, 2).set([1, 8]);
    new Uint32Array(mem.buffer, ws, 2).set([arena, bytes]);
    new Uint32Array(mem.buffer, view, 10).set([3, w, h, 0, src, w * 4, 0, 0, 0, 0]);
    assert.equal(e.caracal_data_detect(prefix, ws, view, out, count), 2); // ABI mismatch
  }
  for (const [name, side, cam, bounds, record, id, dataSize] of [
    ['caracal_video', 240, 40, 320, 4200, 4192],
    ['caracal_xr_video', 216, 64, 328, 2784, 0],
    ['caracal_data_video', 208, 72, 336, 584, 0, 1],
    ['caracal_data_video', 320, 72, 336, 584, 0, 3],
  ]) {
    const cell = side + 32, w = 2 * cell, h = cell;
    const arena = Math.ceil((src + 4 * w * h) / 64) * 64;
    let mem = reserve(arena);
    e[name + '_config_init'](cfg);
    if (dataSize) mem.setUint32(cfg + 32, dataSize, true); // detector.marker.size
    new Uint32Array(mem.buffer, cfg + bounds, 3).set([w, h, 2]);
    new Float64Array(mem.buffer, cfg + cam + 16, 4).set([1100, 1100, (w - 1) / 2, (h - 1) / 2]);
    const bytes = e[name + '_workspace_size'](cfg);
    assert.ok(bytes > 0);
    mem = reserve(arena + bytes);
    assert.equal(e[name + '_init'](cfg, arena, bytes, ptr), 0);
    const stream = mem.getUint32(ptr, true);
    const pixels = new Uint8Array(mem.buffer, src, 4 * w * h);
    pixels.fill(255);
    for (let i = 0; i < 2; ++i) {
      const data = new Uint8Array(dataSize === 3 ? 64 : 16);
      data[0] = i + 1;
      const tag = name === 'caracal_video' ? render.render(0, i + 1, side)
        : name === 'caracal_data_video' ? render.dataRender({size: dataSize}, data, side)
        : render.xrRender({print: 1}, data, side);
      for (let y = 0; y < side; ++y) {
        let p = ((y + 16) * w + i * cell + 16) * 4;
        for (let x = 0; x < side; ++x, p += 4) pixels.fill(tag[y * side + x], p, p + 3);
      }
    }
    new Uint32Array(mem.buffer, view, 10).set([3, w, h, 0, src, 4 * w, 0, 0, 0, 0]);
    let ids;
    for (const age of [1, 2, 1]) {
      assert.equal(e[name + '_push'](stream, view, out, 2, count), 0);
      assert.equal(mem.getInt32(count, true), 2);
      const current = [out, out + record].map(p => {
        assert.equal(mem.getUint32(p + id + 4, true), age);
        return mem.getUint32(p + id, true);
      });
      if (dataSize) {
        const payloads = [out, out + record].map(p => {
          assert.equal(mem.getUint32(p + 8, true), 1); // verified
          assert.equal(mem.getUint32(p + 24, true), dataSize === 3 ? 64 : 16);
          return mem.getUint8(p + 32);
        });
        assert.deepEqual(payloads.sort(), [1, 2]);
      }
      assert.ok(current[0] && current[1] && current[0] !== current[1]);
      if (age === 2) {
        assert.deepEqual(current, ids);
        e[name + '_reset'](stream);
      }
      ids = current;
    }
  }
}
