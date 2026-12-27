import {readFile} from 'node:fs/promises';
import assert from 'node:assert/strict';
const file = process.argv[2] ?? new URL('../build/wasm/bench_xr.wasm', import.meta.url);
const {instance: {exports: e}, module} = await WebAssembly.instantiate(await readFile(file), {});
assert.deepEqual(WebAssembly.Module.imports(module), []);
const base = Math.ceil(Number(e.__heap_base.value) / 64) * 64;
const bytes = base + e.xr_bench_bytes();
e.memory.grow(Math.max(0, Math.ceil((bytes - e.memory.buffer.byteLength) / 65536)));
console.log('backend,print,mask,operation,calls_per_batch,checks_per_call,p10_us,median_us,p95_us');
for (const print of [1, 2, 3]) {
  for (const mask of [0, 1]) {
    assert.equal(e.xr_bench_prepare(base, print, 5, mask), 1);
    for (const op of ['decode', 'track']) {
      const call = op === 'decode' ? e.xr_bench_decode : e.xr_bench_track;
      const n = op === 'track' ? 32 : print === 3 ? 64 : 1024;
      const tests = call(base, n);
      assert.ok(tests > 0);
      for (let j = 0; j < 8; ++j) assert.equal(call(base, n), tests);
      const times = [];
      for (let j = 0; j < 31; ++j) {
        const start = process.hrtime.bigint();
        const result = call(base, n);
        times.push(Number(process.hrtime.bigint() - start) / (n * 1000));
        assert.equal(result, tests);
      }
      times.sort((a, b) => a - b);
      console.log(['wasm_simd128', print, mask, op, n, (tests/n).toFixed(3),
        ...[3, 15, 29].map(j => times[j].toFixed(4))].join(','));
    }
  }
}
