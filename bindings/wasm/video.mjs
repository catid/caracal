// One independent caller-owned arena per stream. Offsets follow the wasm32
// layouts in caracal.h. All returned data survives memory growth and reset.
export const PixelFormat = Object.freeze({
  GRAY8: 0, RGB24: 1, BGR24: 2, RGBA32: 3, BGRA32: 4, NV12: 5, NV21: 6, I420: 7,
});

function check(status) {
  if (status) throw new Error(`Caracal video status ${status}`);
}

export async function createVideo(source, width, height,
    {kind = 'position', profile = 0, tracks = 8, camera} = {}) {
  if (![width, height, profile, tracks].every(Number.isInteger) ||
      width < 64 || width > 16384 || height < 64 || height > 16384 ||
      profile < 0 || profile > 3 || tracks < 1 || tracks > 64 ||
      !['position', 'xr', 'data'].includes(kind)) throw new RangeError('invalid video settings');
  const module = source instanceof WebAssembly.Module ? source : await WebAssembly.compile(source);
  const ex = (await WebAssembly.instantiate(module)).exports;
  const [prefix, detectorSize, resultSize] = {
    position: ['caracal_video_', 320, 4200],
    xr: ['caracal_xr_video_', 328, 2784],
    data: ['caracal_data_video_', 336, 584],
  }[kind];
  if (ex.caracal_abi_version() !== 1 || !ex[prefix + 'init']) throw new Error('incompatible Caracal ABI');
  const align = n => Math.ceil(n / 64) * 64;
  const config = align(Number(ex.__heap_base.value) >>> 0);
  const slot = config + 352, image = slot + 8, meta = image + 40;
  const results = meta + 288, arena = align(results + tracks * resultSize);
  function reserve(end) {
    if (end > 0x7fffffff) throw new RangeError('video arena too large');
    const extra = end - ex.memory.buffer.byteLength;
    if (extra > 0) ex.memory.grow(Math.ceil(extra / 65536));
    return new DataView(ex.memory.buffer);
  }
  const cfg = reserve(arena);
  ex[prefix + 'config_init'](config);
  if (kind === 'position') cfg.setUint32(config + 8, profile, true);
  new Uint32Array(cfg.buffer, config + detectorSize, 3).set([width, height, tracks]);
  if (camera) {
    const {fx, fy, cx, cy} = camera;
    if (![fx, fy, cx, cy].every(Number.isFinite) || fx <= 0 || fy <= 0)
      throw new RangeError('invalid camera intrinsics');
    const offset = {position: 40, xr: 64, data: 72}[kind];
    new Float64Array(cfg.buffer, config + offset + 16, 4).set([fx, fy, cx, cy]);
  }
  const size = ex[prefix + 'workspace_size'](config) >>> 0;
  if (!size) throw new RangeError('invalid video configuration');
  const src = align(arena + size);
  const view = reserve(src);
  check(ex[prefix + 'init'](config, arena, size, slot));
  const handle = view.getUint32(slot, true) >>> 0;
  return {
    reset() { ex[prefix + 'reset'](handle); },
    push(pixels, format = PixelFormat.GRAY8, discontinuity = false) {
      if (!Number.isInteger(format) || format < 0 || format > 7 ||
          (format >= 5 && ((width | height) & 1))) throw new RangeError('invalid pixel format');
      const pitch = width * [1,3,3,4,4,1,1,1][format];
      const plane = pitch * height;
      const bytes = format >= 5 ? plane * 1.5 : plane;
      if (!(pixels instanceof Uint8Array || pixels instanceof Uint8ClampedArray) ||
          pixels.byteLength !== bytes) throw new RangeError('expected one packed frame');
      const dv = reserve(src + bytes);
      new Uint8Array(dv.buffer, src, bytes).set(pixels);
      new Uint32Array(dv.buffer, image, 10).set([format, width, height, 0, src, pitch,
        format >= 5 ? src + plane : 0, format === 7 ? width/2 : format >= 5 ? width : 0,
        format === 7 ? src + plane * 1.25 : 0, format === 7 ? width/2 : 0]);
      if (discontinuity) {
        dv.setUint32(meta + 8, 1, true);
        check(ex[prefix + 'push_with_meta'](handle, image, meta, results, tracks, slot + 4));
      } else {
        check(ex[prefix + 'push'](handle, image, results, tracks, slot + 4));
      }
      return Array.from({length: dv.getUint32(slot + 4, true)}, (_, i) => {
        const p = results + i * resultSize;
        const track = kind === 'position' ? p + 4192 : p;
        const corners = p + (kind === 'position' ? 32 : kind === 'xr' ? 2624 : 96);
        const hit = {trackId: dv.getUint32(track, true), ageFrames: dv.getUint32(track+4, true),
          corners: Array.from(new Float64Array(dv.buffer, corners, 8))};
        if (kind === 'position') hit.id = dv.getInt32(p + 8, true);
        if (kind === 'xr') hit.payload = new Uint8Array(dv.buffer, p + 40, 16).slice();
        if (kind === 'data') {
          hit.payload = new Uint8Array(dv.buffer, p + 32, dv.getUint32(p + 24, true)).slice();
          hit.payloadChanged = !!dv.getUint32(p + 28, true);
        }
        return hit;
      });
    },
  };
}
