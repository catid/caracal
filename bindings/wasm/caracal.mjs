export const Status = Object.freeze({
  OK: 0,
  INVALID_ARGUMENT: 1,
  ABI_MISMATCH: 2,
  BUFFER_TOO_SMALL: 3,
  UNSUPPORTED_BACKEND: 4,
  DEGENERATE: 5,
  NO_CONVERGENCE: 6,
});
export const Profile = Object.freeze({FAR: 0, GRID: 1, ARRAY16: 2, SC2: 3});
export const XRProfile = Object.freeze({ANCHOR: 1});
export const XRKeyMode = Object.freeze({PUBLIC: 1, SECRET: 2});
export const DataSize = Object.freeze({DATA_16B: 1, DATA_32B: 2, DATA_64B: 3});
export const DataKeyMode = Object.freeze({PUBLIC: 1, SECRET: 2});
export const DataEffort = Object.freeze({
  ULTRA_FAST: 0,
  FAST: 1,
  BALANCED: 2,
  DEEP: 3,
});
export const Backend = Object.freeze({
  AUTO: 0,
  SCALAR: 1,
  AVX2: 2,
  AVX512BW: 3,
  NEON: 4,
  WASM_SIMD128: 5,
});
export const Model = Object.freeze({PINHOLE: 0, BROWN_CONRADY: 1, KANNALA_BRANDT: 2});
export const Flag = Object.freeze({
  NONE: 0,
  ALLOW_MIRRORED: 1,
  ALLOW_INVERTED: 2,
  POSE: 4,
  REFINE: 8,
  UNDISTORT: 16,
  FAST: 32,
  MOTION_BLUR: 64,
});
export const DEFAULT_FLAGS = Flag.POSE | Flag.REFINE | Flag.UNDISTORT;
export const Logo = Object.freeze({NONE: 0, RECT: 1, CIRCLE: 2});
export const HandMode = Object.freeze({EYE_IN_HAND: 0, EYE_TO_HAND: 1});

const MAX_WASM_ALLOC = 0x7fffff00; // Strictly < 2 GiB ToInt32 sign boundary
const RESULT_SIZE = 4200;
function grayView(v, src, width, height, stride) {
  new Uint32Array(v.buffer, src - 40, 10).set([0,width,height,0,src,stride,0,0,0,0]);
  return src - 40;
}

// Each instance owns one growable arena with >>> 0 unsigned pointer safety.
// Zero host imports, zero malloc calls, and strict post-destroy UAF protection.
export async function loadCaracalWasm(source) {
  let binary = source;
  if (typeof source === 'string' || source instanceof URL) {
    const resp = await fetch(source);
    if (!resp.ok) {
      throw new Error(`Failed to fetch Caracal WASM (${resp.status} ${resp.statusText})`);
    }
    binary = await resp.arrayBuffer();
  } else if (
    source &&
    typeof source === 'object' &&
    typeof source.arrayBuffer === 'function' &&
    'ok' in source
  ) {
    if (!source.ok) {
      throw new Error(`Failed to fetch Caracal WASM (${source.status} ${source.statusText})`);
    }
    binary = await source.arrayBuffer();
  }
  return createCaracal(binary);
}

export async function createCaracal(binary) {
  if (
    typeof binary === 'string' ||
    binary instanceof URL ||
    (binary && typeof binary === 'object' && typeof binary.arrayBuffer === 'function' && 'ok' in binary)
  ) {
    return loadCaracalWasm(binary);
  }
  const isModule = binary instanceof WebAssembly.Module;
  if (!isModule && !(binary instanceof ArrayBuffer || ArrayBuffer.isView(binary))) {
    throw new TypeError('expected BufferSource, WebAssembly.Module, Response, or URL WASM binary');
  }
  const instantiated = await WebAssembly.instantiate(binary, {});
  const instance = isModule ? instantiated : instantiated.instance;
  const e = instance.exports;
  if ((e.caracal_abi_version() >>> 0) !== 1) {
    throw new Error('incompatible Caracal ABI');
  }

  let destroyed = false;
  const heapBase = ((Number(e.__heap_base.value) >>> 0) + 63) & ~63;
  const config = heapBase >>> 0;
  const ws = (config + 336) >>> 0;
  const countPtr = (ws + 8) >>> 0;
  const auxPtr = (countPtr + 8) >>> 0;
  const arenaStart = (heapBase + 448) >>> 0;
  let userBump = arenaStart;

  function ensureAlive() {
    if (destroyed) throw new Error('Caracal WASM instance has been destroyed');
  }

  function ensureBytes(endByte) {
    ensureAlive();
    if (!Number.isSafeInteger(endByte) || endByte < 0 || endByte > 0xffff0000) {
      throw new RangeError('WASM arena offset overflow');
    }
    const cur = e.memory.buffer.byteLength >>> 0;
    if (endByte > cur) {
      const pages = Math.ceil((endByte - cur) / 65536);
      e.memory.grow(pages);
    }
    return new DataView(e.memory.buffer);
  }

  function readCString(ptr) {
    const p = ptr >>> 0;
    if (!p) return '';
    const u8 = new Uint8Array(e.memory.buffer);
    let end = p;
    while (end < u8.length && u8[end] !== 0) ++end;
    return new TextDecoder().decode(u8.subarray(p, end));
  }

  function integer(n, min, max, label = 'value') {
    if (!Number.isInteger(n) || n < min || n > max) {
      throw new RangeError(`invalid ${label}: ${n}`);
    }
    return n;
  }

  function finite(x, label = 'parameter') {
    if (typeof x !== 'number' || !Number.isFinite(x)) {
      throw new RangeError(`non-finite ${label}`);
    }
    return x;
  }

  function check(status) {
    if (status !== 0) {
      const msg = readCString(e.caracal_status_string(status));
      throw new RangeError(`Caracal status ${status} (${msg})`);
    }
  }

  function writeCamera(v, base, camera = {}) {
    e.caracal_camera_init(base >>> 0);
    if (camera.model !== undefined) {
      v.setUint32((base + 8) >>> 0, integer(camera.model, 0, 2, 'camera.model'), true);
    }
    const keys = ['fx', 'fy', 'cx', 'cy', 'k1', 'k2', 'k3', 'k4', 'p1', 'p2'];
    for (let i = 0; i < keys.length; ++i) {
      const val = camera[keys[i]];
      if (val !== undefined) {
        v.setFloat64((base + 16 + i * 8) >>> 0, finite(val, `camera.${keys[i]}`), true);
      }
    }
  }

  function writePoseOptions(v, base, options) {
    const setOpt = (off, val, name) => {
      v.setFloat64((base + off) >>> 0, val === undefined ? 0 : finite(val, name), true);
    };
    if (options.seed) {
      if (
        !Array.isArray(options.seed.rotation) ||
        options.seed.rotation.length !== 9 ||
        !Array.isArray(options.seed.translation) ||
        options.seed.translation.length !== 3
      ) {
        throw new RangeError('seed requires rotation[9] and translation[3]');
      }
      v.setInt32(base, 1, true);
      for (let j = 0; j < 9; ++j) setOpt(8 + 8 * j, options.seed.rotation[j], 'seed.rotation');
      for (let j = 0; j < 3; ++j) setOpt(80 + 8 * j, options.seed.translation[j], 'seed.translation');
    }
    setOpt(104, options.readout_time_s, 'readout_time_s');
    for (let j = 0; j < 3; ++j) {
      setOpt(112 + 8 * j, options.ang_vel_rad_s?.[j], 'ang_vel_rad_s');
      setOpt(136 + 8 * j, options.lin_vel_m_s?.[j], 'lin_vel_m_s');
    }
    setOpt(160, options.sigma_px, 'sigma_px');
  }

  function bytes16(value, name) {
    if (!(value instanceof Uint8Array) || value.length !== 16) {
      throw new TypeError(name + ' must be a 16-byte Uint8Array');
    }
    return value;
  }

  // The scratch config is shared across calls. Restore its key field
  // even when the native entrypoint or a JS range check rejects input.
  function withXR(marker, payload, call) {
    ensureAlive();
    const v = ensureBytes(userBump);
    e.caracal_xr_config_init(config);
    const m = config + 16;
    v.setUint32(m + 8, integer(marker.print, 1, 1, 'marker.print'), true);
    v.setUint32(m + 12, integer(marker.tenant ?? 0, 0, 0xffffffff, 'tenant'), true);
    const mode = integer(marker.keyMode ?? XRKeyMode.PUBLIC, 1, 2, 'keyMode');
    v.setUint32(m + 16, mode, true);
    v.setFloat64(m + 40, finite(marker.side_m ?? 0.1, 'side_m'), true);
    if (payload !== null) new Uint8Array(v.buffer, auxPtr, 16).set(payload);
    try {
      if (marker.key !== undefined) {
        new Uint8Array(v.buffer, m + 24, 16).set(bytes16(marker.key, 'key'));
      }
      return call(m, userBump);
    } finally {
      new Uint8Array(e.memory.buffer, m + 24, 16).fill(0);
    }
  }

  function xrBytes(end) {
    if (end > MAX_WASM_ALLOC) throw new RangeError('XR arena overflow');
    return ensureBytes(end);
  }

  function dataPayloadLength(size) {
    return size === 1 ? 16 : size === 2 ? 32 : 64;
  }

  function withData(marker, payload, call) {
    ensureAlive();
    if (!marker || typeof marker !== 'object') {
      throw new TypeError('marker object required');
    }
    const v = ensureBytes(userBump);
    e.caracal_data_config_init(config);
    const m = config + 24;
    const size = integer(marker.size, 1, 3, 'marker.size');
    const needLen = dataPayloadLength(size);
    if (payload !== null) {
      if (!(payload instanceof Uint8Array) || payload.length !== needLen) {
        throw new TypeError(`payload must be a ${needLen}-byte Uint8Array`);
      }
    }
    v.setUint32(m + 8, size, true);
    v.setUint32(m + 12, integer(marker.tenant ?? 0, 0, 0xffffffff, 'tenant'), true);
    const mode = integer(marker.keyMode ?? DataKeyMode.PUBLIC, 1, 2, 'keyMode');
    v.setUint32(m + 16, mode, true);
    v.setFloat64(m + 40, finite(marker.side_m ?? 0.1, 'side_m'), true);
    try {
      if (payload !== null) {
        new Uint8Array(v.buffer, auxPtr, needLen).set(payload);
      }
      if (marker.key !== undefined) {
        new Uint8Array(v.buffer, m + 24, 16).set(bytes16(marker.key, 'key'));
      }
      return call(m, needLen, userBump);
    } finally {
      new Uint8Array(e.memory.buffer, m + 24, 16).fill(0);
      new Uint8Array(e.memory.buffer, auxPtr, 64).fill(0);
    }
  }

  function dataBytes(end) {
    if (end > MAX_WASM_ALLOC) throw new RangeError('Data tag arena overflow');
    return ensureBytes(end);
  }

  const activeAllocations = new Set();

  const api = {
    get backend() {
      ensureAlive();
      return e.caracal_active_backend(0);
    },
    get version() {
      ensureAlive();
      return readCString(e.caracal_version_string());
    },
    get abiVersion() {
      ensureAlive();
      return e.caracal_abi_version() >>> 0;
    },
    get availableBackends() {
      ensureAlive();
      return e.caracal_available_backends() >>> 0;
    },
    activeBackend(requested = 0) {
      ensureAlive();
      integer(requested, 0, 5, 'backend');
      return e.caracal_active_backend(requested);
    },
    backendName(backend) {
      ensureAlive();
      integer(backend, 0, 5, 'backend');
      return readCString(e.caracal_backend_name(backend));
    },
    available(backend) {
      ensureAlive();
      integer(backend, 0, 5, 'backend');
      return e.caracal_available(backend) !== 0;
    },
    statusString(status) {
      ensureAlive();
      integer(status, 0, 6, 'status');
      return readCString(e.caracal_status_string(status));
    },
    printWidth(profile) {
      ensureAlive();
      integer(profile, 0, 3, 'profile');
      return e.caracal_print_width(profile);
    },
    ink(profile, id, width, u, v) {
      ensureAlive();
      integer(profile, 0, 3, 'profile');
      integer(id, 0, 4095, 'id');
      return e.caracal_ink(
        profile,
        id,
        finite(width, 'width'),
        finite(u, 'u'),
        finite(v, 'v'),
      );
    },
    score(samples, backend = 0) {
      ensureAlive();
      if (!(samples instanceof Int8Array) || samples.length !== 64) {
        throw new RangeError('score requires an Int8Array of length 64');
      }
      integer(backend, 0, 5, 'backend');
      const v = ensureBytes(arenaStart + 64);
      new Int8Array(v.buffer, auxPtr, 64).set(samples);
      const rc = e.caracal_score(auxPtr >>> 0, backend, config >>> 0);
      if (rc !== 0) throw new RangeError('caracal_score rejected input');
      return {
        id: v.getInt32(config, true),
        best: v.getInt32(config + 4, true),
        next: v.getInt32(config + 8, true),
        rot: v.getInt32(config + 12, true),
        mirrored: v.getUint8(config + 16) !== 0,
        inverted: v.getUint8(config + 17) !== 0,
      };
    },
    undistortPoint(camera, x, y) {
      ensureAlive();
      if (!camera || typeof camera !== 'object') {
        throw new TypeError('camera object required');
      }
      const v = ensureBytes(arenaStart);
      writeCamera(v, config, camera);
      check(e.caracal_undistort_point(
        config >>> 0,
        finite(x, 'x'),
        finite(y, 'y'),
        auxPtr >>> 0,
        (auxPtr + 8) >>> 0,
      ));
      return {
        u: v.getFloat64(auxPtr, true),
        v: v.getFloat64(auxPtr + 8, true),
      };
    },
    logoMask(options) {
      ensureAlive();
      if (!options || typeof options !== 'object') {
        throw new TypeError('options object required');
      }
      const v = ensureBytes(arenaStart);
      e.caracal_render_options_init(config >>> 0);
      v.setUint32(config + 8, integer(options.profile ?? 0, 0, 3, 'profile'), true);
      v.setUint32(config + 12, integer(options.id ?? 0, 0, 4095, 'id'), true);
      v.setUint32(config + 28, integer(options.logo ?? 0, 0, 2, 'logo'), true);
      if (options.logo_width !== undefined) {
        v.setFloat64(config + 48, finite(options.logo_width, 'logo_width'), true);
      }
      const lh = options.logo_height ?? (options.logo === 2 ? options.logo_width : undefined);
      if (lh !== undefined) {
        v.setFloat64(config + 56, finite(lh, 'logo_height'), true);
      }
      check(e.caracal_logo_mask(config >>> 0, auxPtr >>> 0));
      return v.getBigUint64(auxPtr, true);
    },
    allocAligned(bytes, align = 64) {
      ensureAlive();
      if (!Number.isInteger(bytes) || bytes <= 0 || bytes > MAX_WASM_ALLOC) {
        throw new RangeError(`invalid allocation size: ${bytes}`);
      }
      if (!Number.isInteger(align) || align < 1 || align > 65536 || (align & (align - 1)) !== 0) {
        throw new RangeError(`alignment must be a power of two in [1, 65536]: ${align}`);
      }
      const aligned = Math.ceil(userBump / align) * align;
      const end = aligned + bytes;
      if (end > MAX_WASM_ALLOC) {
        throw new RangeError('WASM allocation exceeds 32-bit signed-safe arena limit');
      }
      ensureBytes(end);
      const ptr = aligned >>> 0;
      userBump = (Math.ceil(end / 64) * 64) >>> 0;
      let freed = false;
      const handle = {
        get ptr() {
          ensureAlive();
          if (freed) throw new Error('allocation already freed');
          return ptr;
        },
        get bytes() {
          ensureAlive();
          if (freed) throw new Error('allocation already freed');
          return bytes;
        },
        view() {
          ensureAlive();
          if (freed) throw new Error('allocation already freed');
          return new Uint8Array(e.memory.buffer, ptr, bytes);
        },
        free() {
          ensureAlive();
          if (freed) throw new Error('double free of aligned allocation');
          freed = true;
          activeAllocations.delete(handle);
          if (activeAllocations.size === 0) {
            userBump = arenaStart;
          }
        },
      };
      activeAllocations.add(handle);
      return handle;
    },
    xrEncodeGrid(marker, payload) {
      return withXR(marker, bytes16(payload, 'payload'), (m, dst) => {
        const v = xrBytes(dst + 400);
        check(e.caracal_xr_encode_grid(m, auxPtr, dst, 400, countPtr));
        const cells = v.getInt32(countPtr, true);
        return {cells, ink: new Uint8Array(v.buffer, dst, cells * cells).slice()};
      });
    },
    xrRender(marker, payload, pixels) {
      integer(pixels, 1, 16384, 'pixels');
      return withXR(marker, bytes16(payload, 'payload'), (m, dst) => {
        const n = pixels * pixels;
        const v = xrBytes(dst + n);
        check(e.caracal_xr_render_gray(m, auxPtr, pixels, dst, pixels, n));
        return new Uint8Array(v.buffer, dst, n).slice();
      });
    },
    xrRenderSvg(marker, payload) {
      return withXR(marker, bytes16(payload, 'payload'), (m, dst) => {
        check(e.caracal_xr_render_svg(m, auxPtr, 0, 0, countPtr));
        const n = new DataView(e.memory.buffer).getUint32(countPtr, true);
        const v = xrBytes(dst + n);
        check(e.caracal_xr_render_svg(m, auxPtr, dst, n, countPtr));
        return new TextDecoder().decode(new Uint8Array(v.buffer, dst, n - 1));
      });
    },
    xrDetect(gray, width, height, options) {
      return withXR(options.marker, null, (_, out) => {
        integer(width, 32, 16384, 'width');
        integer(height, 32, 16384, 'height');
        const stride = integer(options.stride ?? width, width, MAX_WASM_ALLOC, 'stride');
        const length = (height - 1) * stride + width;
        if (!(gray instanceof Uint8Array) || gray.length < length ||
            gray.length > height * stride || height * stride > MAX_WASM_ALLOC) {
          throw new RangeError('invalid XR grayscale frame or stride');
        }
        const src = out + 2616 + 40;
        const scratch = Math.ceil((src + length) / 64) * 64;
        const size = e.caracal_xr_workspace_size(width, height) >>> 0;
        const inWasm = gray.buffer === e.memory.buffer;
        const offset = gray.byteOffset;
        const v = xrBytes(scratch + size);
        const input = inWasm ? new Uint8Array(v.buffer, offset, length) : gray.subarray(0, length);
        new Uint8Array(v.buffer, src, length).set(input);
        v.setUint32(config + 8, integer(options.backend ?? 0, 0, 5, 'backend'), true);
        writeCamera(v, config + 64, options.camera);
        writePoseOptions(v, config + 160, options);
        v.setUint32(ws, scratch, true);
        v.setUint32(ws + 4, size, true);
        e.caracal_xr_detection_init(out);
        check(e.caracal_xr_detect(config, ws, grayView(v, src, width, height, stride), out, countPtr));
        if (v.getInt32(countPtr, true) === 0) return null;
        const field = i => v.getUint32(out + i, true);
        const number = i => v.getFloat64(out + i, true);
        const values = (pos, n) => Array.from({length: n}, (_, j) => number(pos + 8 * j));
        return {
          print: field(8), tenant: field(12), payload_bits: field(16),
          extrapolated_mask: field(20), tests: field(28),
          payload: new Uint8Array(v.buffer, out + 32, 16).slice(),
          visible: new Uint8Array(v.buffer, out + 48, 30).slice(),
          corners: values(80, 8), rotation: values(144, 9), translation: values(216, 3),
          reproj_err_px: number(240), pose_ambiguity: number(248), pose_cov: values(256, 36),
          covariance_valid: field(544) !== 0, matched_markers: field(548),
          inliers: field(552), iterations: field(556),
          points: Array.from({length: field(24)}, (_, j) => {
            const [obj_x, obj_y, img_x, img_y] = values(560 + j * 32, 4);
            return {obj_x, obj_y, img_x, img_y};
          }),
          visible_cells: field(2608), hard_errors: field(2612),
        };
      });
    },
    dataEncodeGrid(marker, payload) {
      return withData(marker, payload, (m, payLen, dst) => {
        const v = dataBytes(dst + 1600);
        check(e.caracal_data_encode_grid(m, auxPtr, payLen, dst, 1600, countPtr));
        const cells = v.getInt32(countPtr, true);
        return {cells, ink: new Uint8Array(v.buffer, dst, cells * cells).slice()};
      });
    },
    dataRender(marker, payload, pixels) {
      integer(pixels, 1, 16384, 'pixels');
      return withData(marker, payload, (m, payLen, dst) => {
        const n = pixels * pixels;
        const v = dataBytes(dst + n);
        check(e.caracal_data_render_gray(m, auxPtr, payLen, pixels, dst, pixels, n));
        return new Uint8Array(v.buffer, dst, n).slice();
      });
    },
    dataRenderSvg(marker, payload) {
      return withData(marker, payload, (m, payLen, dst) => {
        check(e.caracal_data_render_svg(m, auxPtr, payLen, 0, 0, countPtr));
        const n = new DataView(e.memory.buffer).getUint32(countPtr, true);
        const v = dataBytes(dst + n);
        check(e.caracal_data_render_svg(m, auxPtr, payLen, dst, n, countPtr));
        return new TextDecoder().decode(new Uint8Array(v.buffer, dst, n - 1));
      });
    },
    dataDetect(gray, width, height, options) {
      if (!options || typeof options !== 'object') {
        throw new TypeError('options object required');
      }
      return withData(options.marker, null, (_, __, out) => {
        integer(width, 32, 16384, 'width');
        integer(height, 32, 16384, 'height');
        const stride = integer(options.stride ?? width, width, MAX_WASM_ALLOC, 'stride');
        const length = (height - 1) * stride + width;
        if (
          !(gray instanceof Uint8Array) ||
          gray.length < length ||
          gray.length > height * stride ||
          height * stride > MAX_WASM_ALLOC
        ) {
          throw new RangeError('invalid Data tag grayscale frame or stride');
        }
        const src = out + 576 + 40;
        const scratch = Math.ceil((src + length) / 64) * 64;
        const size = e.caracal_data_workspace_size(width, height) >>> 0;
        const inWasm = gray.buffer === e.memory.buffer;
        const offset = gray.byteOffset;
        const v = dataBytes(scratch + size);
        const input = inWasm ? new Uint8Array(v.buffer, offset, length) : gray.subarray(0, length);
        new Uint8Array(v.buffer, src, length).set(input);
        v.setUint32(config + 8, integer(options.backend ?? 0, 0, 5, 'backend'), true);
        v.setUint32(config + 12, integer(options.effort ?? DataEffort.DEEP, 0, 3, 'effort'), true);
        const maxVerify = options.maxVerifyCalls ?? options.max_verify_calls ?? 64;
        v.setUint32(config + 16, integer(maxVerify, 1, 64, 'maxVerifyCalls'), true);
        writeCamera(v, config + 72, options.camera);
        writePoseOptions(v, config + 168, options);
        v.setUint32(ws, scratch, true);
        v.setUint32(ws + 4, size, true);
        e.caracal_data_detection_init(out);
        check(e.caracal_data_detect(config, ws, grayView(v, src, width, height, stride), out, countPtr));
        if (v.getInt32(countPtr, true) === 0) return null;
        const field = i => v.getUint32(out + i, true);
        const sfield = i => v.getInt32(out + i, true);
        const number = i => v.getFloat64(out + i, true);
        const values = (pos, n) => Array.from({length: n}, (___, j) => number(pos + 8 * j));
        const payBytes = field(16);
        return {
          size: field(8),
          tenant: field(12),
          payload_bytes: payBytes,
          verify_calls: field(20),
          mask_id: field(24),
          payload: new Uint8Array(v.buffer, out + 32, payBytes).slice(),
          corners: values(96, 8),
          rotation: values(160, 9),
          translation: values(232, 3),
          reproj_err_px: number(256),
          pose_ambiguity: number(264),
          pose_cov: values(272, 36),
          covariance_valid: sfield(560) !== 0,
          matched_markers: sfield(564),
          inliers: sfield(568),
          iterations: sfield(572),
        };
      });
    },
    render(profile, id, pixels = 512, quiet = 0.125) {
      ensureAlive();
      integer(pixels, 16, 16384, 'pixels');
      const length = pixels * pixels;
      if (length > MAX_WASM_ALLOC) throw new RangeError('render buffer overflow');
      const dst = userBump >>> 0;
      const end = dst + length;
      if (end > MAX_WASM_ALLOC) throw new RangeError('render arena overflow');
      const v = ensureBytes(end);
      e.caracal_render_options_init(config >>> 0);
      v.setUint32(config + 8, integer(profile, 0, 3, 'profile'), true);
      v.setUint32(config + 12, integer(id, 0, 4095, 'id'), true);
      v.setUint32(config + 16, pixels, true);
      v.setFloat64(config + 40, finite(quiet, 'quiet'), true);
      check(e.caracal_render_gray(config >>> 0, dst >>> 0, pixels, length >>> 0));
      return new Uint8Array(v.buffer, dst >>> 0, length).slice();
    },
    renderSvg(profile, id, side_mm = 100.0, quiet = 0.125) {
      ensureAlive();
      const base = userBump >>> 0;
      let v = ensureBytes(base + 16);
      e.caracal_render_options_init(config >>> 0);
      v.setUint32(config + 8, integer(profile, 0, 3, 'profile'), true);
      v.setUint32(config + 12, integer(id, 0, 4095, 'id'), true);
      v.setFloat64(config + 32, finite(side_mm, 'side_mm'), true);
      v.setFloat64(config + 40, finite(quiet, 'quiet'), true);
      check(e.caracal_render_svg(config >>> 0, 0, 0, countPtr >>> 0));
      const req = v.getUint32(countPtr, true) >>> 0;
      if (req === 0 || base + req > MAX_WASM_ALLOC) {
        throw new RangeError('SVG output exceeds arena limit');
      }
      v = ensureBytes(base + req);
      check(e.caracal_render_svg(config >>> 0, base >>> 0, req >>> 0, countPtr >>> 0));
      return new TextDecoder().decode(new Uint8Array(v.buffer, base >>> 0, req - 1));
    },
    detect(gray, width, height, options = {}) {
      ensureAlive();
      if (!options || typeof options !== 'object') {
        throw new TypeError('options must be an object');
      }
      integer(width, 32, 16384, 'width');
      integer(height, 32, 16384, 'height');
      const {
        profile = 0,
        side_m = 0.1,
        camera = {},
        capacity = 1,
        backend = 0,
        flags,
        stride = width,
      } = options;
      const extraFlagsRaw = options.extraFlags ?? options.extra_flags;
      const extraFlags =
        extraFlagsRaw === undefined ? 0 : integer(extraFlagsRaw, 0, 127, 'extraFlags');
      const baseFlags =
        flags === undefined ? DEFAULT_FLAGS : integer(flags, 0, 127, 'flags');
      const effectiveFlags = (baseFlags | extraFlags) >>> 0;
      integer(stride, width, MAX_WASM_ALLOC, 'stride');
      integer(capacity, 1, 65536, 'capacity');
      const minLength = (height - 1) * stride + width;
      const maxLength = height * stride;
      if (
        !Number.isSafeInteger(minLength) ||
        !Number.isSafeInteger(maxLength) ||
        maxLength > MAX_WASM_ALLOC
      ) {
        throw new RangeError('frame stride * height overflows 32-bit arena limit');
      }
      if (!(gray instanceof Uint8Array)) {
        throw new TypeError('gray frame must be a Uint8Array');
      }
      if (gray.length < minLength || gray.length > maxLength) {
        throw new RangeError(
          `invalid frame byte length ${gray.length} (expected in [${minLength}, ${maxLength}])`,
        );
      }
      const detBytes = capacity * RESULT_SIZE;
      if (!Number.isSafeInteger(detBytes) || detBytes > MAX_WASM_ALLOC) {
        throw new RangeError('capacity * sizeof(caracal_detection_t) overflow');
      }
      const wsBytes = e.caracal_workspace_size(width, height) >>> 0;
      if (wsBytes === 0 || wsBytes > MAX_WASM_ALLOC) {
        throw new RangeError('invalid workspace size');
      }

      const outBase = (Math.ceil(userBump / 64) * 64) >>> 0;
      const srcBase = outBase + detBytes + 40;
      const scratchBase = Math.ceil((srcBase + gray.length) / 64) * 64;
      const pointsBase = Math.ceil((scratchBase + wsBytes) / 8) * 8;
      const totalEnd = pointsBase + (options.points ? 7573 * 32 : 0);
      if (!Number.isSafeInteger(totalEnd) || totalEnd > MAX_WASM_ALLOC) {
        throw new RangeError('combined WASM detect arena exceeds 32-bit limit');
      }

      const out = outBase >>> 0;
      const src = srcBase >>> 0;
      const scratch = scratchBase >>> 0;
      const points = pointsBase >>> 0;
      const grayInWasm = gray.buffer === e.memory.buffer;
      const grayOff = gray.byteOffset >>> 0;
      const grayLen = gray.byteLength >>> 0;
      const v = ensureBytes(totalEnd);

      e.caracal_config_init(config >>> 0);
      v.setUint32(config + 8, integer(profile, 0, 3, 'profile'), true);
      v.setUint32(config + 12, integer(backend, 0, 5, 'backend'), true);
      v.setUint32(config + 16, integer(effectiveFlags, 0, 127, 'flags'), true);
      v.setFloat64(config + 24, finite(side_m, 'side_m'), true);
      const emask = options.erasureMask ?? options.erasure_mask;
      if (emask !== undefined) {
        if (typeof emask === 'number') {
          if (!Number.isSafeInteger(emask) || emask < 0) {
            throw new RangeError('erasureMask number must be a non-negative safe integer; use BigInt for >= 2^53');
          }
          v.setBigUint64(config + 32, BigInt(emask), true);
        } else if (typeof emask === 'bigint') {
          if (emask < 0n || emask > 0xffffffffffffffffn) {
            throw new RangeError('erasureMask BigInt must be in [0, 2^64 - 1]');
          }
          v.setBigUint64(config + 32, emask, true);
        } else {
          throw new TypeError('erasureMask must be a safe integer or BigInt');
        }
      }
      writeCamera(v, (config + 40) >>> 0, camera);

      writePoseOptions(v, config + 136, options);
      v.setFloat64(config + 304, finite(options.offset_x_px ?? 0, 'offset_x_px'), true);
      v.setFloat64(config + 312, finite(options.offset_y_px ?? 0, 'offset_y_px'), true);

      for (let i = 0; i < capacity; ++i) {
        e.caracal_detection_init((out + i * RESULT_SIZE) >>> 0);
      }
      v.setUint32(ws, scratch >>> 0, true);
      v.setUint32(ws + 4, wsBytes >>> 0, true);
      const srcGray = grayInWasm ? new Uint8Array(v.buffer, grayOff, grayLen) : gray;
      new Uint8Array(v.buffer, src >>> 0, grayLen).set(srcGray);
      check(e.caracal_detect(
        config >>> 0,
        ws, grayView(v, src, width, height, stride),
        out >>> 0,
        capacity,
        countPtr >>> 0,
      ));

      const nHits = v.getInt32(countPtr, true);
      return Array.from({length: nHits}, (_, i) => {
        const p = (out + i * RESULT_SIZE) >>> 0;
        const field = k => v.getInt32((p + k) >>> 0, true);
        const values = (k, n) =>
          Array.from({length: n}, (__, j) => v.getFloat64((p + k + j * 8) >>> 0, true));
        const meshCount = field(28);
        const meshCoords = values(224, Math.max(0, Math.min(225, meshCount)) * 2);
        let measured;
        if (options.points) {
          check(e.caracal_extract_points(
            config >>> 0,
            ws, grayView(v, src, width, height, stride),
            p >>> 0,
            points >>> 0,
            7573,
            countPtr >>> 0,
          ));
          measured = Array.from({length: v.getInt32(countPtr, true)}, (__, j) => {
            const base = (points + 32 * j) >>> 0;
            return {
              obj_x: v.getFloat64(base, true),
              obj_y: v.getFloat64(base + 8, true),
              img_x: v.getFloat64(base + 16, true),
              img_y: v.getFloat64(base + 24, true),
            };
          });
        }
        return {
          profile: field(4124),
          points: measured,
          pose_ambiguity: v.getFloat64(p + 3824, true),
          pose_cov: values(3832, 36),
          covariance_valid: field(4120) !== 0,
          id: field(8),
          pose_valid: field(12) !== 0,
          mirrored: field(16) !== 0,
          inverted: field(20) !== 0,
          tier: field(24),
          mesh_count: meshCount,
          mesh_xy: meshCoords,
          meshXy: meshCoords,
          vtc_bits: v.getFloat64(p + 208, true),
          margin: v.getFloat64(p + 216, true),
          board_h: values(4128, 8),
          corners: values(32, 8),
          rotation: values(96, 9),
          translation: values(168, 3),
          reproj_err_px: v.getFloat64(p + 192, true),
          confidence: v.getFloat64(p + 200, true),
        };
      });
    },
    destroy() {
      destroyed = true;
      activeAllocations.clear();
      userBump = arenaStart;
    },
    free() {
      this.destroy();
    },
  };
  return api;
}

/** readBytes(filename) returns a BufferSource, or null if the variant is absent. */
export async function loadCaracalWasmAuto(readBytes) {
  for (const tier of ["relaxed_simd128", "simd128", "scalar"]) {
    const bytes = await readBytes("caracal_" + tier + ".wasm");
    if (bytes != null && WebAssembly.validate(bytes)) {
      return { tier, codec: await loadCaracalWasm(bytes) };
    }
  }
  throw new WebAssembly.CompileError("No compatible Caracal module");
}
export { createVideo, PixelFormat } from './video.mjs';
