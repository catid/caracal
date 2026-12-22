// Freestanding zero-copy WebAssembly ESM wrapper for Caracal (FAR/GRID/ARRAY16)
// and Caracal-MS (single-code multi-scale M1/M3 fiducial detector).

export const CaracalProfile = Object.freeze({
  FAR: 0,
  GRID: 1,
  ARRAY16: 2,
});

export const CaracalBackend = Object.freeze({
  AUTO: 0,
  SCALAR: 1,
  AVX2: 2,
  AVX512BW: 3,
  NEON: 4,
  WASM_SIMD128: 5,
});

export const CaracalFlags = Object.freeze({
  NONE: 0,
  ALLOW_MIRRORED: 1 << 0,
  ALLOW_INVERTED: 1 << 1,
});

export const CmsDesign = Object.freeze({
  M1: 0,
  M2: 1,
  M3: 2,
  M2_10: 3,
  RS8: 4,
  RS6: 5,
  CSHC64: 6,
  CSHC12: 7,
});

export const CmsBackend = Object.freeze({
  AUTO: 0,
  SCALAR: 1,
  AVX2: 2,
  AVX512BW: 3,
  NEON: 4,
  WASM_SIMD128: 5,
});

const CARACAL_CFG_BYTES = 80;
const CARACAL_WS_DESC_BYTES = 8;
const CARACAL_DET_BYTES = 3800;
const CARACAL_SCORE_BYTES = 20;

const CMS_PRINT_BYTES = 8;
const CMS_CFG_BYTES = 48;
const CMS_DET_BYTES = 184;
const CMS_SCORE_BYTES = 12;

export async function loadCaracalWasm(wasmSource) {
  let bytes;
  if (wasmSource instanceof Uint8Array || wasmSource instanceof ArrayBuffer) {
    bytes = wasmSource;
  } else if (typeof wasmSource === "string" || wasmSource instanceof URL) {
    if (typeof process !== "undefined" && process.versions?.node) {
      const { readFile } = await import("node:fs/promises");
      bytes = await readFile(wasmSource);
    } else {
      const resp = await fetch(wasmSource);
      bytes = await resp.arrayBuffer();
    }
  } else {
    throw new TypeError("wasmSource must be a path/URL, ArrayBuffer, or Uint8Array");
  }

  const { instance } = await WebAssembly.instantiate(bytes, {});
  const exp = instance.exports;
  if (typeof exp._initialize === "function") {
    exp._initialize();
  }
  return new CaracalWasmModule(instance);
}

export class CaracalWasmModule {
  constructor(instance) {
    this.instance = instance;
    this.exports = instance.exports;
    this.memory = this.exports.memory;
    this._scratchPtr = this.exports.malloc(256);
    if (!this._scratchPtr) {
      throw new Error("Failed to allocate Caracal WASM descriptor scratch");
    }
  }

  destroy() {
    if (this._scratchPtr) {
      this.exports.free(this._scratchPtr);
      this._scratchPtr = 0;
    }
  }

  _dv() {
    return new DataView(this.memory.buffer);
  }

  available(backend = CaracalBackend.AUTO) {
    return this.exports.caracal_available(backend) !== 0;
  }

  cmsAvailable(backend = CmsBackend.AUTO) {
    return this.exports.cms_available(backend) !== 0;
  }

  printWidth(profile) {
    return this.exports.caracal_print_width(profile);
  }

  ink(profile, id, width, u, v) {
    return this.exports.caracal_ink(profile, id, width, u, v);
  }

  cmsInk(design, fill, id, u, v) {
    const dv = this._dv();
    dv.setInt32(this._scratchPtr + 0, design, true);
    dv.setInt32(this._scratchPtr + 4, fill, true);
    return this.exports.cms_ink(this._scratchPtr, id, u, v);
  }

  score(samples64, backend = CaracalBackend.AUTO) {
    if (samples64.length !== 64) {
      throw new RangeError("samples64 must have length 64");
    }
    const inPtr = this._scratchPtr;
    const outPtr = this._scratchPtr + 64;
    new Int8Array(this.memory.buffer, inPtr, 64).set(samples64);
    const rc = this.exports.caracal_score(inPtr, backend, outPtr);
    if (rc !== 0) {
      return null;
    }
    const dv = this._dv();
    return {
      id: dv.getInt32(outPtr + 0, true),
      best: dv.getInt32(outPtr + 4, true),
      next: dv.getInt32(outPtr + 8, true),
      rot: dv.getInt32(outPtr + 12, true),
      mirrored: dv.getUint8(outPtr + 16),
      inverted: dv.getUint8(outPtr + 17),
    };
  }

  cmsCoarse(samples64, backend = CmsBackend.AUTO) {
    if (samples64.length !== 64) {
      throw new RangeError("samples64 must have length 64");
    }
    const inPtr = this._scratchPtr;
    const outPtr = this._scratchPtr + 64;
    new Int8Array(this.memory.buffer, inPtr, 64).set(samples64);
    const rc = this.exports.cms_coarse(inPtr, backend, outPtr);
    if (rc !== 0) {
      return null;
    }
    const dv = this._dv();
    return {
      state: dv.getInt32(outPtr + 0, true),
      best: dv.getInt32(outPtr + 4, true),
      next: dv.getInt32(outPtr + 8, true),
    };
  }

  createDetector(width, height, stride = width, capacity = 8) {
    return new CaracalDetector(this, width, height, stride, capacity);
  }

  createMultiscaleDetector(width, height, stride = width) {
    return new CaracalMultiscaleDetector(this, width, height, stride);
  }
}

export class CaracalDetector {
  constructor(mod, width, height, stride = width, capacity = 8) {
    this.mod = mod;
    this.width = width;
    this.height = height;
    this.stride = stride;
    this.capacity = capacity;

    const exp = mod.exports;
    this.wsBytes = exp.caracal_workspace_size(width, height) >>> 0;
    if (!this.wsBytes || stride < width || capacity < 1) {
      throw new RangeError("Invalid CaracalDetector dimensions or capacity");
    }
    this.imgBytes = stride * height;
    this.wsPtr = exp.malloc(this.wsBytes);
    this.imgPtr = exp.malloc(this.imgBytes);
    this.cfgPtr = exp.malloc(CARACAL_CFG_BYTES + CARACAL_WS_DESC_BYTES);
    this.wsDescPtr = this.cfgPtr + CARACAL_CFG_BYTES;
    this.outPtr = exp.malloc(capacity * CARACAL_DET_BYTES);
    if (!this.wsPtr || !this.imgPtr || !this.cfgPtr || !this.outPtr) {
      this.destroy();
      throw new Error("Out of WASM linear memory allocating CaracalDetector");
    }
    const dv = new DataView(mod.memory.buffer);
    dv.setUint32(this.wsDescPtr + 0, this.wsPtr, true);
    dv.setUint32(this.wsDescPtr + 4, this.wsBytes, true);
  }

  /** Zero-copy Uint8Array view directly into WASM linear memory for grayscale frames. */
  frameView() {
    return new Uint8Array(this.mod.memory.buffer, this.imgPtr, this.imgBytes);
  }

  detect(config = {}) {
    const {
      profile = CaracalProfile.FAR,
      fx = this.width,
      fy = this.width,
      cx = (this.width - 1) * 0.5,
      cy = (this.height - 1) * 0.5,
      sideM = 0.5,
      printWidth = 0.0,
      multiple = 0,
      erasureMask = 0n,
      detectFlags = CaracalFlags.NONE,
    } = config;

    const buf = this.mod.memory.buffer;
    const dv = new DataView(buf);
    dv.setInt32(this.cfgPtr + 0, profile, true);
    dv.setFloat64(this.cfgPtr + 8, fx, true);
    dv.setFloat64(this.cfgPtr + 16, fy, true);
    dv.setFloat64(this.cfgPtr + 24, cx, true);
    dv.setFloat64(this.cfgPtr + 32, cy, true);
    dv.setFloat64(this.cfgPtr + 40, sideM, true);
    dv.setFloat64(this.cfgPtr + 48, printWidth, true);
    dv.setInt32(this.cfgPtr + 56, multiple ? 1 : 0, true);
    dv.setBigUint64(this.cfgPtr + 64, BigInt(erasureMask), true);
    dv.setUint32(this.cfgPtr + 72, detectFlags >>> 0, true);

    const count = this.mod.exports.caracal_detect(
      this.cfgPtr,
      this.wsDescPtr,
      this.imgPtr,
      this.width,
      this.height,
      this.stride,
      this.outPtr,
      this.capacity
    );
    if (count < 0) {
      throw new Error(`caracal_detect returned error ${count}`);
    }

    const dvOut = new DataView(this.mod.memory.buffer);
    const results = [];
    for (let i = 0; i < count; ++i) {
      const base = this.outPtr + i * CARACAL_DET_BYTES;
      const corners = new Float64Array(8);
      for (let k = 0; k < 8; ++k) corners[k] = dvOut.getFloat64(base + 8 + 8 * k, true);
      const rotation = new Float64Array(9);
      for (let k = 0; k < 9; ++k) rotation[k] = dvOut.getFloat64(base + 72 + 8 * k, true);
      const translation = new Float64Array(3);
      for (let k = 0; k < 3; ++k) translation[k] = dvOut.getFloat64(base + 144 + 8 * k, true);
      const meshCount = dvOut.getInt32(base + 184, true);
      results.push({
        id: dvOut.getInt32(base + 0, true),
        poseValid: dvOut.getInt32(base + 4, true) !== 0,
        corners,
        rotation,
        translation,
        vtcBits: dvOut.getFloat64(base + 168, true),
        margin: dvOut.getFloat64(base + 176, true),
        meshCount,
        mirrored: dvOut.getUint8(base + 3792),
        inverted: dvOut.getUint8(base + 3793),
      });
    }
    return results;
  }

  destroy() {
    const exp = this.mod.exports;
    if (this.wsPtr) { exp.free(this.wsPtr); this.wsPtr = 0; }
    if (this.imgPtr) { exp.free(this.imgPtr); this.imgPtr = 0; }
    if (this.cfgPtr) { exp.free(this.cfgPtr); this.cfgPtr = 0; }
    if (this.outPtr) { exp.free(this.outPtr); this.outPtr = 0; }
  }
}

export class CaracalMultiscaleDetector {
  constructor(mod, width, height, stride = width) {
    this.mod = mod;
    this.width = width;
    this.height = height;
    this.stride = stride;

    const exp = mod.exports;
    this.wsBytes = exp.cms_workspace_size(width, height) >>> 0;
    if (!this.wsBytes || stride < width) {
      throw new RangeError("Invalid CaracalMultiscaleDetector dimensions");
    }
    this.imgBytes = stride * height;
    this.wsPtr = exp.malloc(this.wsBytes);
    this.imgPtr = exp.malloc(this.imgBytes);
    this.cfgPtr = exp.malloc(CMS_CFG_BYTES);
    this.outPtr = exp.malloc(CMS_DET_BYTES);
    if (!this.wsPtr || !this.imgPtr || !this.cfgPtr || !this.outPtr) {
      this.destroy();
      throw new Error("Out of WASM linear memory allocating CaracalMultiscaleDetector");
    }
  }

  /** Zero-copy Uint8Array view directly into WASM linear memory for grayscale frames. */
  frameView() {
    return new Uint8Array(this.mod.memory.buffer, this.imgPtr, this.imgBytes);
  }

  detect(config = {}) {
    const {
      design = CmsDesign.M1,
      fill = 0,
      fx = this.width,
      fy = this.width,
      cx = (this.width - 1) * 0.5,
      cy = (this.height - 1) * 0.5,
      gamma = 1.0,
    } = config;

    const dv = new DataView(this.mod.memory.buffer);
    dv.setInt32(this.cfgPtr + 0, design, true);
    dv.setInt32(this.cfgPtr + 4, fill, true);
    dv.setFloat64(this.cfgPtr + 8, fx, true);
    dv.setFloat64(this.cfgPtr + 16, fy, true);
    dv.setFloat64(this.cfgPtr + 24, cx, true);
    dv.setFloat64(this.cfgPtr + 32, cy, true);
    dv.setFloat64(this.cfgPtr + 40, gamma, true);

    const rc = this.mod.exports.cms_detect(
      this.cfgPtr,
      this.wsPtr,
      this.wsBytes,
      this.imgPtr,
      this.width,
      this.height,
      this.stride,
      this.outPtr
    );
    if (rc < 0) {
      throw new Error(`cms_detect returned error ${rc}`);
    }
    if (rc === 0) {
      return null;
    }

    const dvOut = new DataView(this.mod.memory.buffer);
    const base = this.outPtr;
    const rotation = new Float64Array(9);
    for (let k = 0; k < 9; ++k) rotation[k] = dvOut.getFloat64(base + 16 + 8 * k, true);
    const translation = new Float64Array(3);
    for (let k = 0; k < 3; ++k) translation[k] = dvOut.getFloat64(base + 88 + 8 * k, true);
    const corners = new Float64Array(8);
    for (let k = 0; k < 8; ++k) corners[k] = dvOut.getFloat64(base + 112 + 8 * k, true);
    return {
      id: dvOut.getInt32(base + 0, true),
      band: dvOut.getInt32(base + 4, true),
      mirrored: dvOut.getInt32(base + 8, true),
      inverted: dvOut.getInt32(base + 12, true),
      rotation,
      translation,
      corners,
      confidence: dvOut.getFloat64(base + 176, true),
    };
  }

  destroy() {
    const exp = this.mod.exports;
    if (this.wsPtr) { exp.free(this.wsPtr); this.wsPtr = 0; }
    if (this.imgPtr) { exp.free(this.imgPtr); this.imgPtr = 0; }
    if (this.cfgPtr) { exp.free(this.cfgPtr); this.cfgPtr = 0; }
    if (this.outPtr) { exp.free(this.outPtr); this.outPtr = 0; }
  }
}
