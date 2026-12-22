export declare const CaracalProfile: {
  readonly FAR: 0;
  readonly GRID: 1;
  readonly ARRAY16: 2;
};

export declare const CaracalBackend: {
  readonly AUTO: 0;
  readonly SCALAR: 1;
  readonly AVX2: 2;
  readonly AVX512BW: 3;
  readonly NEON: 4;
  readonly WASM_SIMD128: 5;
};

export declare const CaracalFlags: {
  readonly NONE: 0;
  readonly ALLOW_MIRRORED: 1;
  readonly ALLOW_INVERTED: 2;
};

export declare const CmsDesign: {
  readonly M1: 0;
  readonly M2: 1;
  readonly M3: 2;
  readonly M2_10: 3;
  readonly RS8: 4;
  readonly RS6: 5;
  readonly CSHC64: 6;
  readonly CSHC12: 7;
};

export declare const CmsBackend: {
  readonly AUTO: 0;
  readonly SCALAR: 1;
  readonly AVX2: 2;
  readonly AVX512BW: 3;
  readonly NEON: 4;
  readonly WASM_SIMD128: 5;
};

export interface CaracalScore {
  id: number;
  best: number;
  next: number;
  rot: number;
  mirrored: number;
  inverted: number;
}

export interface CmsScore {
  state: number;
  best: number;
  next: number;
}

export interface CaracalDetectConfig {
  profile?: number;
  fx?: number;
  fy?: number;
  cx?: number;
  cy?: number;
  sideM?: number;
  printWidth?: number;
  multiple?: boolean | number;
  erasureMask?: bigint | number;
  detectFlags?: number;
}

export interface CaracalDetection {
  id: number;
  poseValid: boolean;
  corners: Float64Array;
  rotation: Float64Array;
  translation: Float64Array;
  vtcBits: number;
  margin: number;
  meshCount: number;
  mirrored: number;
  inverted: number;
}

export interface CmsDetectConfig {
  design?: number;
  fill?: number;
  fx?: number;
  fy?: number;
  cx?: number;
  cy?: number;
  gamma?: number;
}

export interface CmsDetection {
  id: number;
  band: number;
  mirrored: number;
  inverted: number;
  rotation: Float64Array;
  translation: Float64Array;
  corners: Float64Array;
  confidence: number;
}

export declare function loadCaracalWasm(
  wasmSource: string | URL | ArrayBuffer | Uint8Array
): Promise<CaracalWasmModule>;

export declare class CaracalWasmModule {
  readonly instance: WebAssembly.Instance;
  readonly exports: WebAssembly.Exports;
  readonly memory: WebAssembly.Memory;
  destroy(): void;
  available(backend?: number): boolean;
  cmsAvailable(backend?: number): boolean;
  printWidth(profile: number): number;
  ink(profile: number, id: number, width: number, u: number, v: number): number;
  cmsInk(design: number, fill: number, id: number, u: number, v: number): number;
  score(samples64: Int8Array | number[], backend?: number): CaracalScore | null;
  cmsCoarse(samples64: Int8Array | number[], backend?: number): CmsScore | null;
  createDetector(width: number, height: number, stride?: number, capacity?: number): CaracalDetector;
  createMultiscaleDetector(width: number, height: number, stride?: number): CaracalMultiscaleDetector;
}

export declare class CaracalDetector {
  readonly width: number;
  readonly height: number;
  readonly stride: number;
  readonly capacity: number;
  frameView(): Uint8Array;
  detect(config?: CaracalDetectConfig): CaracalDetection[];
  destroy(): void;
}

export declare class CaracalMultiscaleDetector {
  readonly width: number;
  readonly height: number;
  readonly stride: number;
  frameView(): Uint8Array;
  detect(config?: CmsDetectConfig): CmsDetection | null;
  destroy(): void;
}
