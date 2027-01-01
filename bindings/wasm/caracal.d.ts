export const Status: Readonly<{
  OK: 0;
  INVALID_ARGUMENT: 1;
  ABI_MISMATCH: 2;
  BUFFER_TOO_SMALL: 3;
  UNSUPPORTED_BACKEND: 4;
  DEGENERATE: 5;
  NO_CONVERGENCE: 6;
}>;
export const Profile: Readonly<{FAR: 0; GRID: 1; ARRAY16: 2; SC2: 3}>;
export const XRProfile: Readonly<{ANCHOR: 1}>;
export const XRKeyMode: Readonly<{PUBLIC: 1; SECRET: 2}>;
export const DataSize: Readonly<{DATA_16B: 1; DATA_32B: 2; DATA_64B: 3}>;
export const DataKeyMode: Readonly<{PUBLIC: 1; SECRET: 2}>;
export const DataEffort: Readonly<{ULTRA_FAST: 0; FAST: 1; BALANCED: 2; DEEP: 3}>;
export const Backend: Readonly<{
  AUTO: 0;
  SCALAR: 1;
  AVX2: 2;
  AVX512BW: 3;
  NEON: 4;
  WASM_SIMD128: 5;
}>;
export const Model: Readonly<{PINHOLE: 0; BROWN_CONRADY: 1; KANNALA_BRANDT: 2}>;
export const Flag: Readonly<{
  NONE: 0;
  ALLOW_MIRRORED: 1;
  ALLOW_INVERTED: 2;
  POSE: 4;
  REFINE: 8;
  UNDISTORT: 16;
  FAST: 32;
  MOTION_BLUR: 64;
}>;
export const DEFAULT_FLAGS: 28;
export const Logo: Readonly<{NONE: 0; RECT: 1; CIRCLE: 2}>;
export const HandMode: Readonly<{EYE_IN_HAND: 0; EYE_TO_HAND: 1}>;

export interface Camera {
  fx: number;
  fy: number;
  cx: number;
  cy: number;
  model?: number;
  k1?: number;
  k2?: number;
  k3?: number;
  k4?: number;
  p1?: number;
  p2?: number;
}
export interface Point {
  obj_x: number;
  obj_y: number;
  img_x: number;
  img_y: number;
}
export interface Options {
  points?: boolean;
  seed?: {rotation: number[]; translation: number[]};
  readout_time_s?: number;
  ang_vel_rad_s?: number[];
  lin_vel_m_s?: number[];
  sigma_px?: number;
  offset_x_px?: number;
  offset_y_px?: number;
  profile?: number;
  side_m?: number;
  erasure_mask?: bigint | number;
  erasureMask?: bigint | number;
  camera?: Camera;
  capacity?: number;
  backend?: number;
  flags?: number;
  extraFlags?: number;
  extra_flags?: number;
  stride?: number;
}
export interface Score {
  id: number;
  best: number;
  next: number;
  rot: number;
  mirrored: boolean;
  inverted: boolean;
}
export interface Detection {
  profile: number;
  points?: Point[];
  pose_ambiguity: number;
  pose_cov: number[];
  covariance_valid: boolean;
  id: number;
  pose_valid: boolean;
  mirrored: boolean;
  inverted: boolean;
  tier: number;
  mesh_count: number;
  mesh_xy: number[];
  meshXy: number[];
  vtc_bits: number;
  margin: number;
  board_h: number[];
  corners: number[];
  rotation: number[];
  translation: number[];
  reproj_err_px: number;
  confidence: number;
}
export interface XRPrint {
  print: number;
  side_m?: number;
  tenant?: number;
  keyMode?: number;
  key?: Uint8Array;
}
export interface XROptions extends Pick<Options,
  'seed' | 'readout_time_s' | 'ang_vel_rad_s' | 'lin_vel_m_s' | 'sigma_px' | 'backend' | 'stride'> {
  marker: XRPrint;
  camera: Camera;
}
export interface XRDetection extends Pick<Detection,
  'rotation' | 'translation' | 'corners' | 'reproj_err_px' | 'pose_ambiguity' |
  'pose_cov' | 'covariance_valid'> {
  print: number;
  tenant: number;
  payload_bits: number;
  payload: Uint8Array;
  visible: Uint8Array;
  visible_cells: number;
  hard_errors: number;
  tests: number;
  extrapolated_mask: number;
  matched_markers: number;
  iterations: number;
  inliers: number;
  points: Point[];
}
export interface DataPrint {
  size: number;
  side_m?: number;
  tenant?: number;
  keyMode?: number;
  key?: Uint8Array;
}
export interface DataOptions extends Pick<Options,
  'seed' | 'readout_time_s' | 'ang_vel_rad_s' | 'lin_vel_m_s' | 'sigma_px' | 'backend' | 'stride'> {
  marker: DataPrint;
  camera: Camera;
  effort?: number;
  maxVerifyCalls?: number;
  max_verify_calls?: number;
}
export interface DataDetection extends Pick<Detection,
  'rotation' | 'translation' | 'corners' | 'reproj_err_px' | 'pose_ambiguity' |
  'pose_cov' | 'covariance_valid'> {
  size: number;
  tenant: number;
  payload_bytes: number;
  verify_calls: number;
  mask_id: number;
  payload: Uint8Array;
  matched_markers: number;
  inliers: number;
  iterations: number;
}
export interface AlignedAllocation {
  readonly ptr: number;
  readonly bytes: number;
  view(): Uint8Array;
  free(): void;
}
export interface Caracal {
  readonly backend: number;
  readonly version: string;
  readonly abiVersion: number;
  readonly availableBackends: number;
  activeBackend(requested?: number): number;
  backendName(backend: number): string;
  available(backend: number): boolean;
  statusString(status: number): string;
  printWidth(profile: number): number;
  ink(profile: number, id: number, width: number, u: number, v: number): number;
  score(samples: Int8Array, backend?: number): Score;
  undistortPoint(camera: Camera, x: number, y: number): {u: number; v: number};
  logoMask(options: {profile: number; id?: number; logo?: number; logo_width?: number; logo_height?: number}): bigint;
  render(profile: number, id: number, pixels?: number, quiet?: number): Uint8Array;
  renderSvg(profile: number, id: number, side_mm?: number, quiet?: number): string;
  detect(gray: Uint8Array, width: number, height: number, options?: Options): Detection[];
  xrEncodeGrid(marker: XRPrint, payload: Uint8Array): {cells: number; ink: Uint8Array};
  xrRender(marker: XRPrint, payload: Uint8Array, pixels: number): Uint8Array;
  xrRenderSvg(marker: XRPrint, payload: Uint8Array): string;
  xrDetect(gray: Uint8Array, width: number, height: number, options: XROptions): XRDetection | null;
  dataEncodeGrid(marker: DataPrint, payload: Uint8Array): {cells: number; ink: Uint8Array};
  dataRender(marker: DataPrint, payload: Uint8Array, pixels: number): Uint8Array;
  dataRenderSvg(marker: DataPrint, payload: Uint8Array): string;
  dataDetect(gray: Uint8Array, width: number, height: number, options: DataOptions): DataDetection | null;
  allocAligned(bytes: number, align?: number): AlignedAllocation;
  destroy(): void;
  free(): void;
}
export type CaracalWasmSource =
  | BufferSource
  | Uint8Array
  | Response
  | WebAssembly.Module
  | string
  | URL;
export function createCaracal(binary: CaracalWasmSource): Promise<Caracal>;
export function loadCaracalWasm(source: CaracalWasmSource): Promise<Caracal>;

/** Return null from readBytes for a tier that is not installed. */
export function loadCaracalWasmAuto(
  readBytes: (filename: string) => ArrayBuffer | Uint8Array | null | PromiseLike<ArrayBuffer | Uint8Array | null>
): Promise<{ tier: "relaxed_simd128" | "simd128" | "scalar"; codec: Caracal }>;
export { createVideo, PixelFormat, type VideoHit } from './video.mjs';
