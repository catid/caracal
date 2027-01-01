export const PixelFormat: Readonly<{
  GRAY8: 0, RGB24: 1, BGR24: 2, RGBA32: 3, BGRA32: 4, NV12: 5, NV21: 6, I420: 7
}>;
export interface VideoHit {
  trackId: number;
  ageFrames: number;
  corners: number[];
  id?: number;
  payload?: Uint8Array;
  payloadChanged?: boolean;
}
export function createVideo(source: BufferSource | WebAssembly.Module, width: number, height: number,
  options?: {kind?: 'position' | 'xr' | 'data', profile?: number, tracks?: number,
             camera?: {fx: number, fy: number, cx: number, cy: number}}): Promise<{
    reset(): void;
    push(pixels: Uint8Array | Uint8ClampedArray, format?: number, discontinuity?: boolean): VideoHit[];
  }>;
