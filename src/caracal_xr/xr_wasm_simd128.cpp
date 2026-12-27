#if defined(__wasm_simd128__)
#include "parity.hpp"
#include <wasm_simd128.h>

namespace caracal::xr {
namespace {
using V = v128_t;
inline V load(const int16_t *p) { return wasm_v128_load(p); }
inline void store(int16_t *p, V x) { wasm_v128_store(p, x); }
inline V splat(int16_t x) { return wasm_i16x8_splat(x); }
inline V masked(V x, V y) { return wasm_v128_and(x, y); }
inline V add(V x, V y) { return wasm_i16x8_add(x, y); }
inline V sub(V x, V y) { return wasm_i16x8_sub(x, y); }
inline V sat(V x, V y) { return wasm_i16x8_add_sat(x, y); }
inline V minimum(V x, V y) { return wasm_i16x8_min(x, y); }
inline V even(V x, V y) {
  return wasm_i16x8_shuffle(x, y, 0,2,4,6,8,10,12,14);
}
inline V odd(V x, V y) {
  return wasm_i16x8_shuffle(x, y, 1,3,5,7,9,11,13,15);
}
inline int first(V x) { return wasm_i16x8_extract_lane(x, 0); }
#include "forward128.hpp"

void eliminate(Row *rows, int r, int p) {
  auto *base = reinterpret_cast<const uint8_t *>(rows + r);
  for (int i = 0; i < 168; ++i) {
    auto *dst = reinterpret_cast<uint8_t *>(rows + i);
    V mask = wasm_i32x4_splat(-int(rows[i].code.bit(p) & unsigned(i != r)));
    for (int j = 0; j < 64; j += 16)
      wasm_v128_store(dst + j, wasm_v128_xor(wasm_v128_load(dst + j),
                         masked(mask, wasm_v128_load(base + j))));
  }
}

uint32_t distance(const Bits &v, const Weights &w) {
  V bits = wasm_i64x2_splat(0x8040201008040201ULL);
  V sum = splat(0);
  for (int i = 0; i < 16; ++i) {
    V packed = splat(int16_t(v.w[i / 4] >> (16 * (i % 4))));
    V lanes = wasm_i8x16_shuffle(packed, packed, 0,0,0,0,0,0,0,0,
                                 1,1,1,1,1,1,1,1);
    V mask = wasm_i8x16_eq(masked(lanes, bits), bits);
    V weight = masked(mask, wasm_v128_load(w.value + i * 16));
    sum = add(sum, wasm_u16x8_extadd_pairwise_u8x16(weight));
  }
  V count = wasm_i8x16_add(wasm_i8x16_popcnt(wasm_v128_load(v.w)),
                           wasm_i8x16_popcnt(wasm_v128_load(v.w + 2)));
  V hard = wasm_u16x8_extadd_pairwise_u8x16(count);
  V mixed = wasm_i32x4_add(wasm_u32x4_extadd_pairwise_u16x8(sum),
                 wasm_i32x4_shl(wasm_u32x4_extadd_pairwise_u16x8(hard), 16));
  mixed = wasm_i32x4_add(mixed, wasm_i32x4_shuffle(mixed, mixed, 2,3,0,1));
  return wasm_i32x4_extract_lane(mixed, 0) + wasm_i32x4_extract_lane(mixed, 1);
}
} // namespace
const Kernels wasmSimd128{forward, eliminate, distance};
} // namespace caracal::xr
#endif
