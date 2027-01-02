#!/usr/bin/env bash
# Build freestanding 0-import WebAssembly SIMD128 & Scalar modules for the unified CARACAL_1.0 C API.
# Zero sysroot archives or host imports are linked; Bobcat supplies bulk memory and cmake/wasm_runtime.c provides math.
# Set WASM_RELAXED_SIMD=ON for an additional *_relaxed_simd128.wasm.
set -euo pipefail

cd "$(dirname "$0")/.."
out="${1:-build/wasm}"
mkdir -p "$out/obj_simd128" "$out/obj_scalar"

BOBCAT_DIR="${CARACAL_BOBCAT_DIR:-}"
if [[ -z "$BOBCAT_DIR" ]]; then
  for cand in \
    "bindings/rust/caracal-sys/_csrc/_bobcat" \
    "bindings/python/_csrc/_bobcat" \
    "../bobcat" \
    "build/_deps/bobcat-src" \
    "$out/_bobcat_8a5f8cc"; do
    if [[ -f "$cand/include/bobcat/bobcat.h" && -f "$cand/src/fec/detail/fec_unified.inl" ]]; then
      BOBCAT_DIR="$cand"
      break
    fi
  done
fi
if [[ -z "$BOBCAT_DIR" ]]; then
  BOBCAT_DIR="$out/_bobcat_8a5f8cc"
  git init -q "$BOBCAT_DIR"
  git -C "$BOBCAT_DIR" fetch --depth 1 https://github.com/catid/bobcat.git 8a5f8ccc7208289f8b54ed353759292c1b8ce47e
  git -C "$BOBCAT_DIR" checkout -q --detach FETCH_HEAD
fi
if [[ ! -f "$BOBCAT_DIR/include/bobcat/bobcat.h" || ! -f "$BOBCAT_DIR/src/fec/detail/fec_unified.inl" ]]; then
  echo "ERROR: Bobcat 2.0.0 source directory invalid: $BOBCAT_DIR" >&2
  exit 1
fi

CC_BIN="${CC:-}"
if [[ -z "$CC_BIN" ]]; then
  for c in clang-20 clang-19 clang-18 clang; do
    if command -v "$c" >/dev/null 2>&1; then CC_BIN="$c"; break; fi
  done
fi
CXX_BIN="${CXX:-}"
if [[ -z "$CXX_BIN" ]]; then
  for c in clang++-20 clang++-19 clang++-18 clang++; do
    if command -v "$c" >/dev/null 2>&1; then CXX_BIN="$c"; break; fi
  done
fi
LD_BIN="${WASM_LD:-}"
if [[ -z "$LD_BIN" ]]; then
  for l in wasm-ld-20 wasm-ld-19 wasm-ld-18 wasm-ld; do
    if command -v "$l" >/dev/null 2>&1; then LD_BIN="$l"; break; fi
  done
fi

SYS_INC=""
CXX_INC=""
if [[ -z "${WASI_SYSROOT:-}" && -n "${WASI_SDK_PATH:-}" && -d "${WASI_SDK_PATH}/share/wasi-sysroot" ]]; then
  WASI_SYSROOT="${WASI_SDK_PATH}/share/wasi-sysroot"
fi
if [[ -n "${WASI_SYSROOT:-}" && -d "${WASI_SYSROOT}/include" ]]; then
  if [[ -d "${WASI_SYSROOT}/include/wasm32-wasi" ]]; then
    SYS_INC="${WASI_SYSROOT}/include/wasm32-wasi"
  else
    SYS_INC="${WASI_SYSROOT}/include"
  fi
  for cand in "${WASI_SYSROOT}/include/wasm32-wasi/c++"/v[0-9]* "${WASI_SYSROOT}/include/c++"/v[0-9]*; do
    if [[ -f "$cand/cstdint" ]]; then CXX_INC="$cand"; break; fi
  done
fi
if [[ -z "$SYS_INC" ]]; then
  root="${HEADER_ROOT:-/usr}"
  for cand in "$root/include/wasm32-wasi" "/opt/wasi-sdk/share/wasi-sysroot/include/wasm32-wasi" "/opt/wasi-sdk/share/wasi-sysroot/include" "/usr/share/wasi-sysroot/include/wasm32-wasi" "/usr/share/wasi-sysroot/include"; do
    if [[ -d "$cand" ]]; then SYS_INC="$cand"; break; fi
  done
  for cand in "${CXX_HEADERS:-}" "$root/lib/llvm-20/include/wasm32-wasi/c++"/v[0-9]* "$root/lib/llvm-19/include/wasm32-wasi/c++"/v[0-9]* "$root/lib/llvm-18/include/wasm32-wasi/c++"/v[0-9]* "/opt/wasi-sdk/share/wasi-sysroot/include/wasm32-wasi/c++"/v[0-9]* "/opt/wasi-sdk/share/wasi-sysroot/include/c++"/v[0-9]* "/usr/share/wasi-sysroot/include/c++"/v[0-9]*; do
    if [[ -n "$cand" && -f "$cand/cstdint" ]]; then CXX_INC="$cand"; break; fi
  done
fi
if [[ -z "$SYS_INC" || -z "$CXX_INC" ]]; then
  echo "ERROR: wasm32 C/C++ headers not found; install wasi-libc + libc++-dev-wasm32 or set WASI_SYSROOT." >&2
  exit 1
fi

RES_ARGS=()
if [[ -n "${WASM_CLANG_RESOURCE_DIR:-}" ]]; then
  RES_ARGS+=("-resource-dir=${WASM_CLANG_RESOURCE_DIR}")
fi

compile_variant() {
  local mode="$1" objdir="$2" simd_flag=-mno-relaxed-simd
  [[ "$mode" == relaxed_simd128 ]] && simd_flag=-mrelaxed-simd
  rm -f "$objdir"/*.o "$objdir"/*.su
  local pids=() pid
  local common_cxx=(
    "$CXX_BIN" --target=wasm32 ${RES_ARGS[@]+"${RES_ARGS[@]}"} -D__wasi__
    -Iinclude -I"$BOBCAT_DIR/include"
    -std=c++20 -O3 -ffreestanding -fno-exceptions -fno-rtti -fno-lto -fstack-usage -fno-math-errno
    -fvisibility=hidden -fvisibility-inlines-hidden -ffunction-sections -fdata-sections
    -DBOBCAT_STATIC
  )

  for unit in src/*.cpp src/caracal/*.cpp src/caracal_xr/*.cpp src/caracal_data/*.cpp; do
    [[ "$unit" == *avx* || "$unit" == *neon* ]] && continue
    local relaxed=-mno-relaxed-simd
    local opts="-mno-simd128" defs=() extra_fp=()
    if [[ "$mode" != scalar ]]; then
      defs+=("-DCARACAL_WASM_SIMD128_ENABLED=1")
      [[ "$unit" == *wasm_simd128* ]] && { opts="-msimd128"; relaxed="$simd_flag"; }
    else
      [[ "$unit" == *wasm_simd128* ]] && continue
    fi
    if [[ "$unit" == src/caracal_xr/* || "$unit" == "src/caracal_data/data_api.cpp" || "$unit" == "src/caracal_data/data_vision.cpp" ]]; then
      extra_fp+=("-ffp-contract=off")
    fi
    local target="${unit#src/caracal/}"
    "${common_cxx[@]}" -isystem "$CXX_INC" -isystem "$SYS_INC" ${defs[@]+"${defs[@]}"} ${extra_fp[@]+"${extra_fp[@]}"} \
      "$opts" "$relaxed" -c "$unit" -o "$objdir/${target//\//_}.o" &
    pids+=("$!")
    if (( ${#pids[@]} == 8 )); then
      wait "${pids[0]}"
      pids=("${pids[@]:1}")
    fi
  done

  local bc_defs=(
    -I"$BOBCAT_DIR/src/fec" -UNDEBUG -fno-strict-aliasing -fno-tree-vectorize -fno-tree-slp-vectorize
    -nostdinc++ -nostdlibinc -DBOBCAT_WASM_ONLY -mbulk-memory -DBOBCAT_MAX_BLOCK=2048 -DBOBCAT_HAS_FEC_SCALAR=1
    -DBOBCAT_BUILDING -DBOBCAT_HAS_TU_TARGET_FLAGS=1 -DBOBCAT_HAS_WASM32=1
  )
  if [[ "$mode" != scalar ]]; then
    bc_defs+=(-DBOBCAT_HAS_FEC_WASM_SIMD128=1)
    "${common_cxx[@]}" "${bc_defs[@]}" \
      -msimd128 "$simd_flag" -x c++ -c "$BOBCAT_DIR/src/fec/bobcat_fec_wasm_simd128.inl" \
      -o "$objdir/bobcat_fec_wasm_simd128.o" &
    pids+=("$!")
  fi
  # Both modules support explicit scalar decode.
  for unit in api bobcat_fec_scalar; do
    "${common_cxx[@]}" "${bc_defs[@]}" \
      -mno-simd128 -mno-relaxed-simd -c "$BOBCAT_DIR/src/fec/$unit.cpp" \
      -o "$objdir/bobcat_$unit.o" &
    pids+=("$!")
  done

  for pid in "${pids[@]}"; do wait "$pid"; done
  "$CC_BIN" --target=wasm32 ${RES_ARGS[@]+"${RES_ARGS[@]}"} -ffreestanding -fno-math-errno -fno-lto -fstack-usage -O3 \
    -mno-simd128 -c cmake/wasm_runtime.c -o "$objdir/runtime.o"
}

compile_variant simd128 "$out/obj_simd128"
compile_variant scalar  "$out/obj_scalar"

mapfile -t exports < <(sed s/^_/--export=/ src/caracal.exports)
"$LD_BIN" --no-entry --strip-all --gc-sections --stack-first -z stack-size=262144 \
  --export=__heap_base --export-memory ${exports[@]+"${exports[@]}"} "$out/obj_simd128"/*.o -o "$out/caracal_simd128.wasm"
if [[ "${WASM_RELAXED_SIMD:-OFF}" == ON ]]; then
  mkdir -p "$out/obj_relaxed_simd128"
  compile_variant relaxed_simd128 "$out/obj_relaxed_simd128"
  "$LD_BIN" --no-entry --strip-all --gc-sections --stack-first -z stack-size=262144 \
    --export=__heap_base --export-memory ${exports[@]+"${exports[@]}"} "$out/obj_relaxed_simd128"/*.o -o "$out/caracal_relaxed_simd128.wasm"
fi
cp -f "$out/caracal_simd128.wasm" "$out/caracal.wasm"
"$LD_BIN" --no-entry --strip-all --gc-sections --stack-first -z stack-size=262144 \
  --export=__heap_base --export-memory ${exports[@]+"${exports[@]}"} "$out/obj_scalar"/*.o -o "$out/caracal_scalar.wasm"

python3 -B tests/audit_caracal.py --wasm-build-dir "$out/obj_simd128" --wasm-module "$out/caracal_simd128.wasm" --expect-simd128
python3 -B tests/audit_caracal.py --wasm-build-dir "$out/obj_scalar"  --wasm-module "$out/caracal_scalar.wasm"  --forbid-simd128

# Optional, separate benchmark module. Reuse the audited production objects.
if [[ "${CARACAL_WASM_BENCH:-0}" == 1 ]]; then
  "$CXX_BIN" --target=wasm32 ${RES_ARGS[@]+"${RES_ARGS[@]}"} -D__wasi__ \
    -isystem "$CXX_INC" -isystem "$SYS_INC" -Iinclude -Isrc \
    -std=c++20 -O3 -ffreestanding -fno-exceptions -fno-rtti -fno-lto \
    -mno-simd128 -c tests/bench_xr.cpp -o "$out/bench_xr.o"
  "$LD_BIN" --no-entry --strip-all --gc-sections --stack-first -z stack-size=262144 \
    --export=__heap_base --export-memory --export=xr_bench_bytes --export=xr_bench_prepare \
    --export=xr_bench_decode --export=xr_bench_track "$out/bench_xr.o" "$out/obj_simd128"/*.o \
    -o "$out/bench_xr.wasm"
fi
