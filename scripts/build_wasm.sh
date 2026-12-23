#!/usr/bin/env bash
# Standard declarations only. wasm-ld receives no sysroot objects or archives.
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:-build/wasm}
mkdir -p "$out"
root=${HEADER_ROOT:-/usr}
cpp=${CXX_HEADERS:-$root/lib/llvm-18/include/wasm32-wasi/c++/v1}
compile_unit(){
 local unit=$1 opts=-mno-simd128
 [[ $unit == *avx* || $unit == *neon* ]] && return 0
 [[ $unit == *wasm_simd128* ]] && opts=-msimd128
 local target=${unit#src/caracal/}
 clang++-20 --target=wasm32 -D__wasi__ -isystem "$cpp" -isystem "$root/include/wasm32-wasi" \
 -Iinclude -std=c++20 -O3 -ffreestanding -fno-exceptions -fno-rtti -fno-lto -fno-math-errno \
 -fvisibility=hidden -ffunction-sections -fdata-sections -DCARACAL_WASM_SIMD128_ENABLED=1 \
 "$opts" -mno-relaxed-simd -c "$unit" -o "$out/${target//\//_}.o"
}
export -f compile_unit
export out root cpp
printf '%s\n' src/caracal/*.cpp src/caracal/nested/*.cpp | xargs -P8 -n1 bash -ec 'compile_unit "$1"' _
clang-20 --target=wasm32 -ffreestanding -fno-math-errno -fno-lto -O3 -c cmake/wasm_runtime.c -o "$out/runtime.o"
mapfile -t exports < <(sed 's/^_/--export=/' src/caracal.exports)
wasm-ld-20 --no-entry --strip-all --gc-sections --stack-first -z stack-size=262144 --export=__heap_base --export-memory "${exports[@]}" "$out"/*.o -o "$out/caracal.wasm"
python3 -B tests/audit_caracal.py --wasm-build-dir "$out" --wasm-module "$out/caracal.wasm" --expect-simd128
