#!/usr/bin/env bash
# Build freestanding 0-import WebAssembly SIMD128 & Scalar reactor modules for Caracal + Caracal-MS (M1/M3):
#   - caracal_simd128.wasm (-msimd128 per-TU SIMD128 leaves + -mno-simd128 baseline)
#   - caracal_scalar.wasm  (pure -mno-simd128 scalar baseline, 0 v128 instructions)
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_ROOT="${1:-${BUILD_ROOT:-${REPO_ROOT}/build-wasm}}"
OUT_DIR="${CARACAL_WASM_OUT_DIR:-${BUILD_ROOT}/dist}"
JOBS="${JOBS:-4}"

WASI_SYSROOT="${WASI_SYSROOT:-}"
if [[ -z "${WASI_SYSROOT}" ]]; then
    for cand in "/home/catid/wasm_simd128/carbon_tools/wasi-sysroot" "/opt/wasi-sdk/share/wasi-sysroot" "/usr/share/wasi-sysroot"; do
        if [[ -d "${cand}" ]]; then
            WASI_SYSROOT="${cand}"
            break
        fi
    done
fi
if [[ -z "${WASI_SYSROOT}" || ! -d "${WASI_SYSROOT}" ]]; then
    echo "ERROR: WASI_SYSROOT not found; set WASI_SYSROOT=/path/to/wasi-sysroot" >&2
    exit 1
fi

WASM_CLANG_RESOURCE_DIR="${WASM_CLANG_RESOURCE_DIR:-}"
if [[ -z "${WASM_CLANG_RESOURCE_DIR}" && -d "/home/catid/wasm_simd128/carbon_tools/clang-resource" ]]; then
    WASM_CLANG_RESOURCE_DIR="/home/catid/wasm_simd128/carbon_tools/clang-resource"
fi

CC_BIN="${CC:-}"
if [[ -z "${CC_BIN}" ]]; then
    for c in clang-20 clang-19 clang-18 clang; do
        if command -v "${c}" >/dev/null 2>&1; then CC_BIN="${c}"; break; fi
    done
fi
CXX_BIN="${CXX:-}"
if [[ -z "${CXX_BIN}" ]]; then
    for c in clang++-20 clang++-19 clang++-18 clang++; do
        if command -v "${c}" >/dev/null 2>&1; then CXX_BIN="${c}"; break; fi
    done
fi

RES_ARGS=()
if [[ -n "${WASM_CLANG_RESOURCE_DIR}" ]]; then
    RES_ARGS+=("-resource-dir=${WASM_CLANG_RESOURCE_DIR}")
fi

EXPORTS=(
    malloc
    free
    caracal_available
    caracal_detect
    caracal_ink
    caracal_print_width
    caracal_score
    caracal_workspace_size
    cms_available
    cms_coarse
    cms_detect
    cms_ink
    cms_workspace_size
)
EXPORT_LDFLAGS=()
for sym in "${EXPORTS[@]}"; do
    EXPORT_LDFLAGS+=("-Wl,--export=${sym}")
done

mkdir -p "${BUILD_ROOT}" "${OUT_DIR}"

STUBS_OBJ="${BUILD_ROOT}/wasi_freestanding_stubs.o"
"${CC_BIN}" --target=wasm32-wasi --sysroot="${WASI_SYSROOT}" "${RES_ARGS[@]}" \
    -O3 -mno-simd128 -fno-lto -Wall -Wextra -Werror \
    -c "${REPO_ROOT}/cmake/wasi_freestanding_stubs.c" -o "${STUBS_OBJ}"

build_variant() {
    local name="$1"
    local simd_opt="$2"
    local audit_flag="$3"
    local bdir="${BUILD_ROOT}/${name}"
    local out_wasm="${OUT_DIR}/caracal_${name}.wasm"

    cmake -S "${REPO_ROOT}" -B "${bdir}" \
        -DCMAKE_TOOLCHAIN_FILE="${REPO_ROOT}/cmake/wasm32.toolchain.cmake" \
        -DWASI_SYSROOT="${WASI_SYSROOT}" \
        -DWASM_CLANG_RESOURCE_DIR="${WASM_CLANG_RESOURCE_DIR}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=OFF \
        -DCARACAL_BUILD_TESTS=OFF \
        -DBUILD_TESTING=OFF \
        -DCARACAL_ENABLE_MULTISCALE=ON \
        -DCARACAL_ENABLE_WASM_SIMD128="${simd_opt}"

    cmake --build "${bdir}" -j "${JOBS}"

    "${CXX_BIN}" --target=wasm32-wasi --sysroot="${WASI_SYSROOT}" "${RES_ARGS[@]}" \
        -O3 -fno-exceptions -fno-rtti -fno-lto -mexec-model=reactor \
        -Wl,--no-entry -Wl,--stack-first -Wl,-z,stack-size=1048576 -Wl,--gc-sections -Wl,--strip-all \
        "${EXPORT_LDFLAGS[@]}" \
        "${bdir}/libcaracal.a" \
        "${bdir}/libcaracal_ms.a" \
        "${STUBS_OBJ}" \
        -o "${out_wasm}"

    python3 -B "${REPO_ROOT}/tests/audit_caracal.py" \
        --wasm-build-dir "${bdir}" \
        --wasm-module "${out_wasm}" \
        "${audit_flag}"
}

build_variant "simd128" "ON"  "--expect-simd128"
build_variant "scalar"  "OFF" "--forbid-simd128"

ls -lh "${OUT_DIR}/caracal_simd128.wasm" "${OUT_DIR}/caracal_scalar.wasm"
