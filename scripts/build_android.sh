#!/usr/bin/env bash
# Cross-build libcaracal.so for Android (arm64-v8a, armeabi-v7a, x86_64) with mandatory
# Android 15+ Play Store 16 KiB (0x4000) ELF PT_LOAD alignment and ABI/ISA audit verification.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_ROOT="${BUILD_ROOT:-${REPO_ROOT}/build-android}"
ANDROID_API="${ANDROID_API:-24}"
ABIS=(${ANDROID_ABIS:-arm64-v8a armeabi-v7a x86_64})
JOBS="${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.logicalcpu 2>/dev/null || echo 4)}"

NDK_DIR="${ANDROID_NDK_HOME:-${ANDROID_NDK_ROOT:-${ANDROID_NDK:-}}}"
if [[ -z "${NDK_DIR}" && -n "${ANDROID_HOME:-}" && -d "${ANDROID_HOME}/ndk" ]]; then
    NDK_DIR="$(ls -1d "${ANDROID_HOME}"/ndk/* 2>/dev/null | sort -V | tail -n 1 || true)"
fi
if [[ -z "${NDK_DIR}" || ! -f "${NDK_DIR}/build/cmake/android.toolchain.cmake" ]]; then
    echo "ERROR: Android NDK not found. Set ANDROID_NDK_HOME or ANDROID_NDK_ROOT." >&2
    exit 1
fi

TOOLCHAIN="${NDK_DIR}/build/cmake/android.toolchain.cmake"
LLVM_PREBUILT_BIN="$(ls -1d "${NDK_DIR}"/toolchains/llvm/prebuilt/*/bin 2>/dev/null | head -n 1 || true)"

READELF_BIN=""
for cand in "${LLVM_PREBUILT_BIN}/llvm-readelf" llvm-readelf-20 llvm-readelf-18 llvm-readelf readelf; do
    if [[ -n "${cand}" && -x "${cand}" ]]; then
        READELF_BIN="${cand}"
        break
    elif command -v "${cand}" >/dev/null 2>&1; then
        READELF_BIN="$(command -v "${cand}")"
        break
    fi
done
if [[ -z "${READELF_BIN}" ]]; then
    echo "ERROR: llvm-readelf / readelf not found to verify 16 KiB LOAD segment alignment." >&2
    exit 1
fi

verify_16k_alignment() {
    local elf_path="$1"
    python3 - "${READELF_BIN}" "${elf_path}" <<'PY'
import subprocess
import sys

readelf_bin, elf_path = sys.argv[1], sys.argv[2]
out = subprocess.check_output([readelf_bin, "-l", "-W", elf_path], text=True)
loads = []
for line in out.splitlines():
    s = line.strip()
    if s.startswith("LOAD"):
        toks = s.split()
        loads.append(int(toks[-1], 16))
if not loads:
    print(f"ERROR: no PT_LOAD segments found in {elf_path}", file=sys.stderr)
    sys.exit(1)
bad = [hex(a) for a in loads if a < 0x4000 or (a & 0x3fff) != 0]
if bad:
    print(f"ERROR: {elf_path} has PT_LOAD alignment < 16 KiB (0x4000): {bad}", file=sys.stderr)
    sys.exit(1)
print(f"PASS: {elf_path} PT_LOAD alignments = {[hex(a) for a in loads]} (>= 0x4000)")
PY
}

for abi in "${ABIS[@]}"; do
    bdir="${BUILD_ROOT}/${abi}"
    echo "=== Building Caracal for Android ABI=${abi} (API ${ANDROID_API}, 16 KiB pages) ==="
    cmake -S "${REPO_ROOT}" -B "${bdir}" \
        -DCMAKE_TOOLCHAIN_FILE="${TOOLCHAIN}" \
        -DANDROID_ABI="${abi}" \
        -DANDROID_PLATFORM="android-${ANDROID_API}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=ON \
        -DCARACAL_ANDROID_16K_PAGES=ON \
        -DCARACAL_BUILD_TESTS=OFF \
        -DCARACAL_WERROR=ON
    cmake --build "${bdir}" -j "${JOBS}"
    verify_16k_alignment "${bdir}/libcaracal.so"
    CARACAL_LLVM_BIN="${LLVM_PREBUILT_BIN}" python3 -B "${REPO_ROOT}/tests/audit_caracal.py" "${bdir}/libcaracal.so"
done

echo "PASS: All Android ABIs (${ABIS[*]}) built and verified (16 KiB PT_LOAD + CARACAL_0.1 ISA/ABI clean)."
