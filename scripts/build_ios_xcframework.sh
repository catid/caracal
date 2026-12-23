#!/usr/bin/env bash
# Build Caracal.xcframework for iOS (OS64 arm64 + Simulator universal arm64/x86_64).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_ROOT="${BUILD_ROOT:-${REPO_ROOT}/build-ios}"
OUT_XCFRAMEWORK="${OUT_XCFRAMEWORK:-${BUILD_ROOT}/Caracal.xcframework}"
DEPLOYMENT_TARGET="${DEPLOYMENT_TARGET:-14.0}"
JOBS="${JOBS:-$(sysctl -n hw.logicalcpu 2>/dev/null || getconf _NPROCESSORS_ONLN || echo 4)}"

if [[ "$(uname -s)" != "Darwin" ]]; then
    echo "ERROR: scripts/build_ios_xcframework.sh requires macOS with Xcode command-line tools." >&2
    exit 1
fi

for tool in cmake xcodebuild lipo; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "ERROR: required tool '${tool}' not found on PATH." >&2
        exit 1
    fi
done

TOOLCHAIN="${REPO_ROOT}/cmake/ios.toolchain.cmake"

build_slice() {
    local platform="$1"
    local bdir="${BUILD_ROOT}/${platform}"
    echo "=== Configuring Caracal iOS slice: ${platform} (iOS ${DEPLOYMENT_TARGET}) ==="
    cmake -S "${REPO_ROOT}" -B "${bdir}" \
        -DCMAKE_TOOLCHAIN_FILE="${TOOLCHAIN}" \
        -DPLATFORM="${platform}" \
        -DDEPLOYMENT_TARGET="${DEPLOYMENT_TARGET}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=OFF \
        -DCARACAL_BUILD_TOOLS=OFF \
        -DCARACAL_BUILD_TESTS=OFF \
        -DCARACAL_WERROR=ON
    cmake --build "${bdir}" --config Release -j "${JOBS}"
}

build_slice "OS64"
build_slice "SIMULATORARM64"
build_slice "SIMULATOR64"

find_static_lib() {
    local dir="$1"
    if [[ -f "${dir}/libcaracal.a" ]]; then
        echo "${dir}/libcaracal.a"
    elif [[ -f "${dir}/Release-iphoneos/libcaracal.a" ]]; then
        echo "${dir}/Release-iphoneos/libcaracal.a"
    elif [[ -f "${dir}/Release-iphonesimulator/libcaracal.a" ]]; then
        echo "${dir}/Release-iphonesimulator/libcaracal.a"
    else
        echo "ERROR: libcaracal.a not found under ${dir}" >&2
        exit 1
    fi
}

OS64_LIB="$(find_static_lib "${BUILD_ROOT}/OS64")"
SIM_ARM64_LIB="$(find_static_lib "${BUILD_ROOT}/SIMULATORARM64")"
SIM_X64_LIB="$(find_static_lib "${BUILD_ROOT}/SIMULATOR64")"

SIM_UNIV_DIR="${BUILD_ROOT}/simulator-universal"
mkdir -p "${SIM_UNIV_DIR}"
lipo -create "${SIM_ARM64_LIB}" "${SIM_X64_LIB}" -output "${SIM_UNIV_DIR}/libcaracal.a"

HEADERS_STAGE="${BUILD_ROOT}/headers-stage"
rm -rf "${HEADERS_STAGE}"
mkdir -p "${HEADERS_STAGE}/caracal"
cp -f "${REPO_ROOT}/include/caracal/caracal.h" "${HEADERS_STAGE}/caracal/caracal.h"
cp -f "${REPO_ROOT}/include/caracal/caracal.hpp" "${HEADERS_STAGE}/caracal/caracal.hpp"
cat > "${HEADERS_STAGE}/module.modulemap" << EOF
module Caracal [system] {
    umbrella header "caracal/caracal.h"
    export *
}
EOF

rm -rf "${OUT_XCFRAMEWORK}"
xcodebuild -create-xcframework \
    -library "${OS64_LIB}" -headers "${HEADERS_STAGE}" \
    -library "${SIM_UNIV_DIR}/libcaracal.a" -headers "${HEADERS_STAGE}" \
    -output "${OUT_XCFRAMEWORK}" 

echo "PASS: Created ${OUT_XCFRAMEWORK}"
