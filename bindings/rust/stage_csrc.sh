#!/usr/bin/env bash
# Stage Caracal + Bobcat slim ZT C/C++ headers, sources, and LICENSE before `cargo package` / `cargo publish`.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
DEST="${SCRIPT_DIR}/caracal-sys/_csrc"

BOBCAT_DIR="${CARACAL_BOBCAT_DIR:-}"
if [[ -z "${BOBCAT_DIR}" ]]; then
  for cand in "${REPO_ROOT}/../bobcat" "${REPO_ROOT}/build/_deps/bobcat-src"; do
    if [[ -f "${cand}/include/bobcat/bobcat.h" && -f "${cand}/src/fec/api.cpp" ]]; then
      BOBCAT_DIR="${cand}"
      break
    fi
  done
fi
if [[ -z "${BOBCAT_DIR}" ]]; then
  echo "ERROR: Bobcat 1.0 source tree not found; set CARACAL_BOBCAT_DIR" >&2
  exit 1
fi

rm -rf "${DEST}"
mkdir -p "${DEST}/_bobcat/include" "${DEST}/_bobcat/src"
cp -R "${REPO_ROOT}/include" "${DEST}/include"
cp -R "${REPO_ROOT}/src" "${DEST}/src"
cp -R "${BOBCAT_DIR}/include/bobcat" "${DEST}/_bobcat/include/bobcat"
cp -R "${BOBCAT_DIR}/src/fec" "${DEST}/_bobcat/src/fec"
cp -f "${REPO_ROOT}/License.md" "${SCRIPT_DIR}/caracal-sys/LICENSE"
cp -f "${REPO_ROOT}/License.md" "${SCRIPT_DIR}/LICENSE"
echo "Staged Caracal + Bobcat slim ZT C/C++ sources and LICENSE into ${DEST}"
