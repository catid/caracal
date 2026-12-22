"""Audit static (.a), shared (.so), and WebAssembly (.o / .wasm) Caracal & Caracal-MS artifacts."""
import argparse
import glob
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path

EXPECTED_CARACAL_EXPORTS = {
    "caracal_available",
    "caracal_detect",
    "caracal_ink",
    "caracal_print_width",
    "caracal_score",
    "caracal_workspace_size",
}

EXPECTED_CARACAL_MS_EXPORTS = {
    "cms_available",
    "cms_coarse",
    "cms_detect",
    "cms_ink",
    "cms_workspace_size",
}

EXPECTED_WASM_FUNC_EXPORTS = (
    EXPECTED_CARACAL_EXPORTS | EXPECTED_CARACAL_MS_EXPORTS | {"malloc", "free"}
)

LINKER_MARKER_SYMS = {
    "_edata",
    "_end",
    "__bss_start",
    "__bss_start__",
    "__bss_end__",
    "__end__",
    "_bss_end__",
}

WASM_SIMD_MNEMONIC_RE = re.compile(
    r"\b(?:v128\.|i8x16\.|u8x16\.|i16x8\.|u16x8\.|i32x4\.|u32x4\.|i64x2\.|u64x2\.|f32x4\.|f64x2\.)[a-z0-9_]+\b"
)


def pick_tool(llvm_names, gnu_name):
    llvm_dir = os.environ.get("CARACAL_LLVM_BIN", "")
    if llvm_dir:
        for name in llvm_names:
            cand = os.path.join(llvm_dir, name)
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return cand, True
    for name in llvm_names:
        found = shutil.which(name)
        if found:
            return found, True
    found = shutil.which(gnu_name)
    if not found:
        raise RuntimeError(f"Required binary tool '{gnu_name}' (or {llvm_names}) not found")
    return found, False


OBJDUMP, IS_LLVM_OBJDUMP = pick_tool(["llvm-objdump-20", "llvm-objdump-19", "llvm-objdump-18", "llvm-objdump"], "objdump")
NM, _ = pick_tool(["llvm-nm-20", "llvm-nm-19", "llvm-nm-18", "llvm-nm"], "nm")
SIZE, _ = pick_tool(["llvm-size-20", "llvm-size-19", "llvm-size-18", "llvm-size"], "size")
READELF, _ = pick_tool(["llvm-readelf-20", "llvm-readelf-19", "llvm-readelf-18", "llvm-readelf"], "readelf")


def run_tool(cmd):
    return subprocess.check_output(cmd, text=True)


def objdump_disasm(paths, is_wasm=False):
    args = [OBJDUMP, "-d", "-C"]
    if IS_LLVM_OBJDUMP and not is_wasm:
        args.append("--x86-asm-syntax=att")
    return run_tool([*args, *paths])


def check_no_banned_symbols(nm_text, label):
    assert not re.search(
        r"_GLOBAL__sub_I|__cxx_global_var_init|__cxa_guard|\bDictionary\b",
        nm_text,
    ), f"Forbidden static constructor or guard in {label}"
    assert not re.search(
        r"\bU (?:malloc|calloc|realloc|aligned_alloc|posix_memalign|operator new|_Znwm|_Znam)\b",
        nm_text,
    ), f"Forbidden heap allocator import in {label}"
    assert not re.search(
        r"\bU (?:__cxa_throw|__cxa_allocate_exception|__cxa_begin_catch)\b|\b_ZTI",
        nm_text,
    ), f"Forbidden C++ exception/RTTI symbol in {label}"


def audit_object_units(unit_paths, label, expect_wasm_simd128=True):
    nm_out = run_tool([NM, "-C", *unit_paths])
    check_no_banned_symbols(nm_out, label)

    is_wasm = any(p.endswith(".wasm") for p in unit_paths)
    hdrs = run_tool([OBJDUMP, "-h", *unit_paths])
    assert not re.search(r"\.init_array|\.ctors\b", hdrs), f"Static init section found in {label}"

    if "file format wasm" not in hdrs.lower():
        sizes = run_tool([SIZE, *unit_paths])
        print(sizes, end="")
        rows = [r for r in sizes.splitlines()[1:] if r.strip()]
        assert rows, f"No size rows emitted for {label}"
        for row in rows:
            cols = row.split()
            assert int(cols[2]) == 0, f"Non-zero BSS in {label}: {row}"
    else:
        is_wasm = True
        assert not re.search(r"\.bss\.", hdrs), f"Non-zero .bss section in WASM {label}"

    dis = objdump_disasm(unit_paths, is_wasm=is_wasm)
    parts = re.split(r"(?m)^([^\n:]*\.(?:o|obj))\)?:\s+file format\s+([^\s\n]+)", dis)
    assert len(parts) > 1, f"Failed to parse object disassembly headers for {label}"

    saw_wasm_simd_tu = False
    for i in range(1, len(parts), 3):
        member = os.path.basename(parts[i].split("(")[-1])
        fmt = parts[i + 1].lower()
        asm = parts[i + 2]

        if "wasm" in fmt:
            simd_hits = WASM_SIMD_MNEMONIC_RE.findall(asm)
            if "wasm_simd128" in member:
                saw_wasm_simd_tu = True
                assert simd_hits, f"Expected WASM SIMD128 instructions in {member}, found 0"
                assert any(m.startswith("i16x8.") for m in simd_hits), (
                    f"Missing i16x8.* FWHT butterflies in {member}"
                )
            else:
                assert not simd_hits, (
                    f"WASM SIMD128 leak in baseline TU {member}: {simd_hits[:5]}"
                )

        elif "x86-64" in fmt or "x86_64" in fmt or "i386" in fmt or "elf64-x86-64" in fmt or "elf32-i386" in fmt:
            assert not re.search(r"\bvpdp\w+", asm), f"Forbidden VNNI instruction in {member}"
            if "avx512" not in member:
                assert not re.search(
                    r"%zmm|%k[0-7]|^\s*[0-9a-f]+:\s+62\s+[0-9a-f]{2}\s", asm, re.M
                ), f"AVX-512 leak in {member}"
            if "avx" not in member:
                assert not re.search(
                    r"%ymm|\bv[a-z0-9]+\s+[^\n]*%[xy]mm", asm
                ), f"AVX leak in baseline {member}"
            elif "avx512" in member:
                assert re.search(r"vpaddw[^\n]*%zmm", asm) and re.search(
                    r"vpsubw[^\n]*%zmm", asm
                ), f"Missing AVX-512BW vpaddw/vpsubw in {member}"
                spills = re.findall(
                    r"^[^\n]*(?:%zmm\d+[^\n]*%(?:rsp|rbp)|%(?:rsp|rbp)[^\n]*%zmm\d+)[^\n]*$",
                    asm,
                    re.M,
                )
                assert not spills, f"ZMM stack spill in {member}:\n" + "\n".join(spills[:5])
            else:
                assert re.search(r"vpaddw[^\n]*%ymm", asm) and re.search(
                    r"vpsubw[^\n]*%ymm", asm
                ), f"Missing AVX2 vpaddw/vpsubw in {member}"
                spills = re.findall(
                    r"^[^\n]*(?:%ymm\d+[^\n]*%(?:rsp|rbp)|%(?:rsp|rbp)[^\n]*%ymm\d+)[^\n]*$",
                    asm,
                    re.M,
                )
                assert not spills, f"YMM stack spill in {member}:\n" + "\n".join(spills[:5])

        elif "aarch64" in fmt or "arm64" in fmt:
            leaks = re.findall(
                r"^[^\n]*(?:\b(?:[us]dot|usdot|sudot|bfdot|smmla|ummla|eor3|rax1|xar|bcax|pmull2?|aese|aesd|sha1[a-z0-9]*|sha256[a-z0-9]*|sha512[a-z0-9]*)\b|\bz(?:[0-9]|[12][0-9]|3[01])\.[bhsdq])[^\n]*$",
                asm,
                re.M,
            )
            assert not leaks, f"Non-ARMv8.0-A ISA leak in {member}:\n" + "\n".join(leaks[:5])
            if "neon" in member:
                assert re.search(r"\badd\s+v\d+\.8h\b", asm) and re.search(
                    r"\bsub\s+v\d+\.8h\b", asm
                ), f"Missing NEON v.8h add/sub in {member}"
                q_spills = re.findall(
                    r"^[^\n]*(?:\b(?:str|ldr|stp|ldp|stur|ldur|stnp|ldnp)\s+q\d+\b[^\n]*\[(?:sp|x29|fp)\b|\b(?:st|ld)[1-4]\b[^\n]*(?:16b|8h|4s|2d|1q)[^\n]*\[(?:sp|x29|fp)\b)[^\n]*$",
                    asm,
                    re.M,
                )
                assert not q_spills, f"ARM64 Q-register stack spill in {member}:\n" + "\n".join(q_spills[:5])

        elif "arm" in fmt:
            if "neon" in member:
                assert re.search(r"\bvadd\.i16\s+q\d+", asm) and re.search(
                    r"\bvsub\.i16\s+q\d+", asm
                ), f"Missing ARMv7 NEON vadd.i16/vsub.i16 in {member}"

    if is_wasm and expect_wasm_simd128:
        assert saw_wasm_simd_tu, f"Expected wasm_simd128 leaf TU in {label}"


def audit_shared_library(so_path: Path):
    is_ms = "caracal_ms" in so_path.name
    expected_exports = EXPECTED_CARACAL_MS_EXPORTS if is_ms else EXPECTED_CARACAL_EXPORTS
    expected_ver = "CARACAL_MS_0.1" if is_ms else "CARACAL_0.1"

    file_hdr = run_tool([READELF, "-h", "-W", str(so_path)])
    sec_hdr = run_tool([READELF, "-S", "-W", str(so_path)])
    prog_hdr = run_tool([READELF, "-l", "-W", str(so_path)])

    is_aarch64 = "AArch64" in file_hdr
    is_android = ".note.android.ident" in sec_hdr
    min_align = 0x10000 if (is_aarch64 and not is_android) else 0x4000

    loads = []
    for line in prog_hdr.splitlines():
        s = line.strip()
        if s.startswith("LOAD"):
            loads.append(int(s.split()[-1], 16))
    assert loads, f"No PT_LOAD segments in {so_path}"
    bad = [hex(a) for a in loads if a < min_align or (a & (min_align - 1)) != 0]
    assert not bad, (
        f"{so_path} PT_LOAD alignments {[hex(a) for a in loads]} < required {hex(min_align)}"
    )

    dyn_syms = run_tool([READELF, "--dyn-syms", "-W", str(so_path)])
    exported = set()
    imported = set()
    saw_version = False
    for line in dyn_syms.splitlines():
        parts = line.split()
        if len(parts) < 8 or not parts[0].endswith(":"):
            continue
        bind = parts[4]
        ndx = parts[6]
        raw_name = parts[7]
        if f"@{expected_ver}" in raw_name:
            saw_version = True
        sym = raw_name.split("@")[0]
        if not sym:
            continue
        if ndx == "UND":
            imported.add(sym)
        elif ndx == "ABS":
            if sym == expected_ver:
                saw_version = True
        elif bind in ("GLOBAL", "WEAK") and sym not in LINKER_MARKER_SYMS:
            exported.add(sym)

    assert saw_version, f"Missing {expected_ver} symbol version in {so_path}"
    assert exported == expected_exports, (
        f"Exported dynamic symbols mismatch in {so_path}:\n"
        f"  got:      {sorted(exported)}\n"
        f"  expected: {sorted(expected_exports)}"
    )
    banned_imports = {
        s
        for s in imported
        if s in {"malloc", "calloc", "realloc", "aligned_alloc", "posix_memalign", "_Znwm", "_Znam"}
        or s.startswith("__cxa_throw")
        or s.startswith("__cxa_allocate_exception")
        or s.startswith("_ZTI")
    }
    assert not banned_imports, f"Forbidden dynamic imports in {so_path}: {sorted(banned_imports)}"

    bdir = so_path.resolve().parent
    obj_sub = "caracal_ms" if is_ms else "caracal"
    obj_tgt = "caracal_ms_obj.dir" if is_ms else "caracal_obj.dir"
    lib_tgt = "caracal_ms.dir" if is_ms else "caracal.dir"
    objs = sorted(
        glob.glob(str(bdir / "CMakeFiles" / obj_tgt / "src" / obj_sub / "*.o"))
        or glob.glob(str(bdir / "CMakeFiles" / lib_tgt / "src" / obj_sub / "*.o"))
    )
    assert objs, f"Could not find per-TU .o files under {bdir}/CMakeFiles/ to audit {so_path}"
    audit_object_units(objs, f"{so_path.name} object TUs")
    print(
        f"Verified shared library {so_path.name}: PT_LOAD={[hex(a) for a in loads]} (>= {hex(min_align)}), "
        f"exports={len(exported)}/{len(expected_exports)}"
    )


def _read_uleb128(data: bytes, pos: int):
    val = 0
    shift = 0
    while True:
        b = data[pos]
        pos += 1
        val |= (b & 0x7F) << shift
        if (b & 0x80) == 0:
            return val, pos
        shift += 7


def _wasm_linking_init_funcs(raw: bytes) -> int:
    if raw[:8] != b"\x00asm\x01\x00\x00\x00":
        return 0
    pos = 8
    init_cnt = 0
    while pos < len(raw):
        sec_id = raw[pos]
        pos += 1
        sec_len, pos = _read_uleb128(raw, pos)
        end = pos + sec_len
        if sec_id == 0:
            p = pos
            nlen, p = _read_uleb128(raw, p)
            name = raw[p : p + nlen].decode("utf-8", "replace")
            p += nlen
            if name == "linking" and p < end:
                _ver, p = _read_uleb128(raw, p)
                while p < end:
                    sub_id = raw[p]
                    p += 1
                    sub_len, p = _read_uleb128(raw, p)
                    sub_end = p + sub_len
                    if sub_id == 6:
                        cnt, _ = _read_uleb128(raw, p)
                        init_cnt += cnt
                    p = sub_end
        pos = end
    return init_cnt


def _check_no_wasm_relaxed_simd(dis_text: str, label: str):
    for ln in dis_text.splitlines():
        m = re.match(r"^\s*[0-9a-fA-F]+:\s+([0-9a-fA-F]{2}(?:\s+[0-9a-fA-F]{2})*)\s+([A-Za-z0-9_.]+)", ln)
        if not m:
            continue
        raw_hex, mnem = m.group(1), m.group(2)
        assert "relaxed" not in mnem, f"Unexpected Relaxed-SIMD {mnem!r} in {label}"
        bs = [int(x, 16) for x in raw_hex.split()]
        if bs and bs[0] == 0xFD and len(bs) > 1:
            subop, _ = _read_uleb128(bytes(bs[1:]), 0)
            assert not (0x100 <= subop <= 0x11F), f"Unexpected Relaxed-SIMD opcode {raw_hex!r} in {label}"


def parse_wasm_imports_exports(wasm_path: Path):
    raw = wasm_path.read_bytes()
    assert raw[:8] == b"\x00asm\x01\x00\x00\x00", f"Invalid WASM header in {wasm_path}"
    pos = 8
    imports = []
    func_exports = set()
    other_exports = {}
    while pos < len(raw):
        sec_id = raw[pos]
        pos += 1
        sec_len, pos = _read_uleb128(raw, pos)
        end = pos + sec_len
        if sec_id == 2:  # Import section
            cnt, p = _read_uleb128(raw, pos)
            for _ in range(cnt):
                mlen, p = _read_uleb128(raw, p)
                mod = raw[p : p + mlen].decode("utf-8", "replace")
                p += mlen
                flen, p = _read_uleb128(raw, p)
                fld = raw[p : p + flen].decode("utf-8", "replace")
                p += flen
                kind = raw[p]
                p += 1
                if kind == 0:
                    _, p = _read_uleb128(raw, p)
                else:
                    raise AssertionError(f"Unexpected non-func import {mod}.{fld} (kind={kind})")
                imports.append(f"{mod}.{fld}")
        elif sec_id == 7:  # Export section
            cnt, p = _read_uleb128(raw, pos)
            for _ in range(cnt):
                nlen, p = _read_uleb128(raw, p)
                name = raw[p : p + nlen].decode("utf-8", "replace")
                p += nlen
                kind = raw[p]
                p += 1
                _, p = _read_uleb128(raw, p)
                if kind == 0:
                    func_exports.add(name)
                else:
                    other_exports[name] = kind
        pos = end
    return imports, func_exports, other_exports


def audit_wasm_build(bdir: Path, wasm_path: Path, expect_simd128: bool):
    objs = sorted(p for p in (
        glob.glob(str(bdir / "CMakeFiles" / "caracal_obj.dir" / "src" / "caracal" / "*.o*"))
        + glob.glob(str(bdir / "CMakeFiles" / "caracal_ms_obj.dir" / "src" / "caracal_ms" / "*.o*"))
    ) if p.endswith((".o", ".obj")))
    assert objs, f"No WASM object files found under {bdir}/CMakeFiles/"
    for op in objs:
        n_init = _wasm_linking_init_funcs(Path(op).read_bytes())
        assert n_init == 0, f"Forbidden WASM_INIT_FUNCS ({n_init}) in {op}"
    audit_object_units(objs, f"WASM object TUs ({bdir.name})", expect_wasm_simd128=expect_simd128)

    imports, func_exports, other_exports = parse_wasm_imports_exports(wasm_path)
    assert imports == [], f"Expected 0 host imports in freestanding {wasm_path.name}, got {imports}"
    assert "memory" in other_exports, f"Missing exported linear memory in {wasm_path.name}"
    allowed_extra = {"_initialize", "__wasm_call_ctors"}
    unexpected = func_exports - EXPECTED_WASM_FUNC_EXPORTS - allowed_extra
    missing = EXPECTED_WASM_FUNC_EXPORTS - func_exports
    assert not missing and not unexpected, (
        f"WASM exports mismatch in {wasm_path.name}: missing={sorted(missing)}, unexpected={sorted(unexpected)}"
    )

    dis = objdump_disasm([str(wasm_path)], is_wasm=True)
    _check_no_wasm_relaxed_simd(dis, wasm_path.name)
    simd_hits = WASM_SIMD_MNEMONIC_RE.findall(dis)
    if expect_simd128:
        assert len(simd_hits) >= 200, (
            f"Expected >= 200 WASM SIMD128 instructions in {wasm_path.name}, got {len(simd_hits)}"
        )
    else:
        assert len(simd_hits) == 0, (
            f"Forbidden WASM SIMD128 instructions in scalar {wasm_path.name}: {simd_hits[:10]}"
        )
    print(
        f"PASS: WASM audit clean ({wasm_path.name}, {wasm_path.stat().st_size} B): "
        f"0 imports, {len(EXPECTED_WASM_FUNC_EXPORTS)}/13 C99+alloc exports, "
        f"TUs={len(objs)}, simd128_insns={len(simd_hits)}"
    )


def main():
    if len(sys.argv) == 2 and not sys.argv[1].startswith("-"):
        target = Path(sys.argv[1])
        assert target.is_file(), f"Target does not exist: {target}"
        if target.name.endswith(".a"):
            audit_object_units([str(target)], target.name)
        elif ".so" in target.name:
            audit_shared_library(target)
        else:
            raise ValueError(f"Unsupported artifact extension: {target}")
        print("Verified constructor, allocation, BSS, spill, and ISA isolation checks")
        return

    ap = argparse.ArgumentParser()
    ap.add_argument("--wasm-build-dir", required=True, type=Path)
    ap.add_argument("--wasm-module", required=True, type=Path)
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--expect-simd128", action="store_true")
    grp.add_argument("--forbid-simd128", action="store_true")
    args = ap.parse_args()
    audit_wasm_build(args.wasm_build_dir, args.wasm_module, expect_simd128=args.expect_simd128)


if __name__ == "__main__":
    main()
