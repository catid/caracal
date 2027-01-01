"""Audit static (.a), shared (.so), and WebAssembly (.o / .wasm) Caracal 1.0 (CARACAL_1.0) artifacts."""
import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


def ensure(cond, msg):
    if not cond:
        raise RuntimeError(str(msg))


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from verify_perf_gates import (
    EXPECTED_27_EXPORTS,
    EXPECTED_XR_EXPORTS,
    EXPECTED_DATA_EXPORTS,
    EXPECTED_EXPORTS,
    parse_exports_list,
    parse_map_exports,
)

ensure(
    len(EXPECTED_27_EXPORTS) == 27
    and len(EXPECTED_XR_EXPORTS) == 8
    and len(EXPECTED_DATA_EXPORTS) == 8
    and len(EXPECTED_EXPORTS) == 61,
    "ABI count mismatch",
)
ensure(
    parse_map_exports((ROOT / "src/caracal.map").read_text()) == EXPECTED_EXPORTS,
    "src/caracal.map does not match the frozen 61-symbol single CARACAL_1.0 version node",
)
ensure(
    parse_exports_list((ROOT / "src/caracal.exports").read_text()) == EXPECTED_EXPORTS,
    "src/caracal.map and src/caracal.exports symbol sets differ",
)
EXPECTED_WASM_FUNC_EXPORTS = EXPECTED_EXPORTS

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

WASM_RELAXED_SIMD_RE = re.compile(
    r"\b(?:i8x16|i16x8|i32x4|i64x2|f32x4|f64x2)\.relaxed_[a-z0-9_]+\b"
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


OBJDUMP, IS_LLVM_OBJDUMP = pick_tool(
    ["llvm-objdump-20", "llvm-objdump-19", "llvm-objdump-18", "llvm-objdump"], "objdump"
)
NM, _ = pick_tool(["llvm-nm-20", "llvm-nm-19", "llvm-nm-18", "llvm-nm"], "nm")
SIZE, _ = pick_tool(["llvm-size-20", "llvm-size-19", "llvm-size-18", "llvm-size"], "size")
READELF, _ = pick_tool(
    ["llvm-readelf-20", "llvm-readelf-19", "llvm-readelf-18", "llvm-readelf"], "readelf"
)


def run_tool(cmd):
    return subprocess.check_output(cmd, text=True)


def objdump_disasm(paths, is_wasm=False):
    args = [OBJDUMP, "-d", "-C"]
    if IS_LLVM_OBJDUMP and not is_wasm:
        args.append("--x86-asm-syntax=att")
    return run_tool([*args, *paths])


def discover_objects(target_path: Path, explicit_objects):
    if explicit_objects:
        objs = [str(Path(p).resolve()) for p in explicit_objects]
        for o in objs:
            ensure(Path(o).is_file(), f"Explicit object file missing: {o}")
        return sorted(objs)
    cur = target_path.resolve().parent
    for _ in range(4):
        cand = cur / "CMakeFiles/caracal_obj.dir"
        if cand.is_dir():
            objs = list(map(str, cand.rglob("*.o")))
            deps_dir = cur / "_deps/bobcat-build/CMakeFiles"
            if deps_dir.is_dir():
                objs.extend(map(str, deps_dir.rglob("*.o")))
            if objs:
                return sorted(set(objs))
        cur = cur.parent
    return []


def audit_stack(target_path: Path, explicit_objects=None):
    objs = discover_objects(target_path, explicit_objects)
    ensure(objs, f"Could not locate object files for stack audit near {target_path}")
    frames = []
    for o in objs:
        report = Path(o).with_suffix(".su")
        ensure(report.exists(), f"Missing .su stack report: {report}")
        for line in report.read_text().splitlines():
            name, size, kind = line.rsplit("\t", 2)
            ensure(kind in {"static", "dynamic,bounded"}, f"Unbounded stack frame: {line}")
            frames.append((int(size), name))
    ensure(frames, f"No stack frames parsed for {target_path}")
    print("Largest stack frame", max(frames))
    ensure(max(frames)[0] <= 12288, f"Stack frame > 12288 B: {sorted(frames, reverse=True)[:5]}")


def check_no_banned_symbols(nm_raw, nm_demangled, label):
    ensure(
        not re.search(
            r"_GLOBAL__sub_I|__cxx_global_var_init|__cxa_guard|\bDictionary\b",
            nm_raw,
        ),
        f"Forbidden static constructor or guard in {label}",
    )
    ensure(
        not re.search(
            r"\bU (?:malloc|calloc|realloc|aligned_alloc|posix_memalign|_Znwm|_Znam|_ZdlPv|_ZdaPv)\b",
            nm_raw,
        )
        and not re.search(r"\bU operator new\b", nm_demangled),
        f"Forbidden heap allocator import in {label}",
    )
    ensure(
        not re.search(
            r"\bU (?:__cxa_throw|__cxa_allocate_exception|__cxa_begin_catch)\b|\b_ZT[ISV][A-Za-z0-9_]+",
            nm_raw,
        )
        and not re.search(r"\btypeinfo (?:for|name for)\b", nm_demangled),
        f"Forbidden C++ exception/RTTI symbol in {label}",
    )


def _check_no_wasm_relaxed_simd(dis_text: str, label: str):
    hits = WASM_RELAXED_SIMD_RE.findall(dis_text)
    ensure(not hits, f"Forbidden WASM Relaxed-SIMD instructions in {label}: {hits[:8]}")


def audit_object_units(unit_paths, label, expect_wasm_simd128=True):
    nm_raw = run_tool([NM, *unit_paths])
    nm_demangled = run_tool([NM, "-C", *unit_paths])
    check_no_banned_symbols(nm_raw, nm_demangled, label)
    for up in unit_paths:
        bname = os.path.basename(up)
        if "avx" in bname and up.endswith(".o"):
            up_nm = run_tool([NM, up])
            weak_syms = re.findall(r"^\S*\s+[Ww]\s+(\S+)$", up_nm, re.M)
            ensure(
                not weak_syms,
                f"Forbidden weak/COMDAT symbol in AVX TU {bname} (risk of baseline COMDAT SIGILL): {weak_syms}",
            )

    is_wasm = any(p.endswith(".wasm") for p in unit_paths)
    hdrs = run_tool([OBJDUMP, "-h", *unit_paths])
    ensure(
        not re.search(r"\.init_array|\.ctors\b", hdrs),
        f"Static init section found in {label}",
    )

    if "file format wasm" not in hdrs.lower():
        weak = re.findall(r"(?m)^\s*[0-9a-fA-F]+\s+W\s+(\S+)$", nm_raw)
        ensure(not weak, f"Weak text definitions in {label}: {weak[:8]}")
        sizes = run_tool([SIZE, *unit_paths])
        print(sizes, end="")
        rows = [r for r in sizes.splitlines()[1:] if r.strip()]
        ensure(rows, f"No size rows emitted for {label}")
        for row in rows:
            cols = row.split()
            ensure(int(cols[2]) == 0, f"Non-zero BSS in {label}: {row}")
    else:
        is_wasm = True
        readobj, _ = pick_tool(
            ["llvm-readobj-20", "llvm-readobj-19", "llvm-readobj-18"], "llvm-readobj"
        )
        symbols = run_tool([readobj, "--symbols", *unit_paths])
        functions = [
            sym for sym in re.findall(r"Symbol \{(.*?)\n  \}", symbols, re.S)
            if "Type: FUNCTION" in sym
        ]
        ensure(functions, f"No WASM function symbols parsed in {label}")
        weak = [s for s in functions if "BINDING_WEAK" in s]
        ensure(not weak, f"Weak WASM functions in {label}: {weak[:4]}")
        ensure(not re.search(r"\.bss\.", hdrs), f"Non-zero .bss section in WASM {label}")

    dis = objdump_disasm(unit_paths, is_wasm=is_wasm)
    parts = re.split(r"(?m)^([^\n:]*\.(?:o|obj))\)?:\s+file format\s+([^\s\n]+)", dis)
    ensure(len(parts) > 1, f"Failed to parse object disassembly headers for {label}")

    wasm_simd_tus = set()
    leaves = set()
    for i in range(1, len(parts), 3):
        raw_path = parts[i].split("(")[-1]
        member = os.path.basename(raw_path)
        fmt = parts[i + 1].lower()
        asm = parts[i + 2]
        # With frame pointers omitted, Clang uses %rbp for row pointers
        # including (%rbp) and (%rbp,%r11). Check every %rsp access and
        # fixed slots below the frame pointer, as for the FEC kernels.
        stack_operand = r"(?:%rsp\b|-(?:0x[0-9a-fA-F]+|\d+)\(\s*%rbp\s*\))"
        is_bobcat_fec = "bobcat_fec_" in member
        for leaf in ("avx2", "avx512", "neon", "wasm_simd128"):
            if f"xr_{leaf}." in member:
                leaves.add(("xr", leaf))
            if f"fwht_{leaf}." in member:
                leaves.add(("fwht", leaf))
        xr = "xr_" in member

        def require_hot(patterns):
            for pattern in patterns:
                ensure(re.search(pattern, asm), f"Missing XR instruction {pattern} in {member}")

        if "wasm" in fmt:
            _check_no_wasm_relaxed_simd(asm, member)
            simd_hits = WASM_SIMD_MNEMONIC_RE.findall(asm)
            if "wasm_simd128" in member:
                wasm_simd_tus.add(raw_path)
                if xr:
                    require_hot([r"i16x8\.add_sat_s", r"i16x8\.min_s", r"i16x8\.sub",
                                 r"i8x16\.shuffle", r"i8x16\.popcnt"])
                ensure(simd_hits, f"Expected WASM SIMD128 instructions in {member}, found 0")
                if not is_bobcat_fec:
                    ensure(
                        any(m.startswith("i16x8.") for m in simd_hits),
                        f"Missing i16x8.* FWHT butterflies in {member}",
                    )
            else:
                ensure(
                    not simd_hits,
                    f"WASM SIMD128 leak in baseline TU {member}: {simd_hits[:5]}",
                )

        elif (
            "x86-64" in fmt
            or "x86_64" in fmt
            or "i386" in fmt
            or "elf64-x86-64" in fmt
            or "elf32-i386" in fmt
        ):
            ensure(not re.search(r"\bvpdp\w+", asm), f"Forbidden VNNI instruction in {member}")
            if xr and "avx" in member:
                reg = "%zmm" if "avx512" in member else "%ymm"
                require_hot([rf"\b{op}\b[^\n]*{reg}" for op in ("vpaddsw", "vpminsw", "vpsadbw")])
            if "avx512" not in member:
                ensure(
                    not re.search(
                        r"%zmm|%k[0-7]|^\s*[0-9a-f]+:\s+62\s+[0-9a-f]{2}\s", asm, re.M
                    ),
                    f"AVX-512 leak in {member}",
                )
            if "avx" not in member:
                ensure(
                    not re.search(r"^\s*[0-9a-f]+:\s+c[45]\s+[0-9a-f]{2}\s", asm, re.M),
                    f"VEX prefix in baseline {member}",
                )
                ensure(
                    not re.search(
                        r"%ymm|\bv(?:zeroupper|zeroall)\b|\bv[a-z0-9]+\s+[^\n]*%[xy]mm",
                        asm,
                    ),
                    f"AVX/VEX leak in baseline {member}",
                )
            elif "avx512" in member:
                if is_bobcat_fec:
                    ensure(
                        re.search(r"%zmm|%k[1-7]|^\s*[0-9a-f]+:\s+62\s+[0-9a-f]{2}\s", asm, re.M),
                        f"Missing AVX-512 EVEX instructions in {member}",
                    )
                    raw_zmm_stack = re.findall(
                        r"^[^\n]*%zmm\d+[^\n]*(?:-?(?:0x[0-9a-fA-F]+|\d+)?\(\s*%rsp\s*\)|-(?:0x[0-9a-fA-F]+|\d+)\(\s*%rbp\s*\))[^\n]*$|"
                        r"^[^\n]*(?:-?(?:0x[0-9a-fA-F]+|\d+)?\(\s*%rsp\s*\)|-(?:0x[0-9a-fA-F]+|\d+)\(\s*%rbp\s*\))[^\n]*%zmm\d+[^\n]*$",
                        asm,
                        re.M,
                    )
                    zmm_spills = [
                        ln
                        for ln in raw_zmm_stack
                        if not re.search(
                            r"\b(?:vpbroadcast[bwdq]|vbroadcast[isf](?:32x[24]|64x2)|vpmov[sz]x|vmovddup|vinsert|vextract)\b|\{1to\d+\}",
                            ln,
                        )
                    ]
                    ensure(not zmm_spills, f"ZMM stack spill in {member}:\n" + "\n".join(zmm_spills[:5]))
                else:
                    ensure(
                        re.search(r"vpaddw[^\n]*%zmm", asm)
                        and re.search(r"vpsubw[^\n]*%zmm", asm),
                        f"Missing AVX-512BW vpaddw/vpsubw in {member}",
                    )
                    spills = re.findall(
                        rf"^[^\n]*(?:%[xyz]mm\d+[^\n]*{stack_operand}|{stack_operand}[^\n]*%[xyz]mm\d+)[^\n]*$",
                        asm,
                        re.M,
                    )
                    ensure(not spills, f"ZMM stack spill in {member}:\n" + "\n".join(spills[:5]))
            else:
                if is_bobcat_fec:
                    ensure(re.search(r"%ymm", asm), f"Missing AVX2 YMM instructions in {member}")
                else:
                    ensure(
                        re.search(r"vpaddw[^\n]*%ymm", asm)
                        and re.search(r"vpsubw[^\n]*%ymm", asm),
                        f"Missing AVX2 vpaddw/vpsubw in {member}",
                    )
                    spills = re.findall(
                        rf"^[^\n]*(?:%[xy]mm\d+[^\n]*{stack_operand}|{stack_operand}[^\n]*%[xy]mm\d+)[^\n]*$",
                        asm,
                        re.M,
                    )
                    ensure(not spills, f"YMM stack spill in {member}:\n" + "\n".join(spills[:5]))

        elif "aarch64" in fmt or "arm64" in fmt:
            leaks = re.findall(
                r"^[^\n]*(?:\b(?:crc32c?[bhwx]|ldadd[a-z0-9]*|stadd[a-z0-9]*|swp[a-z0-9]*|cas[abhl]*|[us]dot|usdot|sudot|bfdot|smmla|ummla|fmmla|bfmmla|eor3|rax1|xar|bcax|aese|aesd|sha1[a-z0-9]*|sha256[a-z0-9]*|sha512[a-z0-9]*)\b|\bpmull2?(?:\.1q\b|\s+v\d+\.1q\b)|\bz(?:[0-9]|[12][0-9]|3[01])\.[bhsdq])[^\n]*$",
                asm,
                re.M,
            )
            ensure(
                not leaks,
                f"Non-ARMv8.0-A ISA leak in {member}:\n" + "\n".join(leaks[:5]),
            )
            hot_asm = asm
            if "data_vision." in member:
                functions = re.split(r"(?m)^(?=[0-9a-f]+ <)", asm)
                hot_asm = "\n".join(
                    f for f in functions if "::scanline(" in f.partition("\n")[0]
                )
                ensure(hot_asm, f"Missing AArch64 scanline sampler in {member}")
            if "neon" in member:
                if xr:
                    require_hot([r"\bsqadd\s+v\d+\.8h", r"\bsmin\s+v\d+\.8h",
                                 r"\bcnt\s+v\d+\.16b"])
                if not is_bobcat_fec:
                    ensure(
                        re.search(r"\badd\s+v\d+\.8h\b", asm)
                        and re.search(r"\bsub\s+v\d+\.8h\b", asm),
                        f"Missing NEON v.8h add/sub in {member}",
                    )
                else:
                    ensure(re.search(r"\bv\d+\.(?:16b|8h|4s)\b", asm), f"Missing NEON vector ops in {member}")
            if "neon" in member or "data_vision." in member:
                q_spills = re.findall(
                    r"^[^\n]*(?:\b(?:str|ldr|stp|ldp|stur|ldur|stnp|ldnp)\s+q\d+\b[^\n]*\[(?:sp|x29|fp)\b|\b(?:st|ld)[1-4]\b[^\n]*(?:16b|8h|4s|2d|1q)[^\n]*\[(?:sp|x29|fp)\b)[^\n]*$",
                    hot_asm,
                    re.M,
                )
                ensure(
                    not q_spills,
                    f"ARM64 Q-register stack spill in {member}:\n" + "\n".join(q_spills[:5]),
                )

        elif "arm" in fmt:
            if "neon" in member and not is_bobcat_fec:
                ensure(
                    re.search(r"\bvadd\.i16\s+q\d+", asm)
                    and re.search(r"\bvsub\.i16\s+q\d+", asm),
                    f"Missing ARMv7 NEON vadd.i16/vsub.i16 in {member}",
                )

    if "elf64-x86-64" in dis:
        ensure({("xr", "avx2"), ("xr", "avx512")} <= leaves, f"Missing x86 XR SIMD leaves in {label}")
    if "elf64-littleaarch64" in dis or "elf64-aarch64" in dis:
        ensure(("xr", "neon") in leaves, f"Missing NEON XR leaf in {label}")
    for family, leaf in leaves:
        peer = "xr" if family == "fwht" else "fwht"
        ensure((peer, leaf) in leaves, f"Missing {peer}_{leaf} leaf in {label}")
    if is_wasm and expect_wasm_simd128:
        ensure(("xr", "wasm_simd128") in leaves, f"Missing XR SIMD128 TU in {label}")
        has_core_simd = any(os.path.basename(p).startswith("fwht_wasm_simd128") for p in wasm_simd_tus)
        ensure(
            has_core_simd,
            f"Expected fwht_wasm_simd128 leaf TU in {label}, got {sorted(wasm_simd_tus)}",
        )


def audit_shared_library(so_path: Path, explicit_objects=None):
    expected_exports = EXPECTED_EXPORTS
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
    ensure(loads, f"No PT_LOAD segments in {so_path}")
    bad = [hex(a) for a in loads if a < min_align or (a & (min_align - 1)) != 0]
    ensure(
        not bad,
        f"{so_path} PT_LOAD alignments {[hex(a) for a in loads]} < required {hex(min_align)}",
    )

    dyn_syms = run_tool([READELF, "--dyn-syms", "-W", str(so_path)])
    exported = set()
    imported = set()
    versions = set()
    for line in dyn_syms.splitlines():
        parts = line.split()
        if len(parts) < 8 or not parts[0].endswith(":"):
            continue
        bind = parts[4]
        ndx = parts[6]
        raw_name = parts[7]
        sym = raw_name.split("@")[0]
        if not sym:
            continue
        if ndx == "UND":
            imported.add(sym)
        elif ndx == "ABS":
            ensure(not sym.startswith("BOBCAT_"), f"Leaked Bobcat version node {sym} in {so_path}")
            if sym.startswith("CARACAL_"):
                ensure(sym == "CARACAL_1.0", f"Unexpected version {sym} (only CARACAL_1.0 allowed)")
        elif bind in ("GLOBAL", "WEAK") and sym not in LINKER_MARKER_SYMS:
            ensure(not sym.startswith("bobcat_"), f"Leaked private Bobcat symbol {sym} in {so_path}")
            ensure(sym not in exported and bind == "GLOBAL", f"Duplicate or weak export {sym}")
            ensure(
                raw_name == sym + "@@CARACAL_1.0",
                f"Exported symbol missing default version @@CARACAL_1.0: {raw_name}",
            )
            versions.add("CARACAL_1.0")
            exported.add(sym)

    ensure(versions == {"CARACAL_1.0"}, f"Missing or extra symbol versions {versions} in {so_path}")
    ensure(
        exported == expected_exports,
        f"Exported dynamic symbols mismatch in {so_path}:\n"
        f"  got:      {sorted(exported)}\n"
        f"  expected: {sorted(expected_exports)}",
    )
    banned_imports = {
        s
        for s in imported
        if s
        in {
            "malloc",
            "calloc",
            "realloc",
            "aligned_alloc",
            "posix_memalign",
            "_Znwm",
            "_Znam",
            "_ZdlPv",
            "_ZdaPv",
        }
        or s.startswith("bobcat_")
        or s.startswith("__cxa_throw")
        or s.startswith("__cxa_allocate_exception")
        or s.startswith(("_Z", "__gxx", "_Unwind"))
    }
    ensure(not banned_imports, f"Forbidden dynamic imports in {so_path}: {sorted(banned_imports)}")

    objs = discover_objects(so_path, explicit_objects)
    ensure(objs, f"Could not find per-TU .o files to audit {so_path}")
    audit_object_units(objs, f"{so_path.name} object TUs")
    print(
        f"Verified shared library {so_path.name}: PT_LOAD={[hex(a) for a in loads]} (>= {hex(min_align)}), "
        f"exports={len(exported)}/{len(expected_exports)} (CARACAL_1.0, 0 leaked bobcat_* symbols)"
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


def parse_wasm_imports_exports(wasm_path: Path):
    raw = wasm_path.read_bytes()
    ensure(raw[:8] == b"\x00asm\x01\x00\x00\x00", f"Invalid WASM header in {wasm_path}")
    pos = 8
    imports = []
    func_exports = set()
    other_exports = {}
    while pos < len(raw):
        sec_id = raw[pos]
        pos += 1
        sec_len, pos = _read_uleb128(raw, pos)
        end = pos + sec_len
        if sec_id == 2:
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
                    raise RuntimeError(f"Unexpected non-func import {mod}.{fld} (kind={kind})")
                imports.append(f"{mod}.{fld}")
        elif sec_id == 7:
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
    objs = sorted(map(str, bdir.rglob("*.o")))
    audit_stack(wasm_path, objs)
    ensure(objs, f"No WASM object files found under {bdir}/CMakeFiles/")
    for op in objs:
        n_init = _wasm_linking_init_funcs(Path(op).read_bytes())
        ensure(n_init == 0, f"Forbidden WASM_INIT_FUNCS ({n_init}) in {op}")
    audit_object_units(
        objs, f"WASM object TUs ({bdir.name})", expect_wasm_simd128=expect_simd128
    )

    imports, func_exports, other_exports = parse_wasm_imports_exports(wasm_path)
    ensure(
        imports == [],
        f"Expected 0 host imports in freestanding {wasm_path.name}, got {imports}",
    )
    ensure(
        other_exports.get("memory") == 2,
        f"Expected exported linear memory (kind=2) in {wasm_path.name}, got {other_exports}",
    )
    allowed_extra = {"_initialize", "__wasm_call_ctors"}
    unexpected = func_exports - EXPECTED_WASM_FUNC_EXPORTS - allowed_extra
    missing = EXPECTED_WASM_FUNC_EXPORTS - func_exports
    ensure(
        not missing and not unexpected,
        f"WASM exports mismatch in {wasm_path.name}: missing={sorted(missing)}, unexpected={sorted(unexpected)}",
    )

    dis = objdump_disasm([str(wasm_path)], is_wasm=True)
    _check_no_wasm_relaxed_simd(dis, wasm_path.name)
    simd_hits = WASM_SIMD_MNEMONIC_RE.findall(dis)
    if expect_simd128:
        ensure(
            len(simd_hits) >= 200,
            f"Expected >= 200 WASM SIMD128 instructions in {wasm_path.name}, got {len(simd_hits)}",
        )
    else:
        ensure(
            len(simd_hits) == 0,
            f"Forbidden WASM SIMD128 instructions in scalar {wasm_path.name}: {simd_hits[:10]}",
        )
    print(
        f"PASS: WASM audit clean ({wasm_path.name}, {wasm_path.stat().st_size} B): "
        f"0 imports, {len(EXPECTED_WASM_FUNC_EXPORTS)} C99 exports, "
        f"TUs={len(objs)}, simd128_insns={len(simd_hits)}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("target", nargs="?", type=Path)
    ap.add_argument("--objects", nargs="*", default=None)
    ap.add_argument("--wasm-build-dir", type=Path)
    ap.add_argument("--wasm-module", type=Path)
    grp = ap.add_mutually_exclusive_group()
    grp.add_argument("--expect-simd128", action="store_true")
    grp.add_argument("--forbid-simd128", action="store_true")
    args = ap.parse_args()

    if args.target is not None:
        target = args.target
        ensure(target.is_file(), f"Target does not exist: {target}")
        audit_stack(target, args.objects)
        if target.name.endswith(".a"):
            audit_object_units([str(target)], target.name)
        elif ".so" in target.name:
            audit_shared_library(target, args.objects)
        else:
            raise ValueError(f"Unsupported artifact extension: {target}")
        print("Verified constructor, allocation, BSS, weak text, spill, and ISA isolation checks")
        return

    ensure(
        args.wasm_build_dir is not None
        and args.wasm_module is not None
        and (args.expect_simd128 or args.forbid_simd128),
        "Specify either <target> [--objects ...] or --wasm-build-dir/--wasm-module/--expect-simd128|--forbid-simd128",
    )
    audit_wasm_build(
        args.wasm_build_dir, args.wasm_module, expect_simd128=args.expect_simd128
    )


if __name__ == "__main__":
    main()
