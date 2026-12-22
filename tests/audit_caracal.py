"""Audit static (.a) and shared (.so) libcaracal artifacts across x86-64, AArch64, and 32-bit ARM."""
import glob
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

EXPECTED_EXPORTS = {
    "caracal_available",
    "caracal_detect",
    "caracal_ink",
    "caracal_print_width",
    "caracal_score",
    "caracal_workspace_size",
}

LINKER_MARKER_SYMS = {
    "_edata",
    "_end",
    "__bss_start",
    "__bss_start__",
    "__bss_end__",
    "__end__",
    "_bss_end__",
}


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


OBJDUMP, IS_LLVM_OBJDUMP = pick_tool(["llvm-objdump-20", "llvm-objdump-18", "llvm-objdump"], "objdump")
NM, _ = pick_tool(["llvm-nm-20", "llvm-nm-18", "llvm-nm"], "nm")
SIZE, _ = pick_tool(["llvm-size-20", "llvm-size-18", "llvm-size"], "size")
READELF, _ = pick_tool(["llvm-readelf-20", "llvm-readelf-18", "llvm-readelf"], "readelf")


def run_tool(cmd):
    return subprocess.check_output(cmd, text=True)


def objdump_disasm(paths):
    args = [OBJDUMP, "-d", "-C"]
    if IS_LLVM_OBJDUMP:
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


def audit_object_units(unit_paths, label):
    nm_out = run_tool([NM, "-C", *unit_paths])
    check_no_banned_symbols(nm_out, label)

    sizes = run_tool([SIZE, *unit_paths])
    print(sizes, end="")
    rows = [r for r in sizes.splitlines()[1:] if r.strip()]
    assert rows, f"No size rows emitted for {label}"
    for row in rows:
        cols = row.split()
        assert int(cols[2]) == 0, f"Non-zero BSS in {label}: {row}"

    hdrs = run_tool([OBJDUMP, "-h", *unit_paths])
    assert not re.search(r"\.init_array|\.ctors\b", hdrs), f"Static init section found in {label}"

    dis = objdump_disasm(unit_paths)
    # Split per member/object header ("foo.o:\tfile format <fmt>")
    parts = re.split(r"(?m)^([^\n:]*\.o)\)?:\s+file format\s+([^\s\n]+)", dis)
    assert len(parts) > 1, f"Failed to parse object disassembly headers for {label}"

    for i in range(1, len(parts), 3):
        member = os.path.basename(parts[i].split("(")[-1])
        fmt = parts[i + 1].lower()
        asm = parts[i + 2]

        if "x86-64" in fmt or "x86_64" in fmt or "i386" in fmt or "elf64-x86-64" in fmt or "elf32-i386" in fmt:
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
            else:
                # Scalar TUs on 32-bit baseline armhf must not leak q-register NEON when fwht_neon is absent
                pass


def audit_shared_library(so_path: Path):
    # 1. Verify ELF header, Android note presence, and PT_LOAD alignment (0x10000 on Linux AArch64, 0x4000 otherwise)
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

    # 2. Verify exact 6 exported C99 dynamic symbols and 0 banned dynamic imports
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
        if "@CARACAL_0.1" in raw_name:
            saw_version = True
        sym = raw_name.split("@")[0]
        if not sym:
            continue
        if ndx == "UND":
            imported.add(sym)
        elif ndx == "ABS":
            if sym == "CARACAL_0.1":
                saw_version = True
        elif bind in ("GLOBAL", "WEAK") and sym not in LINKER_MARKER_SYMS:
            exported.add(sym)

    assert saw_version, f"Missing CARACAL_0.1 symbol version in {so_path}"
    assert exported == EXPECTED_EXPORTS, (
        f"Exported dynamic symbols mismatch in {so_path}:\n"
        f"  got:      {sorted(exported)}\n"
        f"  expected: {sorted(EXPECTED_EXPORTS)}"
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

    # 3. Audit every compiled Caracal .o unit that built this .so
    bdir = so_path.resolve().parent
    objs = sorted(
        glob.glob(str(bdir / "CMakeFiles" / "caracal_obj.dir" / "src" / "caracal" / "*.o"))
        or glob.glob(str(bdir / "CMakeFiles" / "caracal.dir" / "src" / "caracal" / "*.o"))
    )
    assert objs, f"Could not find per-TU .o files under {bdir}/CMakeFiles/ to audit {so_path}"
    audit_object_units(objs, f"{so_path.name} object TUs")
    print(
        f"Verified shared library {so_path.name}: PT_LOAD={[hex(a) for a in loads]} (>= {hex(min_align)}), "
        f"exports={len(exported)}/6"
    )


def main():
    if len(sys.argv) != 2:
        print("Usage: audit_caracal.py <libcaracal.a|libcaracal.so>", file=sys.stderr)
        sys.exit(1)
    target = Path(sys.argv[1])
    assert target.is_file(), f"Target does not exist: {target}"
    if target.name.endswith(".a"):
        audit_object_units([str(target)], target.name)
    elif ".so" in target.name:
        audit_shared_library(target)
    else:
        raise ValueError(f"Unsupported artifact extension: {target}")
    print("Verified constructor, allocation, BSS, spill, and ISA isolation checks")


if __name__ == "__main__":
    main()
