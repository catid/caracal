"""Self-contained C++20 per-TU ISA-isolated setuptools build for purrfec-caracal (ABI 1)."""
from __future__ import annotations

import os
import platform
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext
from setuptools.command.sdist import sdist as _sdist

HERE = Path(__file__).resolve().parent

BASE_SOURCES = [
    "src/caracal_sc2.cpp",
    "src/caracal/position.cpp",
    "src/caracal/calibrate.cpp",
    "src/caracal/api.cpp",
    "src/caracal/render.cpp",
    "src/caracal/code.cpp",
    "src/caracal/detect.cpp",
    "src/caracal/blur.cpp",
    "src/caracal/mesh.cpp",
    "src/caracal/pose.cpp",
    "src/caracal/fwht_scalar.cpp",
    "src/caracal_xr/xr_api.cpp",
    "src/caracal_xr/layout.cpp",
    "src/caracal_xr/check.cpp",
    "src/caracal_xr/print.cpp",
    "src/caracal_xr/decode.cpp",
    "src/caracal_xr/osd.cpp",
    "src/caracal_xr/xr_scalar.cpp",
    "src/caracal_xr/photometry.cpp",
    "src/caracal_xr/edges.cpp",
    "src/caracal_xr/lattice.cpp",
    "src/caracal_xr/acquire.cpp",
    "src/caracal_xr/refine.cpp",
]

AVX2_SOURCES = [
    "src/caracal/fwht_avx2.cpp",
    "src/caracal_xr/xr_avx2.cpp",
]

AVX512_SOURCES = [
    "src/caracal/fwht_avx512.cpp",
    "src/caracal_xr/xr_avx512.cpp",
]

NEON_SOURCES = [
    "src/caracal/fwht_neon.cpp",
    "src/caracal_xr/xr_neon.cpp",
]


def _is_complete_csrc(root: Path) -> bool:
    return (
        (root / "include" / "caracal" / "caracal.h").is_file()
        and (root / "src" / "caracal.map").is_file()
        and all((root / rel).is_file() for rel in BASE_SOURCES)
    )


def find_caracal_root() -> Path:
    if env_dir := os.environ.get("CARACAL_SRC_DIR"):
        p = Path(env_dir).resolve()
        if _is_complete_csrc(p):
            return p
        raise RuntimeError(f"CARACAL_SRC_DIR={p} is missing include/caracal/caracal.h or src/caracal/")
    for cand in (HERE / "_csrc", HERE.parent.parent, HERE.parent, HERE):
        if _is_complete_csrc(cand):
            return cand
    raise RuntimeError(
        "Could not locate Caracal C++20 sources (neither _csrc/ nor repository root found)."
    )


def _compiles_snippet(cxx_cmd: list[str], flags: list[str], code: str) -> bool:
    res = subprocess.run(
        [*cxx_cmd, "-std=c++20", "-x", "c++", "-c", *flags, "-", "-o", os.devnull],
        input=code,
        text=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return res.returncode == 0


def _detect_target_arch_and_bits(cxx_cmd: list[str]) -> tuple[str, int, bool]:
    arch = platform.machine().lower()
    try:
        res = subprocess.run([*cxx_cmd, "-dumpmachine"], text=True, capture_output=True, check=False)
        if res.returncode == 0 and res.stdout.strip():
            triple = res.stdout.strip().lower()
            cpu = triple.split("-", 1)[0]
            if cpu in ("aarch64", "arm64") or triple.startswith(("aarch64-", "arm64-")):
                arch = "aarch64"
            elif cpu in ("x86_64", "amd64"):
                arch = "x86_64"
            elif cpu in ("i386", "i486", "i586", "i686", "x86"):
                arch = "x86"
            else:
                arch = cpu
    except OSError:
        pass

    is_64 = _compiles_snippet(cxx_cmd, [], 'static_assert(sizeof(void*) == 8, "not 64"); int x;\n')
    ver_res = subprocess.run([*cxx_cmd, "--version"], text=True, capture_output=True, check=False)
    ver_low = (ver_res.stdout + ver_res.stderr).lower()
    is_gnu = ("g++" in ver_low or "gcc" in ver_low or "free software foundation" in ver_low) and ("clang" not in ver_low)
    return arch, (64 if is_64 else 32), is_gnu


class CaracalBuildExt(build_ext):
    def build_extension(self, ext: Extension) -> None:
        if ext.name != "caracal._libcaracal":
            super().build_extension(ext)
            return

        src_root = find_caracal_root()
        out_path = Path(self.get_ext_fullpath(ext.name)).resolve()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        obj_dir = Path(self.build_temp).resolve() / "caracal_objs"
        if obj_dir.exists():
            shutil.rmtree(obj_dir)
        obj_dir.mkdir(parents=True, exist_ok=True)

        if os.name == "nt" and getattr(self.compiler, "compiler_type", "") == "msvc":
            if hasattr(self.compiler, "initialized") and not self.compiler.initialized:
                self.compiler.initialize()
            cl_exe = getattr(self.compiler, "cc", None) or "cl.exe"
            common_cl = [
                "/nologo", "/std:c++20", "/O2", "/DNDEBUG", "/MD",
                "/GR-", "/EHs-c-", "/GL-", "/Zc:__cplusplus", "/constexpr:steps10000000",
                "/DCARACAL_SHARED", "/DCARACAL_BUILD",
                f"/I{src_root / 'include'}",
            ]
            objs = []
            for rel in BASE_SOURCES:
                src = src_root / rel
                obj = obj_dir / (rel.replace("/", "_") + ".obj")
                subprocess.run([cl_exe, *common_cl, "/c", str(src), f"/Fo{obj}"], check=True)
                objs.append(str(obj))
            subprocess.run([cl_exe, "/nologo", "/LD", *objs, f"/Fe{out_path}"], check=True)
            return

        cxx_raw = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++") or "c++"
        cxx_cmd = shlex.split(cxx_raw) if cxx_raw.strip() else ["c++"]
        arch, ptr_bits, is_gnu = _detect_target_arch_and_bits(cxx_cmd)

        common_flags = [
            "-std=c++20",
            "-O3",
            "-DNDEBUG",
            "-Wall",
            "-Wextra",
            "-Wpedantic",
            "-fno-exceptions",
            "-fno-rtti",
            "-fno-lto",
            "-fno-math-errno",
            "-fvisibility=hidden",
            "-fvisibility-inlines-hidden",
            "-DCARACAL_SHARED",
            "-DCARACAL_BUILD",
            f"-I{src_root / 'include'}",
        ]
        if os.name != "nt":
            common_flags.append("-fPIC")

        compile_jobs: list[tuple[list[str], Path]] = []
        base_isa_flags: list[str] = []
        simd_groups: list[tuple[list[str], list[str]]] = []

        if arch in ("x86_64", "amd64", "x86"):
            base_isa_flags = ["-mno-avx", "-mno-avx2", "-mno-avx512f"]
            slp_no_vec = ["-fno-tree-slp-vectorize"] if is_gnu else []
            avx2_flags = ["-mavx2", "-mno-avx512f", *slp_no_vec]
            if _compiles_snippet(cxx_cmd, avx2_flags, "int x;\n"):
                simd_groups.append((AVX2_SOURCES, avx2_flags))
            if arch in ("x86_64", "amd64") and ptr_bits == 64:
                avx512_flags = ["-mavx512f", "-mavx512bw", "-mavx512vl", *slp_no_vec]
                if _compiles_snippet(cxx_cmd, avx512_flags, "int x;\n"):
                    simd_groups.append((AVX512_SOURCES, avx512_flags))
        elif arch in ("aarch64", "arm64"):
            if _compiles_snippet(cxx_cmd, ["-march=armv8-a"], "int x;\n"):
                base_isa_flags = ["-march=armv8-a"]
            simd_groups.append((NEON_SOURCES, list(base_isa_flags)))

        for rel in BASE_SOURCES:
            src = src_root / rel
            obj = obj_dir / (rel.replace("/", "_") + ".o")
            fp = ["-ffp-contract=off"] if rel.startswith("src/caracal_xr/") else []
            compile_jobs.append(([*cxx_cmd, *common_flags, *base_isa_flags, *fp, "-c", str(src), "-o", str(obj)], obj))

        for rel_list, leaf_flags in simd_groups:
            for rel in rel_list:
                src = src_root / rel
                if src.is_file():
                    obj = obj_dir / (rel.replace("/", "_") + ".o")
                    compile_jobs.append(([*cxx_cmd, *common_flags, *leaf_flags, "-c", str(src), "-o", str(obj)], obj))

        try:
            avail_cpus = len(os.sched_getaffinity(0))
        except (AttributeError, OSError):
            avail_cpus = os.cpu_count() or 1
        max_workers = min(16, max(1, avail_cpus), max(1, len(compile_jobs)))

        def _compile_one(job: tuple[list[str], Path]) -> str:
            cmd, obj = job
            subprocess.run(cmd, check=True)
            return str(obj)

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            objs = list(pool.map(_compile_one, compile_jobs))

        link_cmd = [*cxx_cmd, "-shared", "-fno-lto", "-fvisibility=hidden", *objs, "-o", str(out_path)]
        if sys.platform.startswith("linux"):
            page_sz = 65536 if arch in ("aarch64", "arm64") else 16384
            link_cmd.extend([
                f"-Wl,--version-script={src_root / 'src' / 'caracal.map'}",
                f"-Wl,-z,max-page-size={page_sz}",
                "-lm",
            ])
        elif sys.platform == "darwin":
            link_cmd.append(f"-Wl,-exported_symbols_list,{src_root / 'src' / 'caracal.exports'}")
        elif os.name != "nt":
            link_cmd.append("-lm")
        subprocess.run(link_cmd, check=True)


def _stage_caracal_csrc(src_root: Path, stage_dir: Path) -> None:
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)
    ignore = shutil.ignore_patterns(
        "*.o", "*.obj", "*.a", "*.so", "*.dylib", "*.dll", "*.pyd", "*.su", "*.pyc", "__pycache__"
    )
    shutil.copytree(src_root / "include" / "caracal", stage_dir / "include" / "caracal", ignore=ignore)
    shutil.copytree(src_root / "src", stage_dir / "src", ignore=ignore)
    if not _is_complete_csrc(stage_dir):
        raise RuntimeError(f"Staged Caracal _csrc directory {stage_dir} is incomplete")


class CaracalSdist(_sdist):
    def run(self) -> None:
        stage_dir = HERE / "_csrc"
        created = False
        if not _is_complete_csrc(stage_dir):
            root = find_caracal_root()
            if root != stage_dir:
                _stage_caracal_csrc(root, stage_dir)
                created = True
        try:
            super().run()
        finally:
            if created and stage_dir.exists():
                shutil.rmtree(stage_dir, ignore_errors=True)


setup(
    ext_modules=[Extension("caracal._libcaracal", sources=[])],
    cmdclass={"build_ext": CaracalBuildExt, "sdist": CaracalSdist},
)
