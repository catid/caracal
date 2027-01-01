use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const BASE_TUS: &[&str] = &[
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
    "src/caracal_xr/xr_scalar.cpp",
    "src/caracal_xr/photometry.cpp",
    "src/caracal_xr/edges.cpp",
    "src/caracal_xr/lattice.cpp",
    "src/caracal_xr/acquire.cpp",
    "src/caracal_xr/refine.cpp",
    "src/caracal_data/data_api.cpp",
    "src/caracal_data/data_print.cpp",
    "src/caracal_data/data_vision.cpp",
];

const X86_AVX2_TUS: &[&str] = &[
    "src/caracal/fwht_avx2.cpp",
    "src/caracal_xr/xr_avx2.cpp",
];

const X86_AVX512_TUS: &[&str] = &[
    "src/caracal/fwht_avx512.cpp",
    "src/caracal_xr/xr_avx512.cpp",
];

const ARM_NEON_TUS: &[&str] = &[
    "src/caracal/fwht_neon.cpp",
    "src/caracal_xr/xr_neon.cpp",
];

const WASM_SIMD128_TUS: &[&str] = &[
    "src/caracal/fwht_wasm_simd128.cpp",
    "src/caracal_xr/xr_wasm_simd128.cpp",
];

fn needs_fp_contract_off(rel: &str) -> bool {
    matches!(
        rel,
        "src/caracal_xr/xr_api.cpp"
            | "src/caracal_xr/photometry.cpp"
            | "src/caracal_xr/edges.cpp"
            | "src/caracal_xr/lattice.cpp"
            | "src/caracal_xr/acquire.cpp"
            | "src/caracal_xr/refine.cpp"
            | "src/caracal_data/data_api.cpp"
            | "src/caracal_data/data_vision.cpp"
    )
}

fn emit_rerun_recursive(dir: &Path) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let p = entry.path();
        if p.is_dir() {
            emit_rerun_recursive(&p);
        } else if let Some(ext) = p.extension().and_then(|e| e.to_str()) {
            if matches!(ext, "h" | "hpp" | "c" | "cpp" | "inl") {
                println!("cargo:rerun-if-changed={}", p.display());
            }
        }
    }
}

fn resolve_source_root(manifest_dir: &Path) -> PathBuf {
    if let Ok(explicit) = env::var("CARACAL_SRC_DIR") {
        let p = PathBuf::from(explicit);
        if p.join("include/caracal/caracal.h").is_file() {
            return p.canonicalize().unwrap_or(p);
        }
    }
    let staged = manifest_dir.join("_csrc");
    if staged.join("include/caracal/caracal.h").is_file() {
        return staged.canonicalize().unwrap_or(staged);
    }
    if manifest_dir.parent().and_then(|p| p.file_name()) == Some(std::ffi::OsStr::new("package")) {
        panic!(
            "Bundled _csrc not found under {} during cargo package/publish verification. Run bindings/rust/stage_csrc.sh first.",
            manifest_dir.display()
        );
    }
    manifest_dir
        .join("../../..")
        .canonicalize()
        .expect("locate caracal source root (set CARACAL_SRC_DIR or run bindings/rust/stage_csrc.sh)")
}

fn is_bobcat_root(p: &Path) -> bool {
    p.join("include/bobcat/bobcat.h").is_file() && p.join("src/fec/api.cpp").is_file()
        && p.join("src/fec/detail/fec_unified.inl").is_file()
}

fn resolve_bobcat_root(manifest_dir: &Path, repo_root: &Path, out_dir: &Path) -> PathBuf {
    if let Ok(explicit) = env::var("CARACAL_BOBCAT_DIR") {
        if !explicit.trim().is_empty() {
            let p = PathBuf::from(explicit);
            if is_bobcat_root(&p) {
                return p.canonicalize().unwrap_or(p);
            }
            panic!("CARACAL_BOBCAT_DIR={} must point to the unified Bobcat 1.0 source tree", p.display());
        }
    }
    let mut cands = vec![
        repo_root.join("_bobcat"),
        manifest_dir.join("_csrc/_bobcat"),
        repo_root.join("build/_deps/bobcat-src"),
    ];
    if let Some(parent) = repo_root.parent() {
        cands.push(parent.join("bobcat"));
    }
    for cand in cands {
        if is_bobcat_root(&cand) {
            return cand.canonicalize().unwrap_or(cand);
        }
    }
    let revision = "af0def745952f8d78749e7dffb184d1efdc423eb";
    let cloned = out_dir.join(format!("bobcat_{revision}"));
    if !is_bobcat_root(&cloned) {
        fs::create_dir_all(&cloned).expect("create Bobcat source directory");
        for args in [
            &["init", "-q"][..],
            &["fetch", "--depth", "1", "https://github.com/catid/bobcat.git", revision],
            &["checkout", "--detach", "FETCH_HEAD"],
        ] {
            let st = Command::new("git").current_dir(&cloned).args(args).status()
                .expect("run Git for Bobcat 1.0");
            assert!(st.success(), "Bobcat 1.0 checkout failed (set CARACAL_BOBCAT_DIR for offline builds)");
        }
    }
    cloned.canonicalize().unwrap_or(cloned)
}

fn tool_exists(prog: &str) -> bool {
    Command::new(prog).arg("--version").output().is_ok()
}

fn resolve_cxx(target: &str, host: &str, target_env: &str) -> (String, Option<String>) {
    let target_u = target.replace('-', "_");
    for key in [
        format!("CXX_{target_u}"),
        format!("CXX_{target}"),
        "TARGET_CXX".to_string(),
    ] {
        println!("cargo:rerun-if-env-changed={key}");
        if let Ok(val) = env::var(&key) {
            if !val.trim().is_empty() {
                return (val, None);
            }
        }
    }
    if target == host {
        if let Ok(val) = env::var("CXX") {
            if !val.trim().is_empty() {
                return (val, None);
            }
        }
        if target_env == "msvc" {
            return ("cl.exe".to_string(), None);
        }
        return ("c++".to_string(), None);
    }
    let gnu_cross = format!("{target}-g++");
    if tool_exists(&gnu_cross) {
        return (gnu_cross, None);
    }
    if let Ok(val) = env::var("CXX") {
        if !val.trim().is_empty() {
            let needs_target = val.contains("clang");
            return (val, needs_target.then(|| format!("--target={target}")));
        }
    }
    if tool_exists("clang++") {
        return ("clang++".to_string(), Some(format!("--target={target}")));
    }
    ("c++".to_string(), None)
}

fn detect_is_gcc(cxx: &str) -> bool {
    if let Ok(out) = Command::new(cxx).arg("--version").output() {
        let s = String::from_utf8_lossy(&out.stdout).to_ascii_lowercase();
        return !s.contains("clang") && (s.contains("g++") || s.contains("gcc") || s.contains("free software foundation"));
    }
    false
}

fn resolve_ar(target: &str, host: &str, target_env: &str) -> String {
    let target_u = target.replace('-', "_");
    for key in [
        format!("AR_{target_u}"),
        format!("AR_{target}"),
        "TARGET_AR".to_string(),
    ] {
        println!("cargo:rerun-if-env-changed={key}");
        if let Ok(val) = env::var(&key) {
            if !val.trim().is_empty() {
                return val;
            }
        }
    }
    if target_env == "msvc" {
        return "lib.exe".to_string();
    }
    if target != host {
        let gnu_ar = format!("{target}-ar");
        if tool_exists(&gnu_ar) {
            return gnu_ar;
        }
        if tool_exists("llvm-ar") {
            return "llvm-ar".to_string();
        }
    }
    env::var("AR").ok().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| "ar".to_string())
}

struct CompileJob {
    src: PathBuf,
    obj: PathBuf,
    flags: Vec<String>,
    force_cxx: bool,
}

fn compile_job(
    cxx: &str,
    target_flag: Option<&str>,
    is_msvc: bool,
    inc_dirs: &[PathBuf],
    job: &CompileJob,
) {
    let mut cmd = Command::new(cxx);
    if let Some(tf) = target_flag {
        cmd.arg(tf);
    }
    if is_msvc {
        cmd.args([
            "/nologo",
            "/std:c++20",
            "/O2",
            "/DNDEBUG",
            "/GR-",
            "/EHs-c-",
            "/GL-",
            "/Zc:__cplusplus",
            "/constexpr:steps10000000",
            "/DBOBCAT_STATIC",
        ]);
        for f in &job.flags {
            cmd.arg(f);
        }
        for inc in inc_dirs {
            cmd.arg(format!("/I{}", inc.display()));
        }
        if job.force_cxx {
            cmd.arg("/TP");
        }
        cmd.arg("/c").arg(&job.src);
        cmd.arg(format!("/Fo{}", job.obj.display()));
    } else {
        cmd.args([
            "-std=c++20",
            "-O3",
            "-DNDEBUG",
            "-fvisibility=hidden",
            "-fvisibility-inlines-hidden",
            "-fno-exceptions",
            "-fno-rtti",
            "-fno-lto",
            "-fno-math-errno",
            "-DBOBCAT_STATIC",
        ]);
        for f in &job.flags {
            cmd.arg(f);
        }
        for inc in inc_dirs {
            cmd.arg(format!("-I{}", inc.display()));
        }
        if job.force_cxx {
            cmd.args(["-x", "c++"]);
        }
        cmd.arg("-c").arg(&job.src).arg("-o").arg(&job.obj);
    }
    let status = cmd
        .status()
        .unwrap_or_else(|e| panic!("failed to spawn {cxx} for {}: {e}", job.src.display()));
    if !status.success() {
        panic!("C++ compilation failed for {}", job.src.display());
    }
}

fn main() {
    println!("cargo:rerun-if-env-changed=CARACAL_LIB_DIR");
    println!("cargo:rerun-if-env-changed=CARACAL_SRC_DIR");
    println!("cargo:rerun-if-env-changed=CARACAL_BOBCAT_DIR");
    println!("cargo:rerun-if-env-changed=CXX");
    println!("cargo:rerun-if-env-changed=AR");

    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let target = env::var("TARGET").unwrap_or_default();
    let host = env::var("HOST").unwrap_or_default();
    let target_arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    let target_os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    let target_features = env::var("CARGO_CFG_TARGET_FEATURE").unwrap_or_default();

    if let Ok(dir) = env::var("CARACAL_LIB_DIR") {
        if !dir.trim().is_empty() {
            println!("cargo:rustc-link-search=native={dir}");
            println!("cargo:rustc-link-lib=caracal");
            return;
        }
    }

    let repo_root = resolve_source_root(&manifest_dir);
    let bobcat_root = resolve_bobcat_root(&manifest_dir, &repo_root, &out_dir);
    let inc_dirs = vec![repo_root.join("include"), bobcat_root.join("include")];
    emit_rerun_recursive(&repo_root.join("include"));
    emit_rerun_recursive(&repo_root.join("src"));
    emit_rerun_recursive(&bobcat_root.join("include"));
    emit_rerun_recursive(&bobcat_root.join("src/fec"));

    let (cxx, target_flag) = resolve_cxx(&target, &host, &target_env);
    let is_msvc = target_env == "msvc" && !cxx.to_ascii_lowercase().contains("clang++");
    let is_gcc = !is_msvc && detect_is_gcc(&cxx);
    let is_apple = matches!(target_os.as_str(), "macos" | "ios" | "tvos" | "watchos" | "visionos");
    let ar = resolve_ar(&target, &host, &target_env);

    let obj_dir = out_dir.join("caracal_objs");
    fs::create_dir_all(&obj_dir).expect("mkdir caracal_objs");

    let is_wasm = target_arch.starts_with("wasm");
    let has_wasm_simd128 = is_wasm && target_features.split(',').any(|f| f.trim() == "simd128");
    let has_arm_neon = target_arch == "aarch64";
    let need_pic = !is_msvc && !is_wasm && target_os != "windows";

    let mut base_flags: Vec<String> = Vec::new();
    if need_pic {
        base_flags.push("-fPIC".to_string());
    }
    if !is_msvc {
        if target_arch == "x86_64" || target_arch == "x86" {
            base_flags.extend(["-mno-avx", "-mno-avx2", "-mno-avx512f"].into_iter().map(str::to_string));
        } else if target_arch == "aarch64" {
            base_flags.push("-march=armv8-a".to_string());
        } else if has_wasm_simd128 {
            base_flags.push("-mno-simd128".to_string());
            base_flags.push("-DCARACAL_WASM_SIMD128_ENABLED=1".to_string());
        }
    }

    let ext = if is_msvc { "obj" } else { "o" };
    let mut jobs: Vec<CompileJob> = Vec::new();
    for &rel in BASE_TUS {
        let src = repo_root.join(rel);
        assert!(src.is_file(), "missing Caracal source file {}", src.display());
        let obj_name = format!("{}.{}", rel.replace('/', "_").trim_end_matches(".cpp"), ext);
        let mut flags = base_flags.clone();
        if !is_msvc && needs_fp_contract_off(rel) {
            flags.push("-ffp-contract=off".to_string());
        }
        jobs.push(CompileJob {
            src,
            obj: obj_dir.join(obj_name),
            flags,
            force_cxx: false,
        });
    }

    let mut add_caracal_simd = |rel: &str, extra: &[&str]| {
        let src = repo_root.join(rel);
        assert!(src.is_file(), "missing Caracal source file {}", src.display());
        let obj_name = format!("{}.{}", rel.replace('/', "_").trim_end_matches(".cpp"), ext);
        let mut flags: Vec<String> = Vec::new();
        if need_pic {
            flags.push("-fPIC".to_string());
        }
        for &f in extra {
            flags.push(f.to_string());
        }
        jobs.push(CompileJob {
            src,
            obj: obj_dir.join(obj_name),
            flags,
            force_cxx: false,
        });
    };

    if !is_msvc && (target_arch == "x86_64" || target_arch == "x86") {
        let mut avx2_flags = vec!["-mavx2", "-mno-avx512f"];
        if is_gcc {
            avx2_flags.push("-fno-tree-slp-vectorize");
        }
        for &rel in X86_AVX2_TUS {
            add_caracal_simd(rel, &avx2_flags);
        }
        if target_arch == "x86_64" {
            let mut avx512_flags = vec!["-mavx512f", "-mavx512bw", "-mavx512vl"];
            if is_gcc {
                avx512_flags.push("-fno-tree-slp-vectorize");
            }
            for &rel in X86_AVX512_TUS {
                add_caracal_simd(rel, &avx512_flags);
            }
        }
    } else if has_arm_neon {
        let neon_flags: &[&str] = if !is_msvc && target_arch == "aarch64" {
            &["-march=armv8-a"]
        } else {
            &[]
        };
        for &rel in ARM_NEON_TUS {
            add_caracal_simd(rel, neon_flags);
        }
    } else if has_wasm_simd128 {
        for &rel in WASM_SIMD128_TUS {
            add_caracal_simd(rel, &["-msimd128", "-mno-relaxed-simd", "-DCARACAL_WASM_SIMD128_ENABLED=1"]);
        }
    }

    // Privately embedded Bobcat 1.0 FEC object TUs
    let bc_inc_flag = if is_msvc {
        format!("/I{}", bobcat_root.join("src/fec").display())
    } else {
        format!("-I{}", bobcat_root.join("src/fec").display())
    };
    let mut bc_common: Vec<String> = Vec::new();
    if need_pic {
        bc_common.push("-fPIC".to_string());
    }
    if is_msvc {
        bc_common.push("/UNDEBUG".to_string());
        bc_common.push("/DBOBCAT_BUILDING".to_string());
        bc_common.push("/DBOBCAT_ENABLE_REGIME_SHORT=0".to_string());
        bc_common.push("/DBOBCAT_ENABLE_REGIME_TBCC=1".to_string());
        bc_common.push("/DBOBCAT_ENABLE_REGIME_LDPC=1".to_string());
    } else {
        bc_common.extend(["-UNDEBUG", "-fno-strict-aliasing", "-fno-tree-vectorize",
                          "-fno-tree-slp-vectorize"].into_iter().map(str::to_string));
        bc_common.push("-DBOBCAT_BUILDING".to_string());
        bc_common.push("-DBOBCAT_ENABLE_REGIME_SHORT=0".to_string());
        bc_common.push("-DBOBCAT_ENABLE_REGIME_TBCC=1".to_string());
        bc_common.push("-DBOBCAT_ENABLE_REGIME_LDPC=1".to_string());
        bc_common.push("-DBOBCAT_HAS_TU_TARGET_FLAGS=1".to_string());
        if is_wasm {
            bc_common.push("-DBOBCAT_HAS_WASM32=1".to_string());
            bc_common.push("-DBOBCAT_HAS_FEC_SCALAR=1".to_string());
        }
    }
    bc_common.push(bc_inc_flag);

    let mut bc_dispatch_defs: Vec<&str> = Vec::new();
    let mut bc_base_isa: Vec<&str> = Vec::new();
    let mut bc_simd_tus: Vec<(&str, Vec<&str>, bool)> = Vec::new();

    if !is_msvc && target_arch == "x86_64" {
        let tail = [
            "-mno-aes", "-mno-pclmul", "-mno-vaes", "-mno-vpclmulqdq",
            "-mno-bmi", "-mno-bmi2", "-mno-lzcnt", "-mno-popcnt", "-mno-movbe", "-mno-adx",
        ];
        bc_base_isa.extend([
            "-march=x86-64",
            "-mno-mmx", "-mno-sse", "-mno-sse2", "-mno-ssse3", "-mno-sse4.1", "-mno-sse4.2",
            "-mno-avx", "-mno-avx2", "-mno-avx512f", "-mno-gfni", "-mno-fma", "-mno-f16c",
        ]);
        bc_base_isa.extend(tail);
        bc_dispatch_defs.extend([
            "-DBOBCAT_HAS_FEC_SSSE3=1",
            "-DBOBCAT_HAS_FEC_AVX2=1",
            "-DBOBCAT_HAS_FEC_AVX512=1",
        ]);
        let mut f_ssse3 = vec![
            "-march=x86-64", "-mssse3", "-mno-sse4.1", "-mno-sse4.2",
            "-mno-avx", "-mno-avx2", "-mno-avx512f", "-mno-gfni",
        ];
        f_ssse3.extend(tail);
        bc_simd_tus.push(("src/fec/bobcat_fec_ssse3.cpp", f_ssse3, false));

        let mut f_avx2 = vec![
            "-march=x86-64", "-mavx2", "-mno-avx512f", "-mno-gfni", "-mno-fma", "-mno-f16c",
        ];
        f_avx2.extend(tail);
        bc_simd_tus.push(("src/fec/bobcat_fec_avx2.cpp", f_avx2, false));

        let mut f_avx512 = vec![
            "-march=x86-64", "-mavx512f", "-mavx512bw", "-mavx512vl",
            "-mprefer-vector-width=256", "-mno-avx512dq", "-mno-gfni",
        ];
        // Match Bobcat's GCC store width to avoid ZMM stack stores.
        if is_gcc && Command::new(&cxx).arg("-dumpversion").output().ok()
            .and_then(|out| String::from_utf8(out.stdout).ok())
            .and_then(|s| s.trim().split('.').next()?.parse::<u32>().ok())
            .is_some_and(|major| major >= 12)
        {
            f_avx512.push("-mstore-max=256");
        }
        f_avx512.extend(tail);
        bc_simd_tus.push(("src/fec/bobcat_fec_avx512.cpp", f_avx512, false));
    } else if !is_msvc && target_arch == "aarch64" {
        let arm_prefix = if is_apple { "-mcpu=generic" } else { "-mno-outline-atomics" };
        bc_base_isa.extend([arm_prefix, "-march=armv8-a+nosimd+nocrypto", "-mgeneral-regs-only"]);
        bc_dispatch_defs.push("-DBOBCAT_HAS_FEC_NEON_V80=1");
        bc_simd_tus.push((
            "src/fec/bobcat_fec_neon_v80.cpp",
            vec![arm_prefix, "-march=armv8-a+simd+nocrypto"],
            false,
        ));
    } else if !is_msvc && is_wasm {
        bc_base_isa.extend(["-mno-simd128", "-mno-relaxed-simd"]);
        if has_wasm_simd128 {
            bc_dispatch_defs.push("-DBOBCAT_HAS_FEC_WASM_SIMD128=1");
            bc_simd_tus.push((
                "src/fec/bobcat_fec_wasm_simd128.inl",
                vec!["-msimd128", "-mno-relaxed-simd"],
                true,
            ));
        }
    }

    for rel in ["src/fec/api.cpp", "src/fec/bobcat_fec_scalar.cpp"] {
        let src = bobcat_root.join(rel);
        assert!(src.is_file(), "missing Bobcat source file {}", src.display());
        let obj_name = format!("bobcat_{}.{}", rel.replace('/', "_").trim_end_matches(".cpp"), ext);
        let mut flags = bc_common.clone();
        for &d in &bc_dispatch_defs {
            flags.push(d.to_string());
        }
        for &f in &bc_base_isa {
            flags.push(f.to_string());
        }
        jobs.push(CompileJob {
            src,
            obj: obj_dir.join(obj_name),
            flags,
            force_cxx: false,
        });
    }
    for (rel, leaf_flags, force_cxx) in bc_simd_tus {
        let src = bobcat_root.join(rel);
        assert!(src.is_file(), "missing Bobcat SIMD source file {}", src.display());
        let stem = rel
            .replace('/', "_")
            .trim_end_matches(".cpp")
            .trim_end_matches(".inl")
            .to_string();
        let obj_name = format!("bobcat_{stem}.{ext}");
        let mut flags = bc_common.clone();
        for &d in &bc_dispatch_defs {
            flags.push(d.to_string());
        }
        if is_gcc && target_arch == "x86_64" {
            flags.push("-DBOBCAT_FEC_GCC_X86_RELEASE=1".to_string());
        } else if is_gcc && target_arch == "aarch64" {
            flags.extend((8..=15).map(|i| format!("-ffixed-v{i}")));
        }
        for f in leaf_flags {
            flags.push(f.to_string());
        }
        jobs.push(CompileJob {
            src,
            obj: obj_dir.join(obj_name),
            flags,
            force_cxx,
        });
    }

    let max_threads = env::var("NUM_JOBS")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
        .filter(|&n| n > 0)
        .unwrap_or_else(|| {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(4)
        })
        .min(jobs.len().max(1));

    let next_idx = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|s| {
        for _ in 0..max_threads {
            s.spawn(|| loop {
                let idx = next_idx.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if idx >= jobs.len() {
                    break;
                }
                compile_job(&cxx, target_flag.as_deref(), is_msvc, &inc_dirs, &jobs[idx]);
            });
        }
    });

    if is_msvc {
        let archive = out_dir.join("caracal.lib");
        let _ = fs::remove_file(&archive);
        let mut cmd = Command::new(&ar);
        cmd.arg("/NOLOGO").arg(format!("/OUT:{}", archive.display()));
        for j in &jobs {
            cmd.arg(&j.obj);
        }
        let st = cmd.status().unwrap_or_else(|e| panic!("failed to spawn {ar}: {e}"));
        assert!(st.success(), "{ar} failed creating {}", archive.display());
    } else {
        let archive = out_dir.join("libcaracal.a");
        let _ = fs::remove_file(&archive);
        let mut cmd = Command::new(&ar);
        cmd.arg("crus").arg(&archive);
        for j in &jobs {
            cmd.arg(&j.obj);
        }
        let st = cmd.status().unwrap_or_else(|e| panic!("failed to spawn {ar}: {e}"));
        assert!(st.success(), "{ar} failed creating {}", archive.display());
    }

    println!("cargo:rustc-link-search=native={}", out_dir.display());
    println!("cargo:rustc-link-lib=static=caracal");
    if is_apple || matches!(target_os.as_str(), "android" | "freebsd" | "openbsd") {
        println!("cargo:rustc-link-lib=c++");
    } else if !is_msvc && !is_wasm && target_os != "unknown" {
        println!("cargo:rustc-link-lib=stdc++");
    }
    if !is_apple && !is_msvc && !is_wasm && target_os != "windows" && target_os != "unknown" {
        println!("cargo:rustc-link-lib=m");
    }
}
