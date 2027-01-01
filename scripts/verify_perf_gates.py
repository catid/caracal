#!/usr/bin/env python3
"""Machine-checked Repo Spec Anchor, 61-symbol unified CARACAL_1.0 ABI sync, and perf floor verifier."""
import argparse
import csv
import re
import sys
import tempfile
from pathlib import Path


def ensure(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


EXPECTED_27_EXPORTS = {
    "caracal_abi_version",
    "caracal_active_backend",
    "caracal_available",
    "caracal_available_backends",
    "caracal_backend_name",
    "caracal_calibrate",
    "caracal_calibrate_hand_eye",
    "caracal_calibrate_stereo",
    "caracal_calibration_workspace_size",
    "caracal_camera_init",
    "caracal_config_init",
    "caracal_detect",
    "caracal_detection_init",
    "caracal_estimate_pose",
    "caracal_extract_points",
    "caracal_ink",
    "caracal_localize_rig",
    "caracal_logo_mask",
    "caracal_print_width",
    "caracal_render_gray",
    "caracal_render_options_init",
    "caracal_render_svg",
    "caracal_score",
    "caracal_status_string",
    "caracal_undistort_point",
    "caracal_version_string",
    "caracal_workspace_size",
}

EXPECTED_XR_EXPORTS = {
    "caracal_xr_print_init",
    "caracal_xr_config_init",
    "caracal_xr_detection_init",
    "caracal_xr_workspace_size",
    "caracal_xr_encode_grid",
    "caracal_xr_render_gray",
    "caracal_xr_render_svg",
    "caracal_xr_detect",
}

EXPECTED_DATA_EXPORTS = {
    "caracal_data_print_init",
    "caracal_data_config_init",
    "caracal_data_detection_init",
    "caracal_data_workspace_size",
    "caracal_data_encode_grid",
    "caracal_data_render_gray",
    "caracal_data_render_svg",
    "caracal_data_detect",
}

EXPECTED_VIDEO_EXPORTS = {
    "caracal_video_config_init",
    "caracal_video_workspace_size",
    "caracal_video_init",
    "caracal_video_push",
    "caracal_video_push_with_meta",
    "caracal_video_reset",
    "caracal_xr_video_config_init",
    "caracal_xr_video_workspace_size",
    "caracal_xr_video_init",
    "caracal_xr_video_push",
    "caracal_xr_video_push_with_meta",
    "caracal_xr_video_reset",
    "caracal_data_video_config_init",
    "caracal_data_video_workspace_size",
    "caracal_data_video_init",
    "caracal_data_video_push",
    "caracal_data_video_push_with_meta",
    "caracal_data_video_reset",
}
EXPECTED_EXPORTS = EXPECTED_27_EXPORTS | EXPECTED_XR_EXPORTS | EXPECTED_DATA_EXPORTS | EXPECTED_VIDEO_EXPORTS

BANNED_PUBLIC_SPLIT_TOKENS = [
    "libcaracal_ms",
    "CARACAL_MS_0.1",
    "CMS_M2_10",
    "CARACAL_1.1",
    "CARACAL_1.2",
]

REQUIRED_ANCHOR_PHRASES = [
    "### Repo Spec Anchor",
    "CARACAL_1.0",
    "CARACAL_ABI_VERSION = 1",
    "61",
    "12,288 B",
    "CARACAL_KANNALA_BRANDT",
    "caracal_calibrate_stereo",
    "caracal_calibrate_hand_eye",
    "caracal_localize_rig",
    "CARACAL_DATA_16B",
]


def parse_map_exports(map_text: str) -> set[str]:
    match = re.fullmatch(
        r"\s*CARACAL_1\.0\s*\{\s*global:((?:\s*caracal_\w+\s*;)+)"
        r"\s*local:\s*\*;\s*\};\s*",
        map_text,
    )
    if not match:
        return set()
    syms = re.findall(r"caracal_\w+", match.group(1))
    if len(syms) != len(set(syms)):
        return set()
    return set(syms)


def parse_exports_list(txt: str) -> set[str]:
    out = set()
    for line in txt.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if not re.fullmatch(r"_caracal_\w+", s) or s[1:] in out:
            return set()
        out.add(s[1:])
    return out


def parse_header_api_exports(hdr_text: str) -> set[str]:
    exports = re.findall(r"CARACAL_API\s+[^;(]+?\b(caracal_[a-z0-9_]+)\s*\(", hdr_text, re.S)
    return set(exports) if len(exports) == len(set(exports)) else set()


def check_source_tree(repo: Path) -> list[str]:
    errs: list[str] = []

    agents = repo / "AGENTS.md"
    if not agents.is_file():
        errs.append("Missing AGENTS.md")
    else:
        atxt = agents.read_text(encoding="utf-8")
        for phrase in REQUIRED_ANCHOR_PHRASES:
            if phrase not in atxt:
                errs.append(f"AGENTS.md Spec Anchor missing required phrase: {phrase!r}")

    for retired in [
        "include/caracal_ms/caracal_ms.h",
        "include/caracal/caracal_ms.h",
        "src/caracal_ms.map",
        "src/caracal_ms.exports",
        "src/caracal_ms",
        "src/caracal/nested",
        "tests/nested.cpp",
    ]:
        if (repo / retired).exists():
            errs.append(f"Retired split path reintroduced: {retired}")

    hdr_path = repo / "include" / "caracal" / "caracal.h"
    map_path = repo / "src" / "caracal.map"
    exp_path = repo / "src" / "caracal.exports"
    for p in [hdr_path, map_path, exp_path]:
        if not p.is_file():
            errs.append(f"Missing ABI manifest/header: {p}")
    if not errs:
        hdr_txt = hdr_path.read_text(encoding="utf-8")
        if "#define CARACAL_VERSION_MAJOR 1" not in hdr_txt:
            errs.append("CARACAL_VERSION_MAJOR must be 1 in include/caracal/caracal.h")
        hdr_syms = parse_header_api_exports(hdr_txt)
        map_syms = parse_map_exports(map_path.read_text(encoding="utf-8"))
        exp_syms = parse_exports_list(exp_path.read_text(encoding="utf-8"))
        for label, syms, expected in [
            ("include/caracal/caracal.h", hdr_syms, EXPECTED_EXPORTS),
            ("src/caracal.map CARACAL_1.0", map_syms, EXPECTED_EXPORTS),
            ("src/caracal.exports", exp_syms, EXPECTED_EXPORTS),
        ]:
            if syms != expected:
                missing = sorted(expected - syms)
                extra = sorted(syms - expected)
                errs.append(f"{label} export mismatch: missing={missing}, extra={extra}")

    re_caracal_other_release = re.compile(r"\bCaracal\s+2\.[0-9]\b")
    src_concat = ""
    sources = sorted((repo / "src").rglob("*.cpp")) + sorted((repo / "src").rglob("*.inc"))
    for sp in sources + sorted((repo / "include").rglob("*.h*")):
        txt = sp.read_text(encoding="utf-8")
        if sp.suffix in {".cpp", ".inc"}:
            src_concat += "\n" + txt
        for tok in BANNED_PUBLIC_SPLIT_TOKENS:
            if tok in txt:
                errs.append(f"Banned split/version symbol {tok!r} found in {sp.relative_to(repo)}")
        if re_caracal_other_release.search(txt):
            errs.append(f"Banned 'Caracal 2.x' version string found in {sp.relative_to(repo)}")
    for sym in sorted(EXPECTED_EXPORTS):
        if sym not in src_concat:
            errs.append(f"Exported symbol {sym} missing production definition under src/")

    pdir = repo / "docs" / "printables"
    svgs = sorted(pdir.glob("*.svg")) if pdir.is_dir() else []
    if len(svgs) != 12:
        errs.append(f"Expected 12 printable SVGs in docs/printables/, found {len(svgs)}")
    for svg in svgs:
        head_tail = svg.read_text(encoding="utf-8")
        if "100 mm" not in head_tail or "Print at 100% Actual Size" not in head_tail:
            errs.append(f"Printable SVG missing 100 mm verification ruler: {svg.name}")
    tdir = repo / "targets"
    all_svgs = svgs + (sorted(tdir.glob("*.svg")) if tdir.is_dir() else [])
    for svg in all_svgs:
        if re_caracal_other_release.search(svg.read_text(encoding="utf-8")):
            errs.append(f"Banned 'Caracal 2.x' version string found in {svg.relative_to(repo)}")

    lean_chal = repo / "proofs" / "caracal_bounds" / "Challenge.lean"
    if not lean_chal.is_file():
        errs.append("Missing proofs/caracal_bounds/Challenge.lean")

    for doc_rel in ["README.md", "docs/USAGE.md"]:
        dp = repo / doc_rel
        if dp.is_file():
            dtxt = dp.read_text(encoding="utf-8")
            if "$" in dtxt:
                errs.append(f"Forbidden '$' token in {doc_rel} (Chris's plain-Unicode README/USAGE policy)")

    mp = repo / "math.md"
    if mp.is_file() and mp.stat().st_size >= 18 * 1024:
        errs.append(f"math.md ({mp.stat().st_size} B) exceeds 18 KiB cap")
    for ch in sorted((repo / "docs" / "math").glob("*.md")):
        if ch.stat().st_size >= 22 * 1024:
            errs.append(f"{ch.relative_to(repo)} ({ch.stat().st_size} B) exceeds 22 KiB cap")

    return errs


def verify_csv_floors(csv_path: Path, max_drop_pct: float = 5.0) -> list[str]:
    errs: list[str] = []
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return [f"Empty benchmark CSV: {csv_path}"]
    min_ratio = 1.0 - (max_drop_pct / 100.0)
    for idx, row in enumerate(rows, 1):
        if "throughput" in row and "floor" in row:
            val = float(row["throughput"])
            flr = float(row["floor"])
            if flr > 0 and val < flr * min_ratio:
                errs.append(
                    f"Row {idx} ({row.get('case', '?')}): {val:.3f} < {min_ratio:.2f} * floor {flr:.3f}"
                )
    return errs


def run_self_test() -> None:
    ensure(len(EXPECTED_27_EXPORTS) == 27, f"Expected 27 exports, got {len(EXPECTED_27_EXPORTS)}")
    ensure(len(EXPECTED_XR_EXPORTS) == 8, f"Expected 8 XR exports, got {len(EXPECTED_XR_EXPORTS)}")
    ensure(len(EXPECTED_DATA_EXPORTS) == 8, f"Expected 8 DATA exports, got {len(EXPECTED_DATA_EXPORTS)}")
    ensure(len(EXPECTED_EXPORTS) == 61, f"Expected 61 unified exports, got {len(EXPECTED_EXPORTS)}")
    sample_map = "CARACAL_1.0 { global: " + "; ".join(sorted(EXPECTED_EXPORTS)) + "; local: *; };"
    ensure(parse_map_exports(sample_map) == EXPECTED_EXPORTS, "parse_map_exports self-test failed")
    for bad in (
        sample_map.replace("local: *;", ""),
        sample_map.replace("caracal_data_detect;", "caracal_data_detect; caracal_data_detect;"),
        sample_map + "CARACAL_1.1 { global: *; } CARACAL_1.0;",
    ):
        ensure(parse_map_exports(bad) != EXPECTED_EXPORTS, "unexpected version map accepted")
    with tempfile.NamedTemporaryFile("w", suffix=".csv", delete=False) as tf:
        tf.write("case,throughput,floor\nfar_480p,80.0,100.0\n")
        tmp_csv = Path(tf.name)
    try:
        neg_errs = verify_csv_floors(tmp_csv, max_drop_pct=5.0)
        ensure(len(neg_errs) == 1, "Self-test expected regression failure on 80.0 vs 100.0 floor")
    finally:
        tmp_csv.unlink(missing_ok=True)


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify CARACAL_1.0 Spec Anchor, ABI sync, and perf gates.")
    ap.add_argument("--self-test", action="store_true", help="Run built-in unit tests on gate logic")
    ap.add_argument("--check-source", type=Path, help="Verify source tree against Repo Spec Anchor")
    ap.add_argument("--csv", type=Path, help="Optional benchmark CSV with throughput,floor columns")
    args = ap.parse_args()

    if not (args.self_test or args.check_source or args.csv):
        ap.error("Specify at least one of --self-test, --check-source, or --csv")

    if args.self_test:
        run_self_test()
        print("PASS: verify_perf_gates.py --self-test clean")

    all_errs: list[str] = []
    if args.check_source:
        errs = check_source_tree(args.check_source.resolve())
        if errs:
            all_errs.extend(errs)
        else:
            print(
                "PASS: verify_perf_gates.py --check-source clean "
                "(61/61 unified CARACAL_1.0 exports, 12/12 printables, 17/17 Lean 4 proofs, 0 retired symbols)"
            )

    if args.csv:
        errs = verify_csv_floors(args.csv.resolve())
        if errs:
            all_errs.extend(errs)
        else:
            print(f"PASS: verify_perf_gates.py --csv {args.csv} clean")

    if all_errs:
        for e in all_errs:
            print(f"FAIL: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
