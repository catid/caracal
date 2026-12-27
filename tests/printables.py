"""Regenerate with --write or verify byte identity and geometric round trips."""
import argparse
import filecmp
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SHEETS = ROOT / "docs/printables"
TARGETS = ROOT / "targets"
TARGET_MIRRORS = (
    "caracal_sc2_us_letter.svg",
    "caracal_sc2_a4.svg",
    "caracal_sc2_a3.svg",
    "caracal_sc2_landing_pad_500mm.svg",
)
PAGES = {
    "us_letter": ("letter", 215.9, 279.4, 180),
    "a4": ("a4", 210, 297, 180),
    "a3": ("a3", 297, 420, 264),
    "tabloid_11x17": ("tabloid", 279.4, 431.8, 248),
    "landing_pad_500mm": ("pad", 500, 500, 450),
}
NS = "{http://www.w3.org/2000/svg}"

RE_INT_RECT = re.compile(r"M(\d+) (\d+)H(\d+)V(\d+)H(\d+)")
RE_FLT_RECT = re.compile(
    r"M(\d+\.\d{6}) (\d+\.\d{6})H(\d+\.\d{6})V(\d+\.\d{6})H(\d+\.\d{6})"
)
RE_FLT_CIRC = re.compile(
    r"M(-?\d+\.\d{6}) (-?\d+\.\d{6})a(\d+\.\d{6}) (\d+\.\d{6}) 0 1 ([01]) "
    r"(\d+\.\d{6}) 0a(\d+\.\d{6}) (\d+\.\d{6}) 0 1 ([01]) -(\d+\.\d{6}) 0"
)
SUB4 = (0.125, 0.375, 0.625, 0.875)


def verify(path, profile, w, h, side):
    root = ET.parse(path).getroot()
    assert root.get("width") == f"{w}mm" and root.get("height") == f"{h}mm"
    assert list(map(float, root.get("viewBox").split())) == [0, 0, w, h]
    label = "".join(root.itertext())
    assert f"{profile}  /  ID 195  /  side_mm {side}" in label
    assert "Print at 100% Actual Size" in label and "100 mm" in label
    assert f"{w} x {h} mm" in label
    assert "Disable Fit-to-Page" in label
    for element in root.iter():
        assert set(element.attrib) <= {
            "width", "height", "viewBox", "x", "y", "d", "fill", "font-size",
            "font-weight", "font-family", "text-anchor"}
    assert [child.tag for child in root] == [NS+k for k in ("title", "rect", "svg", "g")]
    assert root.find(NS+"rect").attrib == {"width":"100%", "height":"100%", "fill":"white"}
    group = root.find(NS+"g")
    assert group.get("fill") == "#111111"
    labels = group.findall(NS+"text")
    assert [item.text for item in labels[:3]] == ["0", "50", "100 mm"]
    assert all(abs(float(item.get("x"))-w/2+50-50*i)<1e-6 for i,item in enumerate(labels[:3]))
    tag = root.find(NS+"svg")
    assert [child.tag for child in tag] == [NS+"rect",NS+"path"]
    assert tag.find(NS+"rect").attrib == {
        "x":"0.000000","y":"0.000000","width":"100%","height":"100%","fill":"rgb(235,235,235)"}

    assert float(tag.get("width")) == float(tag.get("height")) == side
    x0, y0 = float(tag.get("x")), float(tag.get("y"))
    assert abs(2*x0 + side - w) < 1e-6 and y0 > 0 and y0+side < h-31
    # Area-integrate the actual ink runs and ruler in page coordinates.
    # Footer type is checked above and lies outside the measured region.
    scale = (384 if profile == "ARRAY16" else 440) / side
    nx, ny = round(w*scale), round(h*scale)
    pixels = [255.] * (nx*ny)

    def rect(x, y, r, b, dark, light):
        x, y, r, b = (t*scale for t in (x, y, r, b))
        for j in range(int(y), min(ny, int(b)+1)):
            amount = (light-dark)*(min(b,j+1)-max(y,j))
            for i in range(int(x), min(nx,int(r)+1)):
                pixels[j*nx+i] -= amount*(min(r,i+1)-max(x,i))

    def disc(cx_mm, cy_mm, r_mm, sign):
        px_cx = cx_mm * scale
        px_cy = cy_mm * scale
        px_r = r_mm * scale
        r2 = px_r * px_r
        full = sign * (235.0 - 12.0)
        sub = full * 0.0625
        j0 = max(0, int(px_cy - px_r))
        j1 = min(ny, int(px_cy + px_r) + 1)
        i0 = max(0, int(px_cx - px_r))
        i1 = min(nx, int(px_cx + px_r) + 1)
        for j in range(j0, j1):
            dy0 = abs(j - px_cy)
            dy1 = abs(j + 1.0 - px_cy)
            dy_min = 0.0 if (j <= px_cy <= j + 1.0) else min(dy0, dy1)
            dy_max = max(dy0, dy1)
            dy_min2 = dy_min * dy_min
            dy_max2 = dy_max * dy_max
            row_off = j * nx
            for i in range(i0, i1):
                dx0 = abs(i - px_cx)
                dx1 = abs(i + 1.0 - px_cx)
                dx_min = 0.0 if (i <= px_cx <= i + 1.0) else min(dx0, dx1)
                if dx_min * dx_min + dy_min2 >= r2:
                    continue
                dx_max = max(dx0, dx1)
                if dx_max * dx_max + dy_max2 <= r2:
                    pixels[row_off + i] += full
                else:
                    hits = 0
                    for sy in SUB4:
                        ddy = (j + sy) - px_cy
                        ddy2 = ddy * ddy
                        for sx in SUB4:
                            ddx = (i + sx) - px_cx
                            if ddx * ddx + ddy2 <= r2:
                                hits += 1
                    if hits:
                        pixels[row_off + i] += hits * sub

    rect(x0, y0, x0+side, y0+side, 235, 255)
    l, t, cells, height = map(float, tag.get("viewBox").split())
    assert l == t == 0 and cells == height
    step = side/cells
    ink = tag.find(NS+"path")
    assert ink.get("fill") == "rgb(12,12,12)"
    runs = ink.get("d").split("Z")
    assert runs.pop() == ""
    if profile != "SC2":
        for run in runs:
            x, y, end, bottom, close = map(int, RE_INT_RECT.fullmatch(run).groups())
            assert close == x < end <= cells and y < bottom <= cells
            rect(x0+x*step, y0+y*step, x0+end*step, y0+bottom*step, 12, 235)
    else:
        for run in runs:
            m_rect = RE_FLT_RECT.fullmatch(run)
            if m_rect:
                x, y, end, bottom, close = map(float, m_rect.groups())
                assert close == x and 0.0 <= x < end <= cells and 0.0 <= y < bottom <= cells
                rect(x0+x*step, y0+y*step, x0+end*step, y0+bottom*step, 12, 235)
                continue
            m_circ = RE_FLT_CIRC.fullmatch(run)
            assert m_circ is not None, f"Unexpected SC2 subpath: {run!r}"
            xl_s, cy_s, r1_s, r2_s, sw1, d1_s, r3_s, r4_s, sw2, d2_s = m_circ.groups()
            assert r1_s == r2_s == r3_s == r4_s and sw1 == sw2 and d1_s == d2_s
            xl, cy, rad, diam = float(xl_s), float(cy_s), float(r1_s), float(d1_s)
            assert rad > 0.0 and abs(diam - 2.0 * rad) < 2e-5
            cx = xl + rad
            assert 0.0 <= cx - rad and cx + rad <= cells and 0.0 <= cy - rad and cy + rad <= cells
            disc(x0 + cx * step, y0 + cy * step, rad * step, -1.0 if sw1 == "1" else 1.0)
    bars = root.find(NS+"g").findall(NS+"rect")
    assert len(bars) == 22
    for i, bar in enumerate(bars):
        x, y, width, height = (float(bar.get(a)) for a in ("x", "y", "width", "height"))
        if i == 0:
            assert width == 100 and height == .4 and abs(x-w/2+50)<1e-6 and abs(y-h+27)<1e-6
        else:
            assert abs(x+width/2 - (w/2-50+5*(i-1))) < 1e-6
            assert height == (4 if i%2 else 2)
            assert width == .24 and abs(y+height-h+27)<1e-6
        assert bar.get("fill", "#111111") == "#111111"
        rect(x,y,x+width,y+height,17,255)
    gray = bytearray(max(0,min(255,round(v))) for v in pixels)
    detector = caracal.Detector(nx,ny,getattr(caracal,profile))
    cfg = detector.config
    cfg.side_m = side/1000
    cfg.camera.fx = cfg.camera.fy = 800
    cfg.camera.cx, cfg.camera.cy = (nx-1)/2, (ny-1)/2
    hits = detector.detect(gray)
    assert len(hits) == 1
    d = hits[0]
    assert d.profile == cfg.profile and d.id == 195 and d.pose_valid
    depth = 800 / (1000*scale)
    assert abs(d.translation[2]-depth) < .005*depth
    print(path.name, d.id, f"{side} mm, depth {d.translation[2]:.6f} m, expected {depth:.6f} m")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("build", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    build = args.build.resolve()
    os.environ["CARACAL_LIBRARY"] = str(build/"libcaracal.so")
    sys.path.insert(0, str(ROOT/"bindings/python"))
    import caracal
    SHEETS.mkdir(exist_ok=True)
    assert subprocess.run([build/"caracal_gen", "--sheet","a4","--quiet","0.1",
                           build/"invalid.svg"],capture_output=True).returncode == 2
    paths = set()
    PAGE_PROFILES = {
        "us_letter": ["FAR", "GRID", "ARRAY16", "SC2"],
        "a4": ["GRID", "ARRAY16", "SC2"],
        "a3": ["ARRAY16", "SC2"],
        "tabloid_11x17": ["ARRAY16", "SC2"],
        "landing_pad_500mm": ["SC2"],
    }
    for name, (page,w,h,side) in PAGES.items():
        for profile in PAGE_PROFILES[name]:
            path = SHEETS/f"caracal_{profile.lower()}_{name}.svg"
            paths.add(path)
            output = path if args.write else build/path.name
            subprocess.run([build/"caracal_gen","--sheet",page,"--profile",profile,
                            "--side-mm",str(side),"--id","195",output],check=True)
            assert path.read_bytes() == output.read_bytes()
            verify(path,profile,w,h,side)
    assert set(SHEETS.glob("*.svg")) == paths
    if args.write:
        TARGETS.mkdir(exist_ok=True)
        for name in TARGET_MIRRORS:
            shutil.copyfile(SHEETS / name, TARGETS / name)
    expected_targets = {TARGETS / name for name in TARGET_MIRRORS}
    assert set(TARGETS.glob("*.svg")) == expected_targets
    for name in TARGET_MIRRORS:
        assert filecmp.cmp(SHEETS / name, TARGETS / name, shallow=False), f"targets/{name} out of sync with docs/printables/{name}"
