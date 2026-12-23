"""Regenerate with --write or verify byte identity and geometric round trips."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SHEETS = ROOT / "docs/printables"
PAGES = {
    "us_letter": ("letter", 215.9, 279.4, 180),
    "a4": ("a4", 210, 297, 180),
    "a3": ("a3", 297, 420, 264),
    "tabloid_11x17": ("tabloid", 279.4, 431.8, 248),
    "landing_pad_500mm": ("pad", 500, 500, 450),
}
NS = "{http://www.w3.org/2000/svg}"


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

    rect(x0, y0, x0+side, y0+side, 235, 255)
    l, t, cells, height = map(float, tag.get("viewBox").split())
    assert l == t == 0 and cells == height
    step = side/cells
    ink = tag.find(NS+"path")
    assert ink.get("fill") == "rgb(12,12,12)"
    runs = ink.get("d").split("Z")
    assert runs.pop() == ""
    for run in runs:
        x, y, end, bottom, close = map(int, re.fullmatch(
            r"M(\d+) (\d+)H(\d+)V(\d+)H(\d+)", run).groups())
        assert close == x < end <= cells and y < bottom <= cells
        rect(x0+x*step, y0+y*step, x0+end*step, y0+bottom*step, 12, 235)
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
        "us_letter": ["FAR", "GRID", "ARRAY16", "M1", "M3"],
        "a4": ["GRID", "ARRAY16", "M1", "M3"],
        "a3": ["ARRAY16", "M3"],
        "tabloid_11x17": ["ARRAY16", "M3"],
        "landing_pad_500mm": ["M1", "M3"],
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
