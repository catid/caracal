"""Render printable examples and measured recovery from test_caracal_data."""
import argparse
import csv
from pathlib import Path
import re
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
import caracal

ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "docs/images/data_recovery.csv"
PNG = ROOT / "docs/images/09_caracal_data_tags.png"
TAGS = {16: caracal.DATA_16B, 32: caracal.DATA_32B, 64: caracal.DATA_64B}
CODES = {16: "(336, 168) tail-biting", 32: "(592, 296) tail-biting", 64: "(1024, 552) QC-LDPC"}
FIELDS = ("payload_bytes", "hits", "trials")


def validate(rows):
    if [size for size, _, _ in rows] != list(TAGS):
        raise ValueError("Expected the three DATA sizes in order")
    for _, hits, trials in rows:
        if trials != 100 or not 0 <= hits <= trials:
            raise ValueError("Run with CARACAL_DATA_FULL_BENCH=1")
    return rows


def measure(executable):
    import os
    text = subprocess.check_output([executable], text=True,
                                   env=dict(os.environ, CARACAL_DATA_FULL_BENCH="1"))
    pattern = r"^comb_crop110_glare size=(\d+)B hits=(\d+)/(\d+)$"
    rows = validate([tuple(map(int, m)) for m in re.findall(pattern, text, re.M)])
    with CSV.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows(rows)


def draw():
    with CSV.open(newline="") as f:
        reader = csv.DictReader(f)
        rows = validate([tuple(int(r[k]) for k in FIELDS) for r in reader])
    ink, muted, accent = "#122f43", "#425f72", "#00776d"
    fig = plt.figure(figsize=(12, 6.5), facecolor="white")
    fig.text(.05, .90, "Reading a partially visible data tag", fontsize=23, color=ink, weight="bold")
    fig.text(.05, .83, "Verified payloads in 100 simulated views per size   ·   25° tilt, 110 columns hidden, blur and glare",
             fontsize=13, color=muted)
    for i, (size, hits, trials) in enumerate(rows):
        x = .19 + .31 * i
        tag = caracal.DataPrint(TAGS[size])
        side, grid = caracal.data_encode_grid(tag, bytes(range(size)))
        ax = fig.add_axes([x - .11, .375, .22, .39])
        cells = [list(grid[j:j+side]) for j in range(0, len(grid), side)]
        ax.imshow(cells, interpolation="nearest", cmap=ListedColormap(["white", ink]))
        ax.axis("off")
        fig.text(x, .33, f"{size} bytes  ·  {side} × {side} cells", ha="center", fontsize=14, color=ink, weight="bold")
        bar = fig.add_axes([x - .11, .246, .22, .033])
        bar.barh(0, trials, color="#e3edf0")
        bar.barh(0, hits, color=accent)
        bar.set_xlim(0, trials)
        bar.axis("off")
        fig.text(x, .17, f"{hits} / {trials}", color=accent, fontsize=21, weight="bold", ha="center")
        fig.text(x, .113, CODES[size], color=ink, fontsize=12, ha="center")
    fig.text(.05, .036, "The example prints encode consecutive bytes starting at zero. The camera test varies the payload for each view.",
             color=muted, fontsize=12)
    fig.savefig(PNG, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure", type=Path, help="path to the native test_caracal_data executable")
    args = parser.parse_args()
    if args.measure:
        measure(args.measure)
    draw()
