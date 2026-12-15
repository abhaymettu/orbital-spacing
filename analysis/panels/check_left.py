"""Check a raster copy in M24 against W18 Fig 7 coordinates, without fitting the points."""

import csv, json, os, subprocess, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import distance_transform_edt, label
from scipy.spatial.distance import cdist


def rgb_jpeg():
    code = """from PIL import Image
import sys
with Image.open('raw/src/Weiss_fig.jpg') as im:
    assert im.size==(1000,942)
    sys.stdout.buffer.write(im.convert('RGB').tobytes())"""
    data = subprocess.check_output(
        [os.environ.get("IMAGE_PYTHON", sys.executable), "-c", code]
    )
    return np.frombuffer(data, np.uint8).reshape(942, 1000, 3)


def axes(im):
    # The nine long vertical and horizontal grid lines, at 4^(j/8), are neutral grey.
    mask = (np.ptp(im, axis=2) < 8) & (im.mean(2) > 152) & (im.mean(2) < 240)
    fs = []
    for axis in [0, 1]:
        y = mask.sum(axis=axis)
        labs, n = label(y > 470)
        assert n == 9, (n, np.where(y > 470))
        ticks = [
            np.average(np.flatnonzero(labs == k), weights=y[labs == k])
            for k in range(1, n + 1)
        ]
        fs.append(np.polyfit(np.linspace(0, 1, 9), ticks, 1))
    return np.array(fs)


def check(im):
    coeff = axes(im)
    left = list(csv.DictReader(open("results/left.csv")))
    q = np.log([[float(r["x_table"]), float(r["y_table"])] for r in left]) / np.log(4)
    q[:, 1] = 1 - q[:, 1]
    pred = coeff[:, 0] * q + coeff[:, 1]
    ink = im.max(axis=-1) < 55
    dist = distance_transform_edt(~ink)

    def grab(v):
        return dist[tuple(np.round(v).astype(int).T[::-1])]

    d = grab(pred)
    swapped = grab(
        np.column_stack([1 - q[:, 1], 1 - q[:, 0]]) * coeff[:, 0] + coeff[:, 1]
    )
    ok = cdist(pred, pred) + np.eye(len(pred)) * 1e6
    iso = ok.min(axis=0) > 12
    # Recover the centres independently for isolated points unobscured by y=x.
    x, y = pred.T
    iso &= np.abs(q.sum(axis=1) - 1) > 0.02
    err = []
    counts = []
    for a, b in pred[iso]:
        v, u = map(round, [b, a])
        px, py = np.nonzero(ink[v - 6 : v + 7, u - 6 : u + 7])
        err.append(float(np.hypot(py.mean() + u - 6 - a, px.mean() + v - 6 - b)))
        counts.append(len(px))
    print(
        "grid",
        coeff.tolist(),
        "worst",
        d.max(),
        "near black",
        int(sum(d <= 4)),
        "swapped",
        int(sum(swapped <= 4)),
        "isolated",
        len(err),
        max(err),
    )
    assert (
        d.max() <= 4 and (swapped <= 4).sum() < 45 and max(err) < 1.5 and len(err) > 75
    )
    return dict(
        grid=coeff.tolist(),
        max_distance_px=d.max(),
        with_black_within4=int(sum(d <= 4)),
        transposed_control=int(sum(swapped <= 4)),
        isolated_away_from_diagonal=len(err),
        isolated_max_px=max(err),
        isolated_mean_px=np.mean(err),
        min_pixel_count=min(counts),
    )


def main():
    jpg = rgb_jpeg()
    journal = np.frombuffer(
        Path("work/journal-rgb.bin").read_bytes(), np.uint8
    ).reshape(jpg.shape)
    diff = np.abs(jpg.astype(int) - journal.astype(int))
    out = dict(
        mae=diff.mean(),
        exact=float(np.mean(diff == 0)),
        max=int(diff.max()),
        preprint=check(jpg),
        journal=check(journal),
    )
    print("JPEG vs Flate", out["mae"], out["exact"], out["max"])
    assert out["mae"] < 2
    Path("results/raster.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
