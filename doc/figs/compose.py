"""Put a part of a published figure (top) above the corresponding figure of the GPU version (bottom).

The GPU figure is drawn with the panel layout of the published figure (--layout paper of plot_fig6.py and
plot_fig9.py) and has the same size in pixels as the cropped part, so the panels of both line up.

Usage:
  python compose.py --out OUTPUT.png --paper PAPER_IMAGE --crop x0,y0,x1,y1 [--crop2 x0,y0,x1,y1]
                    --gpu GPU_IMAGE --top-title TEXT --bottom-title TEXT
                    [--header "name1|name2|..." --centers c1,c2,...]
CROP values are fractions of the paper image (0..1); CROP2 is appended below CROP (e.g. the colour bars).
--header writes names above the panels (at the horizontal positions --centers, fractions of the width).
"""
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np


def crop(img, spec):
    h, w = img.shape[:2]
    x0, y0, x1, y1 = (float(v) for v in spec.split(","))
    return img[int(y0 * h):int(y1 * h), int(x0 * w):int(x1 * w)]


def rgb(img):
    img = img[..., :3]
    return img.astype(np.float32) / 255.0 if img.dtype == np.uint8 else img


def main():
    ap = argparse.ArgumentParser()
    for k in ("--out", "--paper", "--crop", "--gpu", "--top-title", "--bottom-title"):
        ap.add_argument(k, required=True)
    ap.add_argument("--crop2"); ap.add_argument("--header"); ap.add_argument("--centers")
    a = ap.parse_args()

    p = rgb(crop(mpimg.imread(a.paper), a.crop))
    if a.crop2:
        p = np.concatenate([p, rgb(crop(mpimg.imread(a.paper), a.crop2))], axis=0)
    g = rgb(mpimg.imread(a.gpu))
    if g.shape[1] != p.shape[1]:
        raise SystemExit(f"widths differ: paper {p.shape[1]} px, GPU {g.shape[1]} px (draw with --layout paper)")
    w = 12.0
    head = 0.25 if a.header else 0.0
    hp, hg = w * p.shape[0] / p.shape[1], w * g.shape[0] / g.shape[1]
    tit = 0.3
    H = head + tit + hp + tit + hg
    fig = plt.figure(figsize=(w, H))
    y = H
    if a.header:
        for name, c in zip(a.header.split("|"), (float(v) for v in a.centers.split(","))):
            fig.text(c, (y - head / 2) / H, name, ha="center", va="center", fontsize=10)
        y -= head
    for im, title, hh in ((p, a.top_title, hp), (g, a.bottom_title, hg)):
        fig.text(0.005, (y - tit / 2) / H, title, ha="left", va="center", fontsize=11)
        y -= tit
        ax = fig.add_axes([0, (y - hh) / H, 1, hh / H])
        ax.imshow(im, interpolation="lanczos"); ax.set_axis_off()
        y -= hh
    fig.savefig(a.out, dpi=150, facecolor="white")


if __name__ == "__main__":
    main()
