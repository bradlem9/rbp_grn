"""Shared plotting helpers: backend, palette, saving, HTML gallery."""
from __future__ import annotations

import html
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from ..runlog import atomic_path, write_text  # noqa: E402

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 11, "axes.labelsize": 10, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "font.family": "sans-serif",
})

# Colour-blind-safe (Okabe-Ito); the model is always the strong blue.
METHOD_COLORS = {
    "edge_prior": "#0072B2", "pwm_occ_z_max": "#E69F00", "pwm_rel_max": "#D55E00",
    "random": "#999999",
}
EXTRA = ["#009E73", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]
GROUP_COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
                "#F0E442", "#000000"]
SIGN_COLORS = {1: "#D55E00", -1: "#0072B2"}
DIVERGING = "RdBu_r"

CHANNEL_ORDER = ["up_flank", "up_intron", "alt", "alt_exon", "alt2", "down_flank",
                 "down_intron", "all", "ev", "rbp", "ext"]


def color_for(method: str, i: int = 0) -> str:
    return METHOD_COLORS.get(method, EXTRA[i % len(EXTRA)])


def pretty(method: str) -> str:
    return {"edge_prior": "Edge prior", "pwm_occ_z_max": "PWM occupancy z (max)",
            "pwm_rel_max": "PWM best match", "random": "Random"}.get(method, method)


def channel_sort_key(ch: str):
    return (CHANNEL_ORDER.index(ch) if ch in CHANNEL_ORDER else len(CHANNEL_ORDER), ch)


def bh(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if not ok.any():
        return out
    pv = p[ok]
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty_like(pv)
    q[o] = np.clip(r, 0, 1)
    out[ok] = q
    return out


class Gallery:
    """Collects saved figures and writes an index.html with captions."""

    def __init__(self, outdir, title: str, formats=("png",)):
        self.out = Path(outdir)
        self.out.mkdir(parents=True, exist_ok=True)
        self.title = title
        self.formats = tuple(formats)
        self.items: list[tuple[str, str, str]] = []

    def save(self, fig, name: str, title: str, caption: str = "") -> Path:
        paths = []
        for fmt in self.formats:
            p = self.out / f"{name}.{fmt}"
            with atomic_path(p) as tmp:
                fig.savefig(tmp)
            paths.append(p)
        plt.close(fig)
        png = next((p for p in paths if p.suffix == ".png"), paths[0])
        self.items.append((png.name, title, caption))
        print(f"  [plot] {png.name}")
        return png

    def note(self, title: str, text: str) -> None:
        self.items.append(("", title, text))

    def write_index(self) -> Path:
        parts = [f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(self.title)}"
                 "</title><style>body{font-family:system-ui,sans-serif;max-width:1100px;margin:auto;"
                 "padding:1rem;color:#222}figure{margin:2rem 0;border-bottom:1px solid #ddd;"
                 "padding-bottom:1rem}img{max-width:100%}figcaption{font-size:.92rem;color:#444}"
                 "</style></head><body>", f"<h1>{html.escape(self.title)}</h1>"]
        for img, title, cap in self.items:
            parts.append("<figure>")
            parts.append(f"<h3>{html.escape(title)}</h3>")
            if img:
                parts.append(f"<img src='{html.escape(img)}' alt='{html.escape(title)}'>")
            parts.append(f"<figcaption>{html.escape(cap)}</figcaption></figure>")
        parts.append("</body></html>")
        p = self.out / "index.html"
        write_text(p, "\n".join(parts))
        print(f"  [plot] gallery: {p}")
        return p


def label_every(ax, labels, axis="y", max_labels=80):
    """Tick-label every item when there are few, otherwise hide labels."""
    n = len(labels)
    ticks = np.arange(n)
    if axis == "y":
        ax.set_yticks(ticks)
        ax.set_yticklabels(labels if n <= max_labels else [""] * n,
                           fontsize=8 if n <= 40 else 6)
    else:
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels if n <= max_labels else [""] * n, rotation=90,
                           fontsize=8 if n <= 40 else 6)
