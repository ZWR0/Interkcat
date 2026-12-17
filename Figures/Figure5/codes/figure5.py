"""Plot Figure 5 from m2p attention, PDB coordinates and the six PyMOL views."""

import json
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import gaussian_kde
from scipy.spatial.distance import cdist


ink, muted, blue, rust, graphite = "#20292F", "#525D65", "#42789F", "#B45234", "#36433F"
shade = "#E6EFF5"
style = {
    "font.family": "Arial",
    "font.size": 8,
    "pdf.fonttype": 42,
    "text.color": ink,
    "axes.labelcolor": ink,
    "axes.edgecolor": muted,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.55,
    "xtick.color": ink,
    "ytick.color": ink,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
}
W, H = 180, 201


labels = {
    "1PR0": [("Arg43", 8, 46, blue), ("Gly89", 47, 46, rust), ("Ser90", 50, -4, blue)],
    "4AJ3": [("Asn115", 13, 46, rust), ("Arg129", 34, 46, blue), ("NADP+", 43, -4, graphite)],
    "1UWY": [("Asn109", 46, -4, rust), ("His173", 11, -4, blue), ("Arg127", 30, 46, blue)],
}

focus_boxes = {
    "1PR0": (11, 10.5, 22, 19.5),
    "4AJ3": (13, 8.5, 20, 19.5),
    "1UWY": (20, 21, 14, 13.5),
}

cases = [
    ("1PR0", "PNP", "inosine", 30),
    ("4AJ3", "IDH", "NADP$^{+}$", 40),
    ("1UWY", "CPM", "Zn$^{2+}$", 50),
]


def chain_distances(pdb, component, ref_id, offset):
    """Use the deposited chain A coordinates, including zero occupancy, with blank/A altloc."""
    atoms, target = [], []
    for line in pdb.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] != "A":
            continue
        if line[16] not in " A" or line[76:78].strip() in {"H", "D"}:
            continue
        number, residue = int(line[22:26]), line[17:20].strip()
        xyz = [float(line[i:i+8]) for i in (30, 38, 46)]
        if line.startswith("ATOM"):
            atoms.append((number, residue, xyz))
        elif (residue, number) == (component, ref_id):
            target.append(xyz)

    frame = pd.DataFrame(atoms, columns=["number", "residue", "xyz"])
    frame["distance_A"] = cdist(frame.pop("xyz").tolist(), target).min(axis=1)
    frame = frame.groupby(["number", "residue"], as_index=False).distance_A.min()
    frame["position"] = frame.number + offset
    frame["PDB_residue"] = frame.residue.str.title() + frame.number.astype(str)
    frame["distance_rank"] = frame.distance_A.rank(method="min").astype(int)
    frame["n_resolved"] = len(frame)
    # Match the numerical precision of the source tables.
    frame["distance_A"] = frame.distance_A.round(6 if component == "ZN" else 5)
    return frame


def analyze_cases(raw, scores):
    # Entry, panel, PDB, chain A reference, author ID, model minus author numbering.
    mapping = [
        (18566, "a", "1PR0", "NOS", 1245, 1),
        (24411, "b", "4AJ3", "NAP", 1417, 0),
        (0,     "c", "1UWY", "ZN",   501, 17),
    ]
    distances, top5 = [], []
    for entry, panel, pdb, component, ref_id, offset in mapping:
        sequence, weights = scores[entry]
        frame = chain_distances(raw / "pdb" / f"{pdb}.pdb", component, ref_id, offset)
        frame["panel"], frame["PDB"] = panel, pdb
        distances.append(frame)

        indices = np.argsort(-weights)[:5]
        top = pd.DataFrame({
            "position": indices + 1,
            "model_residue": [f"{sequence[i]}{i+1}" for i in indices],
            "m2p_rank": np.arange(1, 6),
            "mean_m2p_fraction": weights[indices],
        })
        top5.append(top.merge(frame, on="position", how="left"))

    return {"top5": pd.concat(top5, ignore_index=True),
            "chain_A_distances": pd.concat(distances, ignore_index=True)}


def axes(fig, name, x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], label=name)


def text(fig, x, y, s, **kw):
    fig.text(x / W, 1 - y / H, s, va="center", **kw)


def connect_detail(code, overview, detail):
    left, top, w, h = focus_boxes[code]
    outline = dict(
        fill=False,
        edgecolor="#455866",
        lw=0.8,
        ls=(0, (3, 2)),
        path_effects=[patheffects.withStroke(linewidth=1.45, foreground="white")],
    )
    overview.add_patch(Rectangle((left, top), w, h, **outline))
    detail.add_patch(Rectangle((0, 0), 56, 42, fill=False, edgecolor="#A4B0B9", lw=0.55, clip_on=False))
    for y0, y1 in [(top, 0), (top + h, 42)]:
        x0 = left + w
        edge = (detail.get_position().x0 - overview.get_position().x0) * W
        overview.plot(
            [x0, edge],
            [y0, y1],
            color="#627581",
            lw=0.65,
            ls=(0, (3, 2)),
            clip_on=False,
            path_effects=outline["path_effects"],
        )


def structures(fig, letter, code, y, renders, positions):
    for i, mode in enumerate(["global", "closeup"]):
        arr = np.asarray(Image.open(renders / f"{code}_{mode}.png").convert("RGB"))
        if i == 0:
            r, c = np.nonzero(arr.min(axis=2) < 248)
            arr = arr[r.min():r.max() + 1, c.min():c.max() + 1]
        x, width = (2, 40) if i == 0 else (46, 56)
        ax = axes(fig, letter + mode, x, y, width, 42)
        scale = min(width / arr.shape[1], 42 / arr.shape[0])
        dw, dh = arr.shape[1] * scale, arr.shape[0] * scale
        ax.imshow(
            arr,
            extent=((width - dw) / 2, (width + dw) / 2, (42 + dh) / 2, (42 - dh) / 2),
            interpolation="none",
            aspect="auto",
        )
        ax.set(xlim=(0, width), ylim=(42, 0))
        ax.set_axis_off()
        if i == 0:
            overview = ax
        else:
            connect_detail(code, overview, ax)
            for name, tx, ty, col in labels[code]:
                u, v = positions[code][name]
                label = "NADP$^{+}$" if name == "NADP+" else name
                ax.annotate(
                    label,
                    (u * width, v * 42),
                    xytext=(tx, ty),
                    ha="center",
                    va="center",
                    weight="bold",
                    color=col,
                    fontsize=7.8,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.6, shrinkA=2, shrinkB=2),
                )


def residue_table(ax, top):
    ax.set(xlim=(0, 71), ylim=(31, 0))
    ax.set_axis_off()
    ax.axhspan(0, 5.5, color="#EDF1F4", lw=0)
    for x, title, align in [
        (2.3, "#", "center"),
        (6, "Model", "left"),
        (16.5, "PDB", "left"),
        (42.5, "m2p (%)", "right"),
        (55.5, "Dist. (Å)", "right"),
        (70, "Dist. rank", "right"),
    ]:
        ax.text(x, 2.75, title, ha=align, va="center", fontsize=7.5, weight="bold")
    for i, r in enumerate(top.itertuples()):
        y = 8 + 5 * i
        col = rust if i == 0 else blue
        weight = "bold" if i == 0 else "normal"
        ax.text(2.3, y, str(r.m2p_rank), ha="center", va="center", color=col, weight="bold")
        ax.text(6, y, r.model_residue, va="center", color=muted)
        ax.text(16.5, y, r.PDB_residue, va="center", color=col, weight="bold")
        ax.barh(y, 9 * r.mean_m2p_fraction, left=28.7, height=2.3, color=col, alpha=0.6, lw=0)
        for x, value in [
            (42.5, f"{100 * r.mean_m2p_fraction:.2f}"),
            (55.5, f"{r.distance_A:.2f}"),
            (70, f"{r.distance_rank}/{r.n_resolved}"),
        ]:
            ax.text(x, y, value, ha="right", va="center", color=rust if i == 0 else ink, weight=weight)
    ax.axhline(30.5, color="#B0BBC1", lw=0.5)


def plots(fig, data, letter, y, xmax, reference):
    values = data["chain_A_distances"]
    dist = values.loc[values.panel == letter, "distance_A"].to_numpy()
    ranked = data["top5"]
    top = ranked[ranked.panel == letter].sort_values("m2p_rank")
    cutoff = np.percentile(dist, 10)
    median = np.median(dist)
    count = (top.distance_A <= cutoff).sum()

    upper = axes(fig, letter + "weights", 106, y + 2.5, 71, 31)
    residue_table(upper, top)
    lower = axes(fig, letter + "density", 106, y + 39.5, 71, 11.5)
    text(fig, 106, y + 36.3, f"{count} of 5 in closest 10%", fontsize=7.8, color=ink)
    text(fig, 177, y + 36.3, f"Median  {median:.2f} Å", ha="right", fontsize=7.8, color=muted)
    lower.set_xlim(0, xmax)
    lower.axvspan(0, cutoff, color=shade, lw=0)
    lower.axvline(median, ls="--", lw=0.8, color=muted, zorder=3)
    xs = np.linspace(0, xmax, 250)
    density = gaussian_kde(dist, bw_method=0.28)(xs)
    density /= density.max()
    lower.fill_between(xs, density, color="#D4DCE1", alpha=0.62)
    lower.plot(xs, density, color=muted, lw=0.8)
    lower.set(
        ylim=(0, 1.12),
        yticks=[],
        xticks=np.arange(0, xmax + 1, 10),
        xlabel=f"Distance to {reference} (Å)",
    )
    lower.spines["left"].set_visible(False)
    levels = [[] for _ in range(5)]
    for r in top.itertuples():
        d = r.distance_A
        first = r.m2p_rank == 1
        col = rust if first else blue
        level = next(j for j, used in enumerate(levels) if all(abs(d - q) > 0.037 * xmax for q in used))
        levels[level].append(d)
        lower.scatter(d, 0.16 + 0.21 * level, s=22 if first else 14,
                      facecolor=col, edgecolor="white", lw=0.5, zorder=6 if first else 5)


def plot_figure(data, renders):
    positions = json.loads((renders / "projections.json").read_text(encoding="utf-8"))
    fig = plt.figure(figsize=(W / 25.4, H / 25.4))
    for i, (code, enzyme, reference, xmax) in enumerate(cases):
        letter = "abc"[i]
        y = 63 * i
        if i:
            fig.add_artist(Line2D([0.014, 0.985], [1 - y / H] * 2, transform=fig.transFigure, color="#CFD5D9", lw=0.45))
        text(fig, 2, y + 6, letter, fontsize=11, weight="bold")
        text(fig, 9, y + 6, enzyme, fontsize=9, weight="bold")
        text(fig, 20, y + 6, code, color=muted)
        structures(fig, letter, code, y + 12, renders, positions)
        plots(fig, data, letter, y, xmax, reference)

    handles = [
        Line2D([], [], marker="o", ls="none", color=c, ms=5, label=s)
        for c, s in [(rust, "m2p rank 1"), (blue, "m2p ranks 2–5")]
    ]
    handles += [
        Patch(color=graphite, label="Reference"),
        Patch(facecolor=shade, label="Closest 10%"),
        Line2D([], [], color=muted, lw=0.8, ls="--", label="Median distance"),
    ]
    fig.legend(
        handles=handles,
        loc="center",
        bbox_to_anchor=(0.5, 6 / H),
        ncol=5,
        handlelength=1.4,
        handletextpad=0.5,
        columnspacing=1.65,
        frameon=False,
    )
    return fig
