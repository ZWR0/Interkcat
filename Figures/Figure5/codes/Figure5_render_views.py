"""Render global and close-up structural views with PyMOL."""

import json
from pathlib import Path

import numpy as np
import pymol

pymol.finish_launching(["pymol", "-cq"])
from pymol import cmd

here = Path(__file__).resolve().parent.parent
out = here / "renders"
out.mkdir(exist_ok=True)
views = json.loads((here / "views.json").read_text(encoding="utf-8"))
labels = {
    "1PR0": {
        "Gly89": "resi 89 and name CA",
        "Arg43": "resi 43 and name NH2",
        "Ser90": "resi 90 and name OG",
        "Inosine": "resn NOS",
    },
    "4AJ3": {
        "Asn115": "resi 115 and name CG",
        "Arg129": "resi 129 and name CZ",
        "NADP+": "resn NAP",
    },
    "1UWY": {
        "Asn109": "resi 109 and name CG",
        "His173": "resi 173 and name ND1",
        "Arg127": "resi 127 and name CZ",
        "Zn": "resi 501 and elem Zn",
    },
}
positions = {}
for code, points in labels.items():
    pml = next((here / "pml").glob(f"*{code}*.pml"))
    for line in pml.read_text(encoding="utf-8").splitlines():
        if line.startswith("load "):
            path, name = line[5:].split(", ")
            cmd.load(str((here / path).resolve()), name)
        elif line and not line.startswith("#"):
            cmd.do(line, echo=0)
    cmd.sync()
    cmd.set("max_threads", 4)
    for mode, width in [("global", 1200), ("closeup", 1600)]:
        key = f"{code}_{mode}"
        v = views[key]
        R = np.array(v["rotation"])
        center = np.array(v["center"])
        distance = v["height"] / (2 * np.tan(np.deg2rad(10)))
        cmd.viewport(width, 1200)
        cmd.set("field_of_view", 20)
        cmd.set_view([*R.ravel(), 0, 0, -distance, *center, max(1, distance - 85), distance + 85, -20])
        if mode == "closeup":
            cmd.set("cartoon_transparency", 0.76, f"{name} and polymer")
            cmd.set("stick_radius", 0.23, f"{name} and polymer")
            positions[code] = {}
            for text, sel in points.items():
                xyz = cmd.get_coords(f"{name} and chain A and ({sel})").mean(0)
                x, y, _ = (xyz - center) @ R
                positions[code][text] = [0.5 + x / v["height"] * 1200 / width, 0.5 - y / v["height"]]
        cmd.png(str(out / f"{key}.png"), width=width, height=1200, ray=1, quiet=1)
        print(key, flush=True)
(out / "projections.json").write_text(json.dumps(positions, indent=2), encoding="utf-8")
cmd.quit()
