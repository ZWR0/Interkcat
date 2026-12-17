import json
import math

import gemmi
import numpy as np
import pandas as pd
from pymol import cmd
from scipy.spatial.distance import cdist
from tqdm import tqdm

def atoms(residues):
    return [(r, a) for r in residues for a in r
            if a.element.name not in {"H", "D"} and a.occ > 0]

def atom_info(prefix, chain, residue, atom):
    return {prefix + "_chain": chain, prefix + "_resi": str(residue.seqid),
            prefix + "_resn": residue.name, prefix + "_name": atom.name,
            prefix + "_xyz": list(atom.pos)}

def contact_geometry(row, work_dir):
    model = gemmi.read_structure(str(work_dir / "sources" / f"{row.structure}.cif"))[0]
    chain = model[row.chain]
    ref_chain = row.chain
    if row.type == "prediction":
        sites = str(row.reference_sites).split(";")
        target = [r for r in chain.get_polymer() if str(r.seqid) in sites]
        selection = "mapped_chain and resi " + "+".join(sites)
    elif row.reference == "RNA chain B":
        ref_chain = "B"
        target = model["B"].get_polymer()
        selection = "mol and chain B and polymer.nucleic"
    else:
        target = [r for r in chain.get_ligands() if r.name in row.reference.split("/")]
        selection = f"mol and chain {row.chain} and resn " + row.reference.replace("/", "+")

    reference = atoms(target)
    xyz = [list(a.pos) for _, a in reference]
    contact = {"comp_sel": selection}
    groups = {"site": [row.mapped_site[3:]], "win": row.pdb_windows.split(";"),
              "ctr": row.pdb_centers.split(";")}
    for key, ids in groups.items():
        protein = atoms(r for r in chain.get_polymer() if str(r.seqid) in ids)
        distances = cdist([list(a.pos) for _, a in protein], xyz)
        i, j = np.unravel_index(distances.argmin(), distances.shape)
        contact[key + "_resis"] = ids
        contact[key + "_pair"] = {"dist": round(float(distances[i, j]), 4),
                                  **atom_info("a", row.chain, *protein[i]),
                                  **atom_info("b", ref_chain, *reference[j])}
    return contact


palette = {
    "col_exp_chain": "B9C1C7", "col_af_chain": "B9C1C7", "col_af_low": "E4E5E5",
    "col_its_win": "5485A7", "col_its_ctr": "183F61", "col_mut": "B45234",
    "col_lig": "36433F", "col_af_ref": "36433F", "col_ctx_lig": "8D969C",
}
COLORS_RGB = {k: [b / 255 for b in bytes.fromhex(v)] for k, v in palette.items()}

def unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 1e-8 else np.array([1.0, 0.0, 0.0])


def get_coords(sel):
    pts = []
    cmd.iterate_state(1, sel, "pts.append((x,y,z))", space={"pts": pts})
    return np.array(pts, dtype=float) if pts else np.zeros((0, 3), dtype=float)


def set_ortho_camera(origin, x_axis, y_axis, z_axis, extent_x, extent_y, width, height, fov=20.0, pad=1.22):
    """Set PyMOL orthoscopic camera looking from +z_axis toward origin."""
    x = unit(x_axis)
    y = unit(y_axis - np.dot(y_axis, x) * x)
    z = unit(np.cross(x, y))
    y = unit(np.cross(z, x))
    R = np.column_stack([x, y, z])
    aspect = width / float(height)
    half_h_needed = max(extent_y * pad, (extent_x * pad) / aspect)
    dist = half_h_needed / math.tan(math.radians(fov / 2.0))
    dist = max(dist, 18.0)
    slab_half = max(extent_x, extent_y, 25.0) * 2.5
    view = (
        float(R[0, 0]), float(R[0, 1]), float(R[0, 2]),
        float(R[1, 0]), float(R[1, 1]), float(R[1, 2]),
        float(R[2, 0]), float(R[2, 1]), float(R[2, 2]),
        0.0, 0.0, -float(dist),
        float(origin[0]), float(origin[1]), float(origin[2]),
        float(dist - slab_half), float(dist + slab_half), -20.0,
    )
    cmd.set("field_of_view", fov)
    cmd.set("orthoscopic", 1)
    cmd.set_view(view)
    return cmd.get_view()


def project_point(p, view, width, height, fov=20.0):
    R = np.array(view[0:9], dtype=float).reshape(3, 3)
    cam = np.array(view[9:12], dtype=float)
    orig = np.array(view[12:15], dtype=float)
    pc = (np.asarray(p, dtype=float) - orig) @ R + cam
    hh = abs(cam[2]) * math.tan(math.radians(fov / 2.0))
    hw = hh * (width / float(height))
    u = 0.5 + pc[0] / (2.0 * hw)
    v = 0.5 - pc[1] / (2.0 * hh)
    return [round(float(u), 5), round(float(v), 5)]


def setup_base_style():
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("ambient", 0.50)
    cmd.set("direct", 0.55)
    cmd.set("spec_reflect", 0.20)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_tube_radius", 0.28)
    cmd.set("stick_radius", 0.17)
    cmd.set("dash_radius", 0.055)
    cmd.set("dash_gap", 0.24)
    cmd.set("dash_length", 0.20)
    cmd.set("dash_round_ends", 1)
    for name, rgb in COLORS_RGB.items():
        cmd.set_color(name, rgb)


def resi_sel(resis):
    return "+".join(resis) if resis else "0"


def atom_sel(obj, chain, resi, name):
    nm = f'"{name}"' if "'" in name else name
    return f"({obj} and chain {chain} and resi {resi} and name {nm})"


def render_case(case, row, work_dir, projections):
    contact = contact_geometry(row, work_dir)
    pdb_id = row["structure"]
    ch = str(row["chain"])
    is_af = (row["type"] == "prediction")
    pdb_path = str(work_dir / "pdb" / f"{pdb_id}.pdb")

    cmd.reinitialize()
    setup_base_style()
    cmd.load(pdb_path, "mol")
    cmd.hide("everything", "mol")

    cmd.select("mapped_chain", f"mol and polymer.protein and chain {ch}")
    cmd.select("its_win", f"mapped_chain and resi {resi_sel(contact['win_resis'])}")
    cmd.select("its_ctr", f"mapped_chain and resi {resi_sel(contact['ctr_resis'])}")
    cmd.select("mut_site", f"mapped_chain and resi {resi_sel(contact['site_resis'])}")

    comp_raw = contact["comp_sel"].replace("refmodel", "mol")
    cmd.select("ref_obj", comp_raw)

    cmd.show("cartoon", "mapped_chain")
    if is_af:
        cmd.color("col_af_chain", "mapped_chain")
        cmd.color("col_af_low", "mapped_chain and b < 70")
        cmd.set("cartoon_transparency", 0.35, "mapped_chain")
    else:
        cmd.color("col_exp_chain", "mapped_chain")
        cmd.set("cartoon_transparency", 0.42, "mapped_chain")

    cmd.color("col_its_win", "its_win")
    cmd.set("cartoon_transparency", 0.08, "its_win")

    cmd.show("spheres", "its_ctr and name CA")
    cmd.set("sphere_scale", 0.40, "its_ctr and name CA")
    cmd.color("col_its_ctr", "its_ctr and name CA")

    cmd.show("sticks", "mut_site and not hydro")
    cmd.set("stick_radius", 0.20, "mut_site")
    cmd.color("col_mut", "mut_site")
    cmd.util.cnc("mut_site")
    cmd.show("spheres", "mut_site and name CA")
    cmd.set("sphere_scale", 0.30, "mut_site and name CA")
    cmd.color("col_mut", "mut_site and name CA")

    if is_af:
        cmd.show("sticks", "ref_obj and not hydro")
        cmd.set("stick_radius", 0.17, "ref_obj")
        cmd.color("col_af_ref", "ref_obj")
        cmd.util.cnc("ref_obj")
        cmd.show("spheres", "ref_obj and name CA")
        cmd.set("sphere_scale", 0.26, "ref_obj and name CA")
        cmd.color("col_af_ref", "ref_obj and name CA")
    else:
        if "polymer.nucleic" in comp_raw:
            cmd.show("cartoon", "ref_obj")
            cmd.color("col_lig", "ref_obj")
            cmd.set("cartoon_ring_mode", 3, "ref_obj")
            cmd.set("cartoon_ring_finder", 1, "ref_obj")
            cmd.set("cartoon_ring_color", "col_lig", "ref_obj")
            cmd.show("sticks", "ref_obj and not hydro")
            cmd.set("stick_radius", 0.13, "ref_obj")
            cmd.color("col_lig", "ref_obj")
            cmd.util.cnc("ref_obj")
        else:
            cmd.show("sticks", "ref_obj and not hydro")
            cmd.set("stick_radius", 0.21, "ref_obj")
            cmd.color("col_lig", "ref_obj")
            cmd.util.cnc("ref_obj")
            if row["reference"] == "MOO":
                cmd.show("spheres", "ref_obj and elem MO")
                cmd.set("sphere_scale", 0.35, "ref_obj and elem MO")

    if case == "L5":
        cmd.select("ctx_ict", f"mol and chain {ch} and resn ICT")
        cmd.show("sticks", "ctx_ict and not hydro")
        cmd.set("stick_radius", 0.15, "ctx_ict")
        cmd.color("col_ctx_lig", "ctx_ict")
        cmd.util.cnc("ctx_ict")

    wp = contact["win_pair"]
    sp = contact["site_pair"]
    nearest_win_resi = None
    if wp and wp["dist"] > 0.05 and wp["a_resi"] not in contact["site_resis"]:
        nearest_win_resi = wp["a_resi"]
        cmd.select("win_near", f"mapped_chain and resi {nearest_win_resi}")
        cmd.show("sticks", "win_near and not hydro")
        cmd.set("stick_radius", 0.17, "win_near")
        cmd.color("col_its_win", "win_near")
        cmd.util.cnc("win_near")

    show_site_distance = sp is not None and pd.notna(row["site_ref_A"])
    if show_site_distance:
        s1 = atom_sel("mol", sp["a_chain"], sp["a_resi"], sp["a_name"])
        s2 = atom_sel("mol", sp["b_chain"], sp["b_resi"], sp["b_name"])
        cmd.distance("d_site", s1, s2)
        cmd.hide("labels", "d_site")
        cmd.set("dash_color", "col_mut", "d_site")
    if wp and wp["dist"] > 0.05 and (not sp or wp["a_resi"] != sp["a_resi"]):
        w1 = atom_sel("mol", wp["a_chain"], wp["a_resi"], wp["a_name"])
        w2 = atom_sel("mol", wp["b_chain"], wp["b_resi"], wp["b_name"])
        cmd.distance("d_win", w1, w2)
        cmd.hide("labels", "d_win")
        cmd.set("dash_color", "col_its_win", "d_win")
    if case == "L5":
        cmd.distance("d_ict", atom_sel("mol", "A", "132", "NH2"), "mol and chain A and resn ICT and name O2")
        cmd.hide("labels", "d_ict")
        cmd.set("dash_color", "col_ctx_lig", "d_ict")

    ca_pts = get_coords("mapped_chain and name CA")
    site_pts = get_coords("mut_site and not hydro")
    ref_pts = get_coords("ref_obj and not hydro")
    win_pts = get_coords("its_win and name CA")

    site_c = site_pts.mean(axis=0)
    ref_c = ref_pts.mean(axis=0)
    if sp:
        local_ref_pt = np.array(sp["b_xyz"])
        local_site_pt = np.array(sp["a_xyz"])
    else:
        local_ref_pt = ref_c
        local_site_pt = site_c
    if wp and wp["dist"] > 0.05:
        local_win_pt = np.array(wp["a_xyz"])
    else:
        ctr_pts = get_coords("its_ctr and name CA")
        local_win_pt = ctr_pts[np.argmin(np.linalg.norm(ctr_pts - site_c, axis=1))] if len(ctr_pts) else site_c

    W_g, H_g = 900, 740
    all_g = np.vstack([ca_pts, ref_pts]) if len(ref_pts) else ca_pts
    g_center = all_g.mean(axis=0)
    _, _, vt = np.linalg.svd(all_g - g_center, full_matrices=False)
    gx, gy, gz = vt[0], vt[1], vt[2]
    pocket_vec = 0.5 * (local_site_pt + local_ref_pt) - g_center
    if np.dot(pocket_vec, gz) < 0:
        gz = -gz
        gy = -gy
    rel_g = all_g - g_center
    ext_gx = max(abs(rel_g @ gx).max(), 10.0)
    ext_gy = max(abs(rel_g @ gy).max(), 10.0)
    view_g = set_ortho_camera(g_center, gx, gy, gz, ext_gx, ext_gy, W_g, H_g, pad=1.10)
    out_g = str(work_dir / "renders" / f"{case}_global.png")
    cmd.png(out_g, width=W_g, height=H_g, ray=1)

    W_c, H_c = 1200, 820
    focus_list = [site_pts]
    if len(ref_pts) <= 60:
        focus_list.append(ref_pts)
    else:
        d_ref = np.minimum(
            np.linalg.norm(ref_pts - local_site_pt, axis=1),
            np.linalg.norm(ref_pts - local_win_pt, axis=1),
        )
        near_ref = ref_pts[d_ref < 13.0]
        focus_list.append(near_ref if len(near_ref) > 0 else ref_pts)
    if nearest_win_resi:
        wnear_pts = get_coords("win_near and not hydro")
        if len(wnear_pts):
            focus_list.append(wnear_pts)
    if case == "L5":
        ict_pts = get_coords("ctx_ict and not hydro")
        if len(ict_pts):
            focus_list.append(ict_pts)
    ctr_pts = get_coords("its_ctr and name CA")
    if len(ctr_pts):
        near_ctrs = ctr_pts[np.linalg.norm(ctr_pts - 0.5 * (local_site_pt + local_ref_pt), axis=1) < 13.0]
        if len(near_ctrs):
            focus_list.append(near_ctrs)

    focus_pts = np.vstack(focus_list)
    c_center = focus_pts.mean(axis=0)

    v_sr = local_ref_pt - local_site_pt
    if np.linalg.norm(v_sr) < 1.5:
        v_sr = ref_c - site_c
    cx = unit(v_sr)
    v_sw = local_win_pt - local_site_pt
    v_perp = v_sw - np.dot(v_sw, cx) * cx
    if np.linalg.norm(v_perp) < 1.5:
        v_perp = gy - np.dot(gy, cx) * cx
    cy = unit(v_perp)
    cz = unit(np.cross(cx, cy))
    if np.dot(pocket_vec, cz) < 0:
        cz = -cz
        cy = -cy

    rel_c = focus_pts - c_center
    ext_cx = max(abs(rel_c @ cx).max() + 2.8, 7.5)
    ext_cy = max(abs(rel_c @ cy).max() + 2.6, 6.0)
    ext_cx = min(ext_cx, 17.0)
    ext_cy = min(ext_cy, 12.0)

    cmd.set("cartoon_transparency", 0.58 if not is_af else 0.52, "mapped_chain and not its_win")
    cmd.set("cartoon_transparency", 0.12, "its_win")

    view_c = set_ortho_camera(c_center, cx, cy, cz, ext_cx, ext_cy, W_c, H_c, pad=1.22)
    out_c = str(work_dir / "renders" / f"{case}_closeup.png")
    cmd.png(out_c, width=W_c, height=H_c, ray=1)

    def collect_proj(view, W, H):
        d = {
            "site": project_point(site_c, view, W, H),
            "site_atom": project_point(local_site_pt, view, W, H),
            "ref": project_point(local_ref_pt if len(ref_pts) > 40 else ref_c, view, W, H),
            "ref_atom": project_point(local_ref_pt, view, W, H),
            "focus_box": [project_point(pt, view, W, H) for pt in focus_pts[::max(1, len(focus_pts)//25)]],
        }
        if show_site_distance:
            mid_s = 0.5 * (np.array(sp["a_xyz"]) + np.array(sp["b_xyz"]))
            d["mid_site"] = project_point(mid_s, view, W, H)
        if wp and wp["dist"] > 0.05:
            d["win_near"] = project_point(np.array(wp["a_xyz"]), view, W, H)
            mid_w = 0.5 * (np.array(wp["a_xyz"]) + np.array(wp["b_xyz"]))
            d["mid_win"] = project_point(mid_w, view, W, H)
            d["win_near_label"] = f"{wp['a_resn'].capitalize()}{wp['a_resi']}"
        if case == "L5":
            ict_pts = get_coords("ctx_ict and not hydro")
            if len(ict_pts):
                d["ict"] = project_point(ict_pts.mean(axis=0), view, W, H)
        return d

    projections[f"{case}_global"] = collect_proj(view_g, W_g, H_g)
    projections[f"{case}_closeup"] = collect_proj(view_c, W_c, H_c)
    print(f"Rendered {case:3s} ({pdb_id}, {'AF' if is_af else 'X-ray'})", flush=True)


def render_views(cases, work_dir):
    render_dir = work_dir / "renders"
    render_dir.mkdir(exist_ok=True)
    projections = {}
    for case, row in tqdm(cases.iterrows(), desc="Rendering views"):
        render_case(case, row, work_dir, projections)
    (render_dir / "projections.json").write_text(json.dumps(projections))
    return render_dir
