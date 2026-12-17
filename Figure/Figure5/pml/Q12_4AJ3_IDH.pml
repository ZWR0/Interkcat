# PyMOL script for Case b: E. coli IDH + NADP+ (PDB 4AJ3)
reinitialize
load ../../01_数据/01_原始数据/pdb/4AJ3.pdb, idh
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set depth_cue, 0
set antialias, 2
set ray_shadows, 0
set ambient, 0.48
set direct, 0.55
set spec_reflect, 0.22
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set stick_radius, 0.18
set dash_radius, 0.055
set dash_gap, 0.25
set dash_length, 0.20

set_color col_chainA, [0.725490, 0.756863, 0.780392]
set_color col_top1, [0.705882, 0.321569, 0.203922]
set_color col_top25, [0.258824, 0.470588, 0.623529]
set_color col_lig, [0.211765, 0.262745, 0.247059]

hide everything, idh
show cartoon, idh and chain A and polymer
color col_chainA, idh and chain A and polymer
set cartoon_transparency, 0.45, idh and chain A and polymer

select nap, idh and chain A and resn NAP
show sticks, nap
set stick_radius, 0.20, nap
color col_lig, nap
util.cnc nap

# Top 5 m2p attention residues (Model == PDB: Asn115, Arg61, Arg112, Gly38, Arg129)
select top1_b, idh and chain A and resi 115
select top25_b, idh and chain A and resi 61+112+38+129
show sticks, top1_b or top25_b
color col_top1, top1_b
util.cnc top1_b
color col_top25, top25_b
util.cnc top25_b
show spheres, idh and chain A and resi 38 and name CA
set sphere_scale, 0.30, idh and chain A and resi 38 and name CA
color col_top25, idh and chain A and resi 38 and name CA

orient nap or (idh and chain A and resi 115+129+38+112)
zoom nap or (idh and chain A and resi 115+129+38+112), 2.5
deselect

distance d_n115, idh and chain A and resi 115 and name ND2, nap and name O7N
distance d_r129, idh and chain A and resi 129 and name NH2, nap and name N7N

set dash_color, gray35
hide labels, all
deselect
