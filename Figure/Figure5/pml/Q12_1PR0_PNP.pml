# PyMOL script for Case a: E. coli PNP + Inosine (PDB 1PR0, biological assembly dimer)
# Requires ../../01_数据/01_原始数据/pdb/1PR0_dimer.pdb (Chain A = Model 1 Chain A; Chain B = adjacent Model 2 Chain A)
reinitialize
load ../../01_数据/01_原始数据/pdb/1PR0_dimer.pdb, pnp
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
set_color col_chainAdj, [0.835294, 0.874510, 0.901961]
set_color col_top1, [0.705882, 0.321569, 0.203922]
set_color col_top25, [0.258824, 0.470588, 0.623529]
set_color col_lig, [0.211765, 0.262745, 0.247059]
set_color col_lig_adj, [0.321569, 0.384314, 0.376471]

hide everything, pnp
show cartoon, pnp and polymer
color col_chainA, pnp and chain A and polymer
color col_chainAdj, pnp and chain B and polymer
set cartoon_transparency, 0.40, pnp and polymer

select nos_A, pnp and chain A and resn NOS
select nos_B, pnp and chain B and resn NOS
show sticks, nos_A or nos_B
set stick_radius, 0.21, nos_A or nos_B
color col_lig, nos_A
util.cnc nos_A
color col_lig_adj, nos_B
util.cnc nos_B

# Top 5 m2p attention residues on Chain A (Model -> PDB: G90->Gly89, R44->Arg43, G21->Gly20, C92->Cys91, S91->Ser90)
select top1_a, pnp and chain A and resi 89
select top25_a, pnp and chain A and resi 43+20+91+90
show sticks, top1_a or top25_a
color col_top1, top1_a
util.cnc top1_a
color col_top25, top25_a
util.cnc top25_a
show spheres, pnp and chain A and resi 89+20 and name CA
set sphere_scale, 0.32, pnp and chain A and resi 89+20 and name CA
color col_top1, pnp and chain A and resi 89 and name CA
color col_top25, pnp and chain A and resi 20 and name CA

distance d_s90, pnp and chain A and resi 90 and name OG, nos_A and name C8
distance d_r43, pnp and chain A and resi 43 and name NH2, nos_B and name "C4'"
set dash_color, black, d_s90
set dash_color, col_lig_adj, d_r43

orient top1_a or top25_a or nos_A or nos_B
zoom top1_a or top25_a or nos_A or nos_B, 3.2
deselect

set dash_color, gray35
hide labels, all
deselect
