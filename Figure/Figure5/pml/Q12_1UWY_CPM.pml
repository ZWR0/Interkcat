# PyMOL script for Case c: Human CPM + Catalytic Zn2+ (PDB 1UWY; peptide substrate unresolved)
reinitialize
load ../../01_数据/01_原始数据/pdb/1UWY.pdb, cpm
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
set_color col_zn, [0.211765, 0.262745, 0.247059]

hide everything, cpm
show cartoon, cpm and chain A and polymer
color col_chainA, cpm and chain A and polymer
set cartoon_transparency, 0.45, cpm and chain A and polymer

select zn, cpm and chain A and resi 501 and elem Zn
show spheres, zn
color col_zn, zn
set sphere_scale, 0.52, zn

# Top 5 m2p attention residues (Model -> PDB: N126->Asn109, R144->Arg127, N153->Asn136, E91->Glu74, H190->His173)
select top1_c, cpm and chain A and resi 109
select top25_c, cpm and chain A and resi 127+136+74+173
show sticks, top1_c or top25_c
color col_top1, top1_c
util.cnc top1_c
color col_top25, top25_c
util.cnc top25_c

distance d_h173, cpm and chain A and resi 173 and name ND1, zn
distance d_r127, cpm and chain A and resi 127 and name NH2, zn
set dash_color, black, d_h173
set dash_color, gray40, d_r127

orient zn or (cpm and chain A and resi 109+127+136+173)
zoom zn or (cpm and chain A and resi 109+127+136+173), 3.0
deselect

set dash_color, gray35
hide labels, all
deselect
