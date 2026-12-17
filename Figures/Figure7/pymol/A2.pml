load pdb/4HI1.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 29+30+31+32+33+34+35+36+37+38+39+40+41+42+43+44+45+46+47+48+49+64+65+66+67+68+69+70+71+72+73+74+75+76
select its_centers, mapped_chain and resi 34+36+44+69+71
select assay_position, mapped_chain and resi 20
select comparison, refmodel and chain A and resn MOO
bg_color white
show cartoon, mapped_chain
color gray80, mapped_chain
color teal, its_region
show spheres, its_centers and name CA
set sphere_scale, 0.45
color orange, its_centers
show sticks, comparison
color violet, comparison
show sticks, assay_position
color raspberry, assay_position
label assay_position and name CA, "%s%s" % (resn,resi)
set label_color, black
set label_size, 18
deselect
orient mapped_chain
scene overview, store
zoom (comparison or assay_position), 5
scene detail, store
scene overview, recall
