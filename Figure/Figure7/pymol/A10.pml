load pdb/5DN9.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 21+22+23+24+25+26+27+28+29+30+31+32+33+89+90+91+92+93+94+95+96+97+98+99+191+192+193+194+195+196+197+198+199+200+201+205+206+207+208+209+210+211+212+213+214+215
select its_centers, mapped_chain and resi 26+28+94+196+210
select assay_position, mapped_chain and resi 195
select comparison, refmodel and chain A and resn NAD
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
