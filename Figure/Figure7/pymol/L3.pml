load pdb/AF_Q99042.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 5+6+7+8+9+10+11+12+13+14+15+190+191+192+193+194+195+196+197+198+199+200+205+206+207+208+209+210+211+212+213+214+215+216+217+218+219+220+221+325+326+327+328+329+330+331+332+333+334+335
select its_centers, mapped_chain and resi 10+195+210+216+330
select assay_position, mapped_chain and resi 206
select comparison, mapped_chain and resi 9+44+48+50+171+302+329+332+333+334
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
