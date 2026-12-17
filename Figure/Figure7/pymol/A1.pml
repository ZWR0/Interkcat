load pdb/2IX1.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 28+29+30+31+32+33+34+35+36+37+38+188+189+190+191+192+193+194+195+196+197+198+199+200+201+202+203+204+205+206+207+499+500+501+502+503+504+505+506+507+508+509
select its_centers, mapped_chain and resi 33+193+201+202+504
select assay_position, mapped_chain and resi 542
select comparison, refmodel and chain B and polymer.nucleic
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
