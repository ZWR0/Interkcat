load pdb/1DQX.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 149+150+151+152+153+154+155+156+157+158+159+160+161+162+163+164+165+166+167+168+169+180+181+182+183+184+185+186+187+188+189+190+198+199+200+201+202+203+204+205+206+207+208
select its_centers, mapped_chain and resi 154+155+164+185+203
select assay_position, mapped_chain and resi 155
select comparison, refmodel and chain A and resn BMP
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
