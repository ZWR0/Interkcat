load pdb/AF_Q9NQW5.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 271+272+273+274+275+276+277+278+279+280+281+286+287+288+289+290+291+292+293+294+295+296+297+298+315+316+317+318+319+320+321+322+323+324+325+352+353+354+355+356
select its_centers, mapped_chain and resi 276+291+293+320
select assay_position, mapped_chain and resi 357
select comparison, mapped_chain and resi 289+312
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
