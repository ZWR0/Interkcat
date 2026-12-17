load pdb/AF_Q0ZIF5.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 271+272+273+274+275+276+277+278+279+280+281+282+283+284+285+345+346+347+348+349+350+351+352+353+354+355
select its_centers, mapped_chain and resi 276+277+278+280+350
select assay_position, mapped_chain and resi 520
select comparison, mapped_chain and resi 322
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
