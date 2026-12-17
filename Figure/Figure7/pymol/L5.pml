load pdb/1T0L.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 1+2+3+4+5+6+7+48+49+50+51+52+53+54+55+56+57+58+128+129+130+131+132+133+134+135+136+137+138+139+140+141+142+143+144+145+146+147
select its_centers, mapped_chain and resi 2+53+133+134+142
select assay_position, mapped_chain and resi 132
select comparison, refmodel and chain A and resn NAP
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
