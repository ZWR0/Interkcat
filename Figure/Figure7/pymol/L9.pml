load pdb/5BXC.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 138+139+140+141+142+143+144+145+146+147+148+149+150+151+152+153+154+155+209+210+211+212+213+214+215+216+217+218+219+221+222+223+224+225+226+227+228+229+230+231
select its_centers, mapped_chain and resi 143+144+150+214+226
select assay_position, mapped_chain and resi 188
select comparison, refmodel and chain A and resn UDP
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
