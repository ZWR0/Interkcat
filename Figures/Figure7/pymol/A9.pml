load pdb/6GKV.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 134+135+136+137+138+139+140+141+142+143+144+255+256+257+258+259+260+261+262+263+264+265+300+301+302+303+304+305+306+307+308+309+310+311+312+313+314+315+316+317+318+319+320+321+322+323
select its_centers, mapped_chain and resi 139+260+305+316+318
select assay_position, mapped_chain and resi 204
select comparison, refmodel and chain A and resn F2W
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
