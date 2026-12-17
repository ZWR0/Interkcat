load pdb/1DGP.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 235+236+237+238+239+240+241+242+243+244+245+246+247+248+249+250+251+252+253+254+322+323+324+325+326+327+328+329+330+331+332+333+334+335+336+337+338
select its_centers, mapped_chain and resi 240+249+327+329+337
select assay_position, mapped_chain and resi 252
select comparison, refmodel and chain A and resn FOF+FOH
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
