load pdb/3FA3.pdb, refmodel
hide everything, refmodel
select mapped_chain, refmodel and polymer.protein and chain A
select its_region, mapped_chain and resi 20+21+22+23+24+25+26+27+28+29+30+112+113+114+115+116+117+118+119+120+121+122+123+124+125+126+127+128+129+158+159+160+161+162+163+164+165+166+167+168
select its_centers, mapped_chain and resi 25+117+118+124+163
select assay_position, mapped_chain and resi 44
select comparison, refmodel and chain A and resn OAF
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
