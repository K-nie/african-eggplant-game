load results/game4_paralogs/_work/GAME4_with_heme.pdb, m
bg_color white
hide everything
remove solvent
remove not (polymer or resn HEM)
set ray_opaque_background, 1
set ray_shadows, 0
set depth_cue, 0
# model context: faint grey cartoon
set cartoon_transparency, 0.78
show cartoon, polymer
color grey88, polymer
# heme: orange sticks (uniform orange, incl Fe sphere)
show sticks, resn HEM
set stick_radius, 0.16, resn HEM
color orange, resn HEM
show spheres, resn HEM and elem Fe
set sphere_scale, 0.4, resn HEM and elem Fe
color orange, resn HEM and elem Fe
# 33 pocket residues (minus highlighted) as gray lines
show lines, (resi 115+134+138+141+144+189+265+294+297+298+299+301+302+305+360+369+370+371+428+429+432+433+435+436+437+438+441+444+445) and sidechain
set line_width, 1.4
color grey55, (resi 115+134+138+141+144+189+265+294+297+298+299+301+302+305+360+369+370+371+428+429+432+433+435+436+437+438+441+444+445)
# 137 & 434 (both eggplant copies differ) -> magenta sticks
show sticks, (resi 137+434) and sidechain
set stick_radius, 0.28, resi 137+434
color magenta, (resi 137+434) and elem C
# 427 & 440 (chr10 copy only) -> blue sticks
show sticks, (resi 427+440) and sidechain
set stick_radius, 0.28, resi 427+440
color marine, (resi 427+440) and elem C
orient resn HEM
turn z, 20
zoom (resn HEM or resi 137+434+427+440), 4
set antialias, 2
ray 2200, 2000
png results/game4_paralogs/_work/panelB.png, dpi=600
