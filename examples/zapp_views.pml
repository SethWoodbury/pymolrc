# Open this file in PyMOL to load the bundled design.
# Recall either README camera with "scene fold, recall" or "scene pocket, recall".
python
from pathlib import Path
_zapp_pdb = Path(__script__).resolve().parents[1] / "crystallography/example/ZAPP_P1D1_design.pdb"
cmd.load(str(_zapp_pdb), "zapp")
python end
theme mineral, gradient=off
hide everything, zapp
show cartoon, zapp and polymer.protein
show sticks, zapp and resn YYE and not hydro
show spheres, zapp and elem Zn

# Look into the opening between the helices.
set_view (\
    -0.432722,  0.703765,    0.563441, \
     0.843261,  0.537007,   -0.023124, \
    -0.318846,  0.465121,   -0.825833, \
     0.000000,  0.000000, -154.597198, \
    -4.773403,  4.109163,    0.791666, \
   121.885605, 187.308792,  20.000000 )
scene fold, store

# Turn across the zinc pair so both ions and the ligand ring are visible.
hide cartoon, zapp
show sticks, zapp and polymer.protein and resi 89+92+93+133+170 and (sidechain or name CA) and not hydro
set_view (\
     0.734578,  0.381036,   0.561433, \
    -0.102434,  0.880225,  -0.463370, \
    -0.670747,  0.282872,   0.685625, \
     0.000000,  0.000000, -59.307018, \
     1.328862, -0.089724,  -0.081604, \
    46.758106, 71.855934,  20.000000 )
scene pocket, store
scene fold, recall, animate=0
