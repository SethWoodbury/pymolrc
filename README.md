# pymolrc

Open a protein design and its AlphaFold 3 prediction with `pymol`. Use `pymolrfd4` when you want to see which atoms RFdiffusion4-Proteina held fixed. Both launchers use the same matte cartoons, molecular palettes, and metal spheres.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/zapp-pocket-dark.png">
  <img src="docs/images/zapp-pocket-light.png" alt="ZAPP P1D1 shown as a taupe helical cartoon, followed by an enlarged view of the YYE ligand and two zinc ions in its pocket.">
</picture>

Turquoise marks the ligand carbons in YYE. In the enlarged pocket, the two lavender spheres are zinc and the orange atom is phosphorus. [Black PyMOL viewport](docs/images/zapp-pocket-dark.png) · [White ray render](docs/images/zapp-pocket-light.png)

## Open the pictured design

With PyMOL installed, run these commands from the root of this checkout. If you already have a `~/.pymolrc`, save it under a name outside PyMOL’s `.pymolrc*` search pattern first.

```sh
mkdir -p ~/.local/bin
ln -s "$PWD/.pymolrc" ~/.pymolrc
ln -s "$PWD/bin/pymolrfd4" ~/.local/bin/pymolrfd4
pymol examples/zapp_views.pml
```

The example opens on the whole fold. Type `scene pocket, recall` at the PyMOL prompt for the close-up and `scene fold, recall` to return. For your own files, use `pymol prediction.cif design.cif`. [Saved views](examples/zapp_views.pml) · [Example PDB](crystallography/example/ZAPP_P1D1_design.pdb)

The startup file reads its helpers from the checkout. If you copy it into your home directory, set `PYMOLRC_ROOT` to the checkout path (default `~/pymolrc`). The `pymolrfd4` launcher needs `~/.local/bin` on your shell’s `PATH`.

## Read an RFdiffusion4 coordinate mask

Open the design alongside a backbone-only copy with illustrative annotations. The same command works with an AF3 CIF and an annotated design CIF. Detailed inspection uses NumPy and Biopython in PyMOL’s Python environment.

```sh
pymolrfd4 crystallography/example/ZAPP_P1D1_design.pdb \
    example_pdbs/ZAPP_P1D1_backbone_masks.cif.gz -d 'set grid_mode, 1'
```

![The example backbone with three directly labeled ribbons. Ochre marks absolute coordinate targets, lilac marks an internally fixed group, and blue marks the free reference backbone.](docs/images/rfd4-coordinate-masks.png)

**Absolute** atoms have fixed positions. An **internal** group keeps its shape and can move as a unit. **Reference** atoms have free coordinates. The cartoon follows each alpha carbon. At a partially fixed residue, the small beads identify individual targets. [Download the illustrated CIF](example_pdbs/ZAPP_P1D1_backbone_masks.cif.gz)

Type `rfd4_style , coordinates, markers=all` to see every target atom, or `rfd4_style , sequence` to inspect fixed residue identities. In an ordinary PyMOL session, `rfd4_load annotated.cif, motif` opens one annotated object. [RFD4 views, named selections, and reader setup](RFD4_QUICKSTART.md)

## Compare models, choose a palette, and render

![One pocket from the same camera in three palettes. Classic pairs green ribbons with amethyst ligand carbons, Clay pairs terracotta with aqua, and Iris pairs violet with jade.](docs/images/pocket-palettes.png)

The three views use the same camera. Choose a palette by name, for example `theme clay`.

| In PyMOL | What you’ll see |
| --- | --- |
| `browse_list models.txt` | Load one file per line, then use **Page Down** and **Page Up** to step through the models individually. |
| `theme next` or `theme prev` | Browse palettes on the structures already open. **Mineral** is the taupe and turquoise pairing shown above. |
| `theme fern, gradient=on` | Shade each protein cartoon from N to C in green. Ligand carbons turn orchid. |
| `theme classic, gradient=off` | Bring back the solid green cartoon and amethyst ligand carbons. |
| `ligand_colors by_type` | Give each ligand component name a consistent carbon accent across models. Use `ligand_colors uniform` for a shared accent. |

In Mineral and Fern, hydrogen is white, nitrogen blue, oxygen red, phosphorus orange, and sulfur yellow. Metals use their PyMOL element colors. To save the current camera on white, enter `bg_white` followed by `publication_ray_trace pocket.png`. [Palette gallery and gradients](docs/COLORS.md) · [Commands for alignment, metals, and catalytic residues](docs/COMMANDS.md)

## Trajectories and crystal maps

![Three RFdiffusion3 playback frames viewed with one fixed camera. The compact cloud expands into a fold around the highlighted motif.](docs/images/rfd3-trajectory.png)

The colored alpha carbons spread out around the orange motif as the trajectory plays from noise to fold. All three frames use the same camera and scale. To play the 100-state example, start PyMOL in the checkout root and enter the commands below. [Movie quickstart](RFD3_QUICKSTART.md) · [Camera and figure recipes](docs/RFD3_FIGURES.md)

```pml
rfd3_movie example_pdbs/ZAPP_p1D1_i14_rfd3_noisy_trajectory.cif.gz, reverse=1
mplay
```

For crystallography, the checkout includes two refined ZAPP structures and their MTZ maps. Use `xtal` to superpose the subunits on the design, then `xtal_density` to inspect electron density around a selection. Type `pymolrc_help` for the full command index. [Crystal workup and example maps](crystallography/README.md)
