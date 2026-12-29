# Rendering: ggplot2, PyMOL and Mol*

One plot draws three ways: as ggplot2's own vector drawing, ray-traced by
PyMOL with `pymol_save()`, and in Mol* through JBrowse's
[protein3d plugin](https://github.com/GMOD/jbrowse-plugin-protein3d), as an
image with `protein3d_save()` or interactive with `protein3d()`.

## One plot, three renderers

```r
library(ggprotein3d)
library(ggplot2)

s <- alphafold_structure("P04637")
hot <- data.frame(residue = c(175, 248, 273), kind = c("structural", "contact", "contact"))

p <- ggprotein(s, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  scale_colour_viridis_c(name = "pLDDT") +
  geom_residue(aes(fill = kind), data = hot, size = 4) +
  scale_fill_manual(values = c(structural = "#e69f00", contact = "#d1007a"), name = NULL) +
  geom_residue_label(data = hot, nudge_x = c(6, -9, -6), nudge_y = c(5, 4, -6))

p                                  # the ggplot
pymol_save(p, "p53.png")           # ray-traced by PyMOL
protein3d_save(p, "p53-molstar.png", occlusion = TRUE)  # rendered by Mol*
protein3d(p)                       # interactive, in Mol*
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="../man/figures/plddt-ggplot.png" alt="The AlphaFold model of p53 drawn by ggplot2 as a cartoon colored by pLDDT, yellow in the folded DNA-binding domain and purple in the disordered loops, with R175 as an orange sphere and R248 and R273 as magenta ones, each labelled"></td>
<td><img src="../man/figures/plddt-protein3d.png" alt="The same plot opened in the protein3d plugin: a Mol* cartoon at the same angle and in the same viridis colors, its key reading pLDDT 32.8 to 98.7, and the three residues as spheres under a Marks key of structural and contact"></td></tr>
</table>

## Static images

| function            | what it draws                                                                                                    | needs                                                                      |
| ------------------- | ---------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------- |
| `ggsave(p)`         | ggplot2's own drawing: a cartoon through each residue's CA, helices and strands as the file records them, as PDF, SVG or PNG | nothing more                                                         |
| `pymol_save(p)`     | a PyMOL cartoon (helices, sheets, ligands as sticks), ray-traced headless, as PNG                                | `pip install pymol-open-source`, or `options(ggprotein3d.pymol = <path>)`  |
| `protein3d_save(p)` | the protein3d plugin's Mol\* cartoon, from Mol\*'s own image export in headless Chrome, as PNG                   | chromote and Chrome                                                        |

The ggplot is vector graphics, so it composes with other plots (patchwork,
facets of a residue table) and scales to any size. The PyMOL and Mol\* images
are the cartoons structural biologists expect, from the same plot.

`geom_backbone()` paints its cartoon as flat polygons: a tube, an oval helix,
a box strand and a plate for each nucleic acid base, lit as PyMOL lights them. When the plot is drawn, the layer
ray-casts the cartoon into an image with 0.1 mm pixels (`sampling`) and reads
from it which polygons show and the order to paint them in. Two polygons that
pass through each other are each cut along the line they meet on, so two
superposed chains interleave as they do in PyMOL and Mol\*, and a hidden
polygon is left out of the file. `geom_residue()`'s spheres are sorted with
the cartoon's polygons, so a helix hides a sphere behind it, unless the layer
has `on_top = TRUE`. The cartoon is built again each time the plot
is drawn, in about a second for a protein of 400 residues.
[hidden-surfaces.md](hidden-surfaces.md) describes the method, what it is
checked against and its limits.

`pymol_script(p)` returns the PyMOL script, if you want to adjust it by hand. It
sets each residue's colour from the plot's scale, so the PyMOL image matches the
ggplot exactly, censored values and `na.value` included. `protein3d_save()`
takes `protein3d_spec()`'s options, such as `occlusion = TRUE` or
`surface = 0.4`. Where the system forbids Chrome's sandbox, as Ubuntu 23.10 and
later do for a Chrome outside a package, set
`options(ggprotein3d.chrome_args = c("--no-sandbox", "--enable-unsafe-swiftshader"))`.

## What carries over to 3D

| ggplot2                                              | protein3d view and PyMOL                                                                                |
| ---------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `geom_backbone(aes(colour = plddt))`, `chain`, `b_factor`, `residue`, `residue_name` | `encoding.color` on the plugin's own field, every chain                                    |
| any colouring of one colour to a chain, or to each of several structures | `encoding.color` on the plugin's `chain` or `structure`                                                |
| `geom_backbone(aes(colour = <your column>))`         | a `transform` lookup, then `encoding.color` on it: keyed by protein position where copies of the protein are coloured alike and other chains not at all, else by site, `A:248`. PyMOL colours every residue the column covers |
| continuous, binned, discrete colour scale            | `linear` (or `log`) ramp sampled from the scale, `threshold` at its breaks, `ordinal` with its labels    |
| `geom_residue()`                                     | a sphere or stick mark per residue, with its fill, size and key name; sticks in the ggplot too. PyMOL draws its `alpha`; the plugin's marks are opaque and at most three times the default size |
| `geom_residue_label()`                               | a text mark                                                                                             |
| `geom_distance()`                                    | a distance measurement                                                                                  |
| `protein_view()`                                     | the camera                                                                                              |

Both draw every chain in the file, as the ggplot does, and a facetted plot as
one picture of every panel's marks.

Other layers draw only in the ggplot. `protein3d_spec()` returns the spec as a
list, and `protein3d_url()` returns the link. The spec goes in the link's
`#fragment`, which no server reads, so a long spec or a local structure file
sent inline does not hit a URL length limit.
