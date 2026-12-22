# ggprotein3d

Protein structures as ggplot2 layers, with genome positions mapped onto them.

- **In:** a PDB entry, an AlphaFold model or an mmCIF file, and genome or
  protein positions to place on it
- **Out:** a ggplot2 figure; the same plot ray-traced by PyMOL
  (`pymol_save()`), rendered by Mol\* (`protein3d_save()`), or interactive in
  JBrowse's [protein3d plugin](https://github.com/GMOD/jbrowse-plugin-protein3d)
  (`protein3d()`)
- **Layers:** compose with `+`, and facet, scale and theme as any ggplot

```r
# install.packages("pak")
pak::pak("GMOD/ggprotein3d")
```

## Gallery

Each title links to the figure's finding and code, in
[docs/gallery.md](docs/gallery.md) or [docs/showcase.md](docs/showcase.md).

<table>
<tr>
<td width="50%"><a href="docs/showcase.md#how-adenylate-kinase-closes-from-one-crystal"><img src="man/figures/showcase/mode-anim.webp" alt="Adenylate kinase closing and opening again along the softest mode of a spring network built from its open crystal: the orange LID and blue NMP-binding domains swing in toward the core and out again, over thin lines showing where the closed crystal holds them, while a point on the curve beside it slides from 7.1 to 4.3 angstroms and back"></a><br>How adenylate kinase closes, from one crystal</td>
<td width="50%"><a href="docs/gallery.md#pathogenic-tp53-variants-are-buried-benign-ones-on-the-surface"><img src="man/figures/gallery/clinvar-ggplot.webp" alt="1TUP drawn by ggplot2: p53 chains A, B and C in pale green, grey and lavender on an orange DNA duplex, chain B covered in red spheres for pathogenic missense variants and blue for benign ones; beside it, a box plot of each site's Cα neighbours within 10 Å, the pathogenic sites higher than the benign"></a><br>Pathogenic TP53 variants are buried, benign ones on the surface</td>
</tr>
<tr>
<td width="50%"><a href="docs/gallery.md#what-moves-when-kras-switches-on"><img src="man/figures/gallery/switch-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey, its two switch loops red where the GTP state has moved and their GDP-state positions in blue beside them, yellow spheres on G12, G13 and Q61, Q61 on the red switch II"></a><br>What moves when KRAS switches on</td>
<td width="50%"><a href="docs/genome-to-structure.md"><img src="man/figures/gapdh-linked.webp" alt="A linked figure in five lettered panels: A, GAPDH-201's gene model on chr12 with its eight coding exons numbered, exon 7 orange and the rest blue; B, phyloP across it, high over every coding exon; C, ribbons joining each coding exon's genome span to the residues it encodes, exon 7's orange ribbon covering residues 176 to 313; D, lanes along chain P marking the exon that encodes each residue and the residues that touch chains O, Q and R, most of them in the orange stretch, with the S-loop tip beside chain Q's NAD; E, the GAPDH tetramer with chain P blue and orange, chains O, Q and R green, lavender and pink, NAD as dark spheres and chain P's S-loop tip as orange spheres against chain Q's NAD"></a><br>The exon that holds GAPDH together, from genome to tetramer</td>
</tr>
</table>

## Quick start

```r
library(ggprotein3d)
library(ggplot2)

s <- alphafold_structure("P04637")   # p53
hot <- data.frame(residue = c(175, 248, 273))

p <- ggprotein(s, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  scale_colour_stepsn(colours = c("#FF7D45", "#FFDB13", "#65CBF3", "#0053D6"),
    breaks = c(50, 70, 90), limits = c(0, 100), name = "pLDDT") +
  geom_residue(data = hot, fill = "#d1007a", size = 4) +
  geom_residue_label(data = hot)

p                          # ggplot2
pymol_save(p, "p53.png")   # PyMOL
protein3d(p)               # Mol*, interactive
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">pymol_save()</th></tr>
<tr><td><img src="man/figures/gallery/plddt-ggplot.webp" alt="p53's AlphaFold model drawn by ggplot2 as a cartoon colored in pLDDT bands, dark blue in the folded DNA-binding domain and orange in the disordered termini, with R175, R248 and R273 as labelled magenta spheres"></td>
<td><img src="man/figures/gallery/plddt-pymol.webp" alt="The same plot ray-traced by PyMOL as a cartoon in the same bands and at the same angle, the three hotspots as magenta spheres"></td></tr>
</table>

## Docs

- [docs/gallery.md](docs/gallery.md): every figure, with the finding it shows
  and its code
- [docs/showcase.md](docs/showcase.md): five findings that are calculations
  over coordinates, run in R and drawn as layers: a mode of motion from one
  crystal, contacts from sequences alone, an active site from two mutation
  scans, every KRAS structure in the PDB at once, and tumour mutations that
  gather on the fold
- [docs/mapping.md](docs/mapping.md): genome positions to residues, residues
  to chains, and superposing one structure on another
- [docs/rendering.md](docs/rendering.md): PyMOL and Mol\* images, and what
  carries over from the plot to them
- [docs/hidden-surfaces.md](docs/hidden-surfaces.md): how the ggplot2 cartoon
  hides surfaces as a ray tracer does and stays vector graphics, with its
  sources
- [docs/genome-to-structure.md](docs/genome-to-structure.md): a walkthrough
  with ggjbrowse, from GAPDH's gene to its tetramer

## Academic use

Written with [NHGRI](http://genome.gov) funding as part of
[JBrowse](http://jbrowse.org). If you use this in a publication, please cite the
most recent JBrowse paper at [jbrowse.org](http://jbrowse.org).

## License

MIT. The bundled examples in `inst/extdata` are AlphaFold DB's model of p53
(AF-P04637-F1, CC BY 4.0), PDB entry 1TUP (CC0), UniProt P04637's sequence
(CC BY 4.0), and NCBI RefSeq NM_000546.6's coding exons as UCSC serves them.
