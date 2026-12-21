# ggprotein3d

Draw protein structures with ggplot2, and map genome positions onto them.

- Map genome positions to protein residues and to PDB or AlphaFold structures.
- Draw structures as ggplot2 layers.
- Render the same plot in PyMOL or Mol\*, or view it in JBrowse's [protein3d plugin](https://github.com/GMOD/jbrowse-plugin-protein3d).

```r
# install.packages("pak")
pak::pak("GMOD/ggprotein3d")
```

pak installs the Bioconductor packages some examples use (GenomicRanges,
Biostrings) as well. Running `pak::pak("GMOD/ggprotein3d")` again takes in the
latest g2p_mapper and p2s_mapper, which a daily job rebundles into the package
once they pass its checks.

## Gallery

More in [docs/gallery.md](docs/gallery.md), each figure with its finding and its code.

<table>
<tr><td colspan="3"><a href="docs/gallery.md#clinvars-tp53-variants-in-one-panel-per-significance"><img src="man/figures/gallery/facets-ggplot.webp" alt="Three facets of p53's AlphaFold model, one per ClinVar class: red pathogenic spheres pack the DNA-binding domain, blue benign ones line the disordered tails, and variants of uncertain significance fall on both"></a><br><b>Facets</b>: ClinVar's TP53 variants in one panel per significance, from <code>facet_wrap(~ class)</code></td></tr>
<tr>
<td width="33%"><a href="docs/gallery.md#pathogenic-tp53-variants-are-buried-benign-ones-on-the-surface"><img src="man/figures/gallery/clinvar-ggplot.webp" alt="1TUP drawn by ggplot2: p53 chains A, B and C in pale green, grey and lavender on an orange DNA duplex, chain B covered in red spheres for pathogenic missense variants and blue for benign ones; beside it, a box plot of each site's Cα neighbours within 10 Å, the pathogenic sites higher than the benign"></a><br>Pathogenic TP53 variants are buried, benign ones on the surface</td>
<td width="33%"><a href="docs/gallery.md#what-moves-when-kras-switches-on"><img src="man/figures/gallery/switch-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey, its two switch loops red where the GTP state has moved and their GDP-state positions in blue beside them, yellow spheres on G12, G13 and Q61, Q61 on the red switch II"></a><br>What moves when KRAS switches on</td>
<td width="33%"><a href="docs/genome-to-structure.md"><img src="man/figures/gapdh-linked.webp" alt="A linked figure in five lettered panels: A, GAPDH-201's gene model on chr12 with its eight coding exons numbered, exon 7 orange and the rest blue; B, phyloP across it, high over every coding exon; C, ribbons joining each coding exon's genome span to the residues it encodes, exon 7's orange ribbon covering residues 176 to 313; D, lanes along chain P marking the exon that encodes each residue and the residues that touch chains O, Q and R, most of them in the orange stretch, with the S-loop tip beside chain Q's NAD; E, the GAPDH tetramer with chain P blue and orange, chains O, Q and R green, lavender and pink, NAD as dark spheres and chain P's S-loop tip as orange spheres against chain Q's NAD"></a><br>The exon that holds GAPDH together, from genome tracks to the tetramer</td>
</tr>
</table>

## Example

```r
library(ggprotein3d)
library(ggplot2)

s <- alphafold_structure("P04637")   # p53's AlphaFold model
hot <- data.frame(residue = c(175, 248, 273))

p <- ggprotein(s, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  geom_residue(data = hot, fill = "#d1007a", size = 4) +
  geom_residue_label(data = hot)

p                          # the ggplot
pymol_save(p, "p53.png")   # the same plot, ray-traced by PyMOL
protein3d(p)               # the same plot, interactive in Mol*
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">pymol_save()</th></tr>
<tr><td><img src="man/figures/gallery/plddt-ggplot.webp" alt="p53's AlphaFold model drawn by ggplot2 as a cartoon colored in pLDDT bands, dark blue in the folded DNA-binding domain and orange in the disordered termini, with R175, R248 and R273 as labelled magenta spheres"></td>
<td><img src="man/figures/gallery/plddt-pymol.webp" alt="The same plot ray-traced by PyMOL as a cartoon in the same bands and at the same angle, the three hotspots as magenta spheres"></td></tr>
</table>

The gallery's version bins pLDDT into AlphaFold DB's bands with
`scale_colour_stepsn()`.

## Documentation

- [Gallery](docs/gallery.md): every figure, with the finding it shows
- [Mapping](docs/mapping.md): genome positions to residues, residues to
  chains, and one structure superposed on another
- [Rendering](docs/rendering.md): `ggsave()`, `pymol_save()`,
  `protein3d_save()` and `protein3d()`, and what carries over from the plot to
  PyMOL and Mol\*
- [Genome to structure](docs/genome-to-structure.md): a walkthrough with
  ggjbrowse, from GAPDH's gene to its tetramer

## Data

The bundled examples in `inst/extdata` are the AlphaFold DB model of p53
(AF-P04637-F1, CC BY 4.0), PDB entry 1TUP (CC0), UniProt P04637's sequence
(CC BY 4.0), and NCBI RefSeq NM_000546.6's coding exons as UCSC serves them.
