# Mapping genome positions to structures

ggprotein3d maps in two steps, each from a bundled GMOD mapper: g2p_mapper
takes genome positions through a transcript's codons to protein positions, and
p2s_mapper aligns the protein to a structure's chains. [Genome to
structure](genome-to-structure.md) walks through a whole figure built this way.

`pak::pak("GMOD/ggprotein3d")` installs the Bioconductor packages these
examples use (GenomicRanges, Biostrings) as well. Running it again takes in the
latest g2p_mapper and p2s_mapper, which a daily job rebundles into the package
once they pass its checks.

## Positions

Every position in R is 1-based: genome positions as in a VCF or `GRanges`, and
protein positions as papers cite them. `residue` is a structure's author number
(`auth_seq_id`), the one a paper cites, such as R248 in 1TUP chain A, and
`ins_code` is its insertion code. `label_seq_id` is the residue's place in its
entity's full sequence, which is how Mol\* addresses it.

## From genome variants to a crystal structure

`genome_to_residue()` places genome positions on the structure in two steps:
through the transcript's codons to the protein, then through the alignment to
each chain.

```r
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
p53 <- paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tup <- pdb_structure("1TUP")                      # p53 core domains on DNA
m <- map_protein(tup, p53)                        # picks chains A, B, C over the DNA
tx <- transcript_map(ex("tp53_refseq.gff3.gz"), "NM_000546")  # GFF3, GTF, GRanges or a table

v <- genome_to_residue(
  data.frame(pos = c(7675088, 7674220, 7673802), id = c("R175H", "R248W", "R273H")),
  tx, m
)
v
#>       pos    id protein_pos codon_base aa chain residue ins_code label_seq_id plddt
#> 1 7675088 R175H         175          2  R     A     175                   82    NA
#> 2 7674220 R248W         248          2  R     A     248                  155    NA
#> 3 7673802 R273H         273          2  R     A     273                  180    NA

ggprotein(m, view = protein_view(turn = 30, tilt = 50)) +
  geom_backbone(aes(colour = chain)) +
  scale_colour_manual(
    values = c(A = "#4c72b0", B = "#9fb7d9", C = "#c5d3e8", E = "#e1a95f", F = "#d98c3a"),
    labels = c(A = "p53 A", B = "p53 B", C = "p53 C", E = "DNA E", F = "DNA F"), name = NULL
  ) +
  geom_residue(data = ~ subset(.x, !polymer), fill = "grey50", size = 2.5) +  # zinc
  geom_residue(data = v, fill = "#d1007a", size = 4, on_top = TRUE) +  # R175 is behind a strand
  geom_residue_label(aes(label = id), data = v) +
  geom_distance("A:248", "B:248")
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="../man/figures/variants-ggplot.png" alt="1TUP drawn by ggplot2: p53 chains A, B and C in dark, mid and pale blue on a DNA duplex whose strands E and F are orange, the R175H, R248W and R273H sites of chain A as labelled magenta spheres, R248 and R273 touching the DNA, and a dashed line from chain A's R248 to chain B's labelled 22.8 Å"></td>
<td><img src="../man/figures/variants-protein3d.png" alt="The same plot in the protein3d plugin: the Mol* cartoon at the same angle, chains in the plot's blues and oranges under a key of p53 A, B, C and DNA E, F, the three sites as magenta spheres against the DNA, and the distance labelled 14.32 Å"></td></tr>
</table>

The plot measures `geom_distance()` between CA atoms, 22.8 Å here. Mol\*
measures between the two residues' nearest atoms, here the tips of the two
arginines' side chains, 14.32 Å apart.

## Two structures, superposed

`superpose()` moves one structure onto another, pairing residues through the
protein both map to, so a model and a crystal pair whatever each file numbers
its residues. A list of structures draws in one plot, with a `structure` column
to color by, and `pymol_save()` and `protein3d()` draw the same plot.

```r
crystal <- pdb_structure("1TUP")
model <- alphafold_structure("P04637")
fit <- superpose(model, crystal)
#> superposed on 172 of 196 shared CA atoms, RMSD 0.41 Å

p <- ggprotein(list(`1TUP` = crystal, AlphaFold = fit), view = protein_view(chains = "A")) +
  geom_backbone(aes(colour = structure),
    data = ~ subset(.x, chain == "A" & residue %in% 94:292)) +
  scale_colour_manual(values = c(`1TUP` = "#5b9bd5", AlphaFold = "#e69f00"), name = NULL)
```

<table>
<tr><th width="33%">ggplot2</th><th width="33%">pymol_save(p)</th><th width="33%">protein3d(p)</th></tr>
<tr><td><img src="../man/figures/superpose-ggplot.png" alt="p53's DNA-binding domain twice over, drawn by ggplot2: chain A of the 1TUP crystal in blue and the same residues of the AlphaFold model in orange, lying on one another strand for strand and differing only in a few loops"></td>
<td><img src="../man/figures/superpose-pymol.png" alt="The same overlay ray-traced by PyMOL at the same angle, blue and orange cartoons interleaved"></td>
<td><img src="../man/figures/superpose-protein3d.png" alt="The same overlay in the protein3d plugin: both structures in one Mol* view, in the plot's blue and orange under a key naming 1TUP and the AlphaFold model, at the same angle"></td></tr>
</table>

- The fit leaves out the pairs that lie farthest apart and refits, as PyMOL's
  `super` does. `on` fits on chosen protein positions, such as one domain's.
- PyMOL loads each file and moves it exactly as `superpose()` did.
- The plugin superposes the structures itself, through the same protein, and
  colors each structure as the plot's discrete scale does.
- Both draw, and frame, only the chains and residues the plot's backbones draw.
- Where a strand of the model passes through the crystal's, ggplot2, PyMOL
  and the plugin each draw the nearer one at every point, so the strand is
  blue along one edge and orange along the other.
