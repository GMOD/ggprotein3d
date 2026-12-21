# ggprotein3d

Genome, protein and 3D structure coordinates in R, and protein structures drawn
with ggplot2. A plot can also open in the
[protein3d plugin](https://github.com/GMOD/jbrowse-plugin-protein3d)'s Mol\*
view.

- **Mapping:** genome position → codon → protein residue → residue of a
  structure's chain, with the [g2p_mapper](https://github.com/GMOD/g2p_mapper)
  and [p2s_mapper](https://github.com/GMOD/p2s_mapper) libraries the plugin
  uses, run in V8. Any GFF3-style transcript works, on either strand, with CDS
  phase and introns that split a codon.
- **Structures:** picks the chain of a PDB entry or AlphaFold model that is your
  protein, skipping DNA, partner proteins and tags, and numbers residues as Mol\*
  does.
- **ggplot2:** `ggprotein()` projects a structure onto the page, and
  `geom_backbone()`, `geom_residue()`, `geom_residue_label()` and
  `geom_distance()` draw it. Each layer takes `aes()` mappings and ggplot2's
  scales.
- **3D:** `protein3d()` compiles the same plot into a ProteinView session spec
  and opens it in JBrowse Web. The colour scale, residue marks, labels,
  distances and viewing angle all carry over.

```r
remotes::install_github("GMOD/ggprotein3d")
```

## A structure by pLDDT, with marked residues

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
  geom_residue_label(data = hot)
p             # the ggplot
protein3d(p)  # the same plot in Mol*
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="man/figures/plddt-ggplot.png" alt="The AlphaFold model of p53 drawn by ggplot2 as a tube colored by pLDDT, yellow in the folded DNA-binding domain and purple in the disordered loops, with R175 as an orange sphere and R248 and R273 as magenta ones, each labelled"></td>
<td><img src="man/figures/plddt-protein3d.png" alt="The same plot opened in the protein3d plugin: a Mol* cartoon at the same angle and in the same viridis colors, its key reading pLDDT 32.8 to 98.7, and the three residues as spheres under a Marks key of structural and contact"></td></tr>
</table>

## From genome variants to a crystal structure

`genome_to_residue()` places genome positions on the structure in two steps:
through the transcript's codons to the protein, then through the alignment to
each chain.

```r
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
p53 <- paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tup <- pdb_structure("1TUP")                      # p53 core domains on DNA
m <- map_protein(tup, p53)                        # picks chains A, B, C over the DNA
tx <- transcript_map(read.csv(ex("NM_000546.6.cds.csv")))  # or a GRanges of CDS parts

v <- genome_to_residue(
  data.frame(pos = c(7675088, 7674220, 7673802), id = c("R175H", "R248W", "R273H")),
  tx, m
)
v
#>       pos    id protein_pos codon_base aa chain residue label_seq_id plddt
#> 1 7675088 R175H         175          2  R     A     175           82    NA
#> 2 7674220 R248W         248          2  R     A     248          155    NA
#> 3 7673802 R273H         273          2  R     A     273          180    NA

ggprotein(m, view = protein_view(turn = 30, tilt = 50)) +
  geom_backbone(aes(colour = chain)) +
  geom_residue(data = ~ subset(.x, !polymer), fill = "grey50", size = 2.5) +  # zinc
  geom_residue(data = v, fill = "#d1007a", size = 4) +
  geom_residue_label(aes(label = id), data = v) +
  geom_distance("A:248", "B:248")
```

<table>
<tr><th width="50%">ggplot2</th><th width="50%">protein3d(p)</th></tr>
<tr><td><img src="man/figures/variants-ggplot.png" alt="1TUP drawn by ggplot2: three p53 chains in shades of blue on a DNA duplex in orange, the R175H, R248W and R273H sites of chain A as labelled magenta spheres, R248 and R273 touching the DNA, and a dashed distance from chain A's R248 to chain B's"></td>
<td><img src="man/figures/variants-protein3d.png" alt="The same plot in the protein3d plugin: the Mol* cartoon at the same angle, chains colored as in the plot under a key of p53 A, B, C and DNA E, F, and the three sites as magenta spheres against the DNA"></td></tr>
</table>

## What carries over to 3D

| ggplot2                                              | protein3d view                                                                                          |
| ---------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `geom_backbone(aes(colour = plddt))`, `chain`, `b_factor`, `residue_name` | `encoding.color` on the plugin's own field, every chain                                                |
| `geom_backbone(aes(colour = <your column>))`         | a `transform` lookup keyed by protein position, then `encoding.color` on it: the mapped protein's chains |
| continuous, binned, discrete colour scale            | `linear` (or `log`) ramp sampled from the scale, `threshold` at its breaks, `ordinal` with its labels    |
| `geom_residue()`                                     | a sphere or stick mark per residue, its fill, size and key name                                         |
| `geom_residue_label()`                               | a text mark                                                                                             |
| `geom_distance()`                                    | a distance measurement                                                                                  |
| `protein_view()`                                     | the camera                                                                                              |

Other layers draw only in the ggplot. `protein3d_spec()` returns the spec as a
list, and `protein3d_url()` returns the link. The spec goes in the link's
`#fragment`, which no server reads, so a long spec or a local structure file
sent inline does not hit a URL length limit.

## Positions

Every position in R is 1-based: genome positions as in a VCF or `GRanges`, and
protein positions as papers cite them. `residue` is a structure's author number
(`auth_seq_id`), the one a paper cites, such as R248 in 1TUP chain A.
`label_seq_id` is the residue's place in its entity's full sequence, which is
how Mol\* addresses it.
