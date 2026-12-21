# From genome to structure: the exon that holds GAPDH together

GAPDH works as a tetramer. This walkthrough follows its gene from chr12 to the
1U8F crystal structure and asks which exons encode the parts of each subunit
that touch the others. Each step uses a different tool:

- [ggjbrowse](https://github.com/GMOD/ggjbrowse) reads the genome: the GENCODE
  gene models, the phyloP bigWig and the hg38 sequence, through JBrowse's own
  data engine
- g2p_mapper (`transcript_map()`) gives every codon of the MANE transcript its
  three genome positions, so each residue knows the exon that encodes it, and
  the transcript translates from the genome itself (`translate_transcript()`)
- p2s_mapper (`map_protein()`) finds that protein in PDB 1U8F's four chains and
  numbers each residue as the crystal does

The whole script is [tools/demo-gapdh.R](../tools/demo-gapdh.R). It runs on
data installed with ggjbrowse, apart from 1U8F, which it fetches from RCSB.

<p align="center"><img src="../man/figures/gapdh-linked.webp" width="80%" alt="A linked figure in five lettered panels: A, GAPDH-201's gene model on chr12 with its eight coding exons numbered, exon 7 orange and the rest blue; B, phyloP across it, high over every coding exon; C, ribbons joining each coding exon's genome span to the residues it encodes, exon 7's orange ribbon covering residues 176 to 313; D, lanes along chain P marking the exon that encodes each residue and the residues that touch chains O, Q and R, most of them in the orange stretch, with the S-loop tip beside chain Q's NAD; E, the GAPDH tetramer with chain P blue and orange, chains O, Q and R green, lavender and pink, NAD as dark spheres and chain P's S-loop tip as orange spheres against chain Q's NAD"></p>

One pair of colours runs through the figure: orange for exon 7 and the residues
it encodes, blue for the other seven coding exons. On the structure, chain P
carries that pair and chains O, Q and R each have their own colour, which
panel D's contact lanes reuse.

## 1. Read the genome with ggjbrowse

```r
library(ggjbrowse)
e <- function(f) system.file("extdata", f, package = "ggjbrowse")
region <- "chr12:6,534,201-6,538,700"

genes <- jbrowse_features(e("gapdh_gencode.gff3.gz"), region)
conservation <- jbrowse_wiggle(e("gapdh_phylop100way.bw"), region, width = 4500)  # a bin per base
dna <- jbrowse_sequence(e("gapdh_hg38.fa.gz"), region)
```

## 2. Codons and exons, by g2p_mapper

`transcript_map()` reads the MANE Select transcript's CDS parts from the
GFF3, phase included, by its id:

```r
tx <- transcript_map(e("gapdh_gencode.gff3.gz"), "ENST00000229239")
tx
#> <transcript_map> chr12 +, 336 codons, 6,534,833-6,538,170
```

`tx$codons` has a row per coding base: its protein position, its place in the
codon, and its genome position. `translate_transcript()` reads those bases off
the genome and translates them. The result matches UniProt P04406 letter for
letter:

```r
start <- conservation$regions$start  # the region's 0-based start
protein <- sub("\\*$", "", translate_transcript(tx, dna, start = start + 1))
```

The same rows give each residue its exon. A codon split across a junction goes
to the exon that holds its first base:

```r
cds <- read_cds(e("gapdh_gencode.gff3.gz"), "ENST00000229239")
first <- tx$codons[tx$codons$codon_base == 1 & tx$codons$protein_pos <= nchar(protein), ]
residues <- data.frame(protein_pos = first$protein_pos, exon = findInterval(first$pos, cds$start))
aggregate(protein_pos ~ exon, residues, range)
#>   exon protein_pos.1 protein_pos.2
#> 1    1             1            10
#> 2    2            11            43
#> 3    3            44            79
#> 4    4            80           109
#> 5    5           110           148
#> 6    6           149           175
#> 7    7           176           313
#> 8    8           314           335
```

Exon 7 is GAPDH's largest coding exon, 413 bases, and encodes residues 176-313,
most of the catalytic domain. Exons 1-5 encode the NAD-binding domain, exon 6
the stretch with the catalytic C152, and exon 8 the C-terminal helix that packs
back against the NAD.

## 3. The structure, by p2s_mapper

```r
gapdh <- pdb_structure("1U8F")
m <- map_protein(gapdh, protein)
m
#> <protein_mapping> entity 1 (chains O,P,Q,R): 100% identity over 335 of 335 structure residues
protein_to_residue(m, c(1, 2, 3, 152), chain = "P")
#>   protein_pos chain residue ins_code label_seq_id
#> 1           1     P      NA     <NA>            1
#> 2           2     P      NA     <NA>            2
#> 3           3     P       3                     3
#> 4         152     P     152                   152
```

The crystal doesn't resolve M1 or G2, so those positions map to no residue.
`protein_pos` joins the per-residue table to the structure. The script colours
chain P by exon and gives each other chain its own colour:

```r
residues$part <- ifelse(residues$exon == 7, "exon 7", "exons 1-6, 8")
by_part <- function(d) {
  d <- merge(d, residues, all.x = TRUE)
  d$colour_by <- ifelse(d$chain == "P", d$part, paste("chain", d$chain))
  d
}
structure_plot <- ggprotein(m, view = protein_view(turn = 60, tilt = -60)) +
  geom_backbone(aes(colour = colour_by), data = by_part) +
  scale_colour_manual(values = c("exons 1-6, 8" = "#3466a8", "exon 7" = "#e8702a",
    "chain O" = "#7cbf8a", "chain Q" = "#ad94d6", "chain R" = "#e996b8"), name = NULL) +
  geom_residue(data = ~ subset(.x, residue_name == "NAD"), fill = "grey15", size = 3) +
  geom_residue(data = data.frame(chain = "P", residue = 188:191), fill = "#e8702a", size = 3.2)

pymol_save(structure_plot, "gapdh.png")
```

<p align="center"><img src="../man/figures/gapdh-pymol.webp" width="70%" alt="The tetramer ray-traced by PyMOL: chain P blue with its exon-7 domain orange, chains O, Q and R green, lavender and pink, the three NAD as dark spheres and chain P's S-loop tip as orange spheres reaching chain Q's NAD"></p>

## 4. What exon 7 holds

The residue table has each residue's coordinates beside its exon, so the
contacts between chains take a few lines. A residue of chain P touches another
chain when its CA lies within 8 Å of one of that chain's:

```r
r <- structure_residues(gapdh, m)
p <- r[r$chain == "P" & r$polymer, ]
near <- function(a, b, cutoff) {
  d <- sqrt(outer(a$x, b$x, "-")^2 + outer(a$y, b$y, "-")^2 + outer(a$z, b$z, "-")^2)
  apply(d, 1, min) < cutoff
}
others <- r[r$chain != "P" & r$polymer, ]
interface <- p$protein_pos[near(p, others, 8)]
length(interface)
#> [1] 63
table(residues$exon[residues$protein_pos %in% interface] == 7)
#> FALSE  TRUE
#>    14    49
```

Exon 7 encodes 138 of the 335 residues, 41% of the chain, but 49 of the 63
that touch another subunit. Most of chain P's contacts with chain O, and the
S-loop's with chain Q, come from exon 7. The S-loop's tip comes closest to
chain Q's NAD:

```r
nad_q <- r[r$chain == "Q" & r$residue_name == "NAD", ]
p$protein_pos[near(p, nad_q, 12)]
#> [1] 188 189 190 191
```

Residues 188-191 (VDGP) come within 4.5 Å of the ribose and phosphate of the
adenosine half of the NAD that chain Q binds, and chain Q's S-loop does the
same for chain P's. Each subunit's
cofactor site is completed by a neighbour, and the stretch that reaches across
is encoded by exon 7.

Conservation alone wouldn't point to exon 7. phyloP is high over all eight
coding exons (panel B), and exon 7's median per base, 5.3, sits within the
5.0-7.0 of exons 2-8.

## 5. The ribbons

The ribbons between the genome and the protein come from the codon table too:
each CDS part's genome span, joined to the lowest and highest protein position
among its codons. The protein axis is drawn across the same width as the
genome, so patchwork can stack the gene model, the tracks, the ribbons, the
per-residue lanes and the structure in one figure, lettered A to E.
