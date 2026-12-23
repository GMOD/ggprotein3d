# From genome to structure: the exon PKM swaps

Pyruvate kinase M comes in two forms, and a cell makes one or the other by
splicing in exon 9 (M1) or exon 10 (M2). The two exons are the same length and
encode the same stretch of the protein, so the forms differ there and nowhere
else. They behave differently: M1 is always active, and M2 is activated by
fructose 1,6-bisphosphate ([Morgan et al.
2013](https://doi.org/10.1073/pnas.1217157110)). This walkthrough goes from the
exons on chr15 to the residues they encode, and asks where those lie on the
enzyme. Each step uses a different tool:

- [ggjbrowse](https://github.com/GMOD/ggjbrowse) reads the genome: the hg38
  sequence and GTEx's RNA-seq coverage, through JBrowse's own data engine
- g2p_mapper (`transcript_map()`) gives every codon its three genome positions,
  so each exon knows its residues (`coding_exons()`)
- p2s_mapper (`map_protein()`) finds the protein in PDB 3SRD's four chains

The whole script is [tools/demo-pkm.R](../tools/demo-pkm.R). It reads its data
from UCSC and RCSB.

<p align="center"><img src="../man/figures/pkm-linked.webp" width="80%" alt="A linked figure in six lettered panels: A, PKM's exons 8 to 11 on chr15, exon 9 purple and exon 10 orange; B, RNA-seq coverage in skeletal muscle, high over exons 8, 9 and 11 and almost none over exon 10; C, the same in cultured fibroblasts, with exon 10 covered and exon 9 almost bare; D, 54 GTEx tissues placed by exon 9's share of the two, fibroblasts and lung low, heart in between, brain cortex and muscle high; E, lanes along the protein marking where M1 and M2 differ and which residues touch chain B, chain C and the activator, the shaded exon 10 stretch holding all the differences and most of chain B's contacts; F, the PKM2 tetramer with chain A blue and its exon 10 stretch orange against green chain B, chains C and D pale blue and pink, K433 an orange sphere beside the dark activator"></p>

Orange is exon 10 and the residues it encodes, in every panel.

## 1. The two transcripts

`transcript_map()` takes a transcript's CDS parts. UCSC's RefSeq table has both:

```r
library(ggprotein3d)
refseq <- jsonlite::fromJSON(paste0("https://api.genome.ucsc.edu/getData/track?genome=hg38;",
  "track=ncbiRefSeqCurated;chrom=chr15;start=72195000;end=72235000"))$ncbiRefSeqCurated
ends <- function(x) as.integer(strsplit(x, ",")[[1]])
transcript <- function(name) {
  t <- refseq[startsWith(refseq$name, name), ]
  start <- pmax(ends(t$exonStarts) + 1, t$cdsStart + 1)
  end <- pmin(ends(t$exonEnds), t$cdsEnd)
  coding <- start <= end
  transcript_map(data.frame(chrom = "chr15", start = start[coding], end = end[coding], strand = t$strand))
}
tx1 <- transcript("NM_182470")  # M1
tx2 <- transcript("NM_002654")  # M2
```

`coding_exons()` gives the residues each exon encodes. One exon in each
transcript is missing from the other, and both encode residues 381-436:

```r
exons1 <- coding_exons(tx1)
exons2 <- coding_exons(tx2)
exons1[!exons1$start %in% exons2$start, ]
#>   exon chrom    start      end strand protein_start protein_end
#> 8    8 chr15 72203022 72203188      -           381         436
exons2[!exons2$start %in% exons1$start, ]
#>   exon chrom    start      end strand protein_start protein_end
#> 8    8 chr15 72202454 72202620      -           381         436
```

It counts from the first coding exon. PKM's exon 1 is untranslated, so row 8
is the exon the literature calls 9 in M1 and 10 in M2.

## 2. Which exon a tissue uses

```r
library(ggjbrowse)
muscle <- jbrowse_wiggle(paste0("https://hgdownload.soe.ucsc.edu/gbdb/hg38/gtex/cov/",
  "GTEX-NFK9-0626-SM-2HMIV.Muscle_Skeletal.RNAseq.bw"), "chr15:72200154-72206988", width = 1600)
ggplot(muscle) + geom_jbrowse_wiggle()
```

Skeletal muscle covers exon 9 and almost none of exon 10; cultured fibroblasts
do the reverse (panels B and C). The script measures both exons in all 54 of
GTEx's coverage tracks. Exon 9's share runs from 4% in the esophagus lining to
96% in muscle and 97% in the substantia nigra, with many tissues in between
(panel D). Each track is one donor's sample, and a tissue is a mixture of
cells, so a share in the middle need not mean that any one cell makes both.

## 3. Where the two proteins differ

`translate_transcript()` reads each protein off the genome:

```r
dna <- jbrowse_sequence("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit",
  "chr15:72,199,001-72,219,200")
m1 <- sub("\\*$", "", translate_transcript(tx1, dna, start = 72199001))
m2 <- sub("\\*$", "", translate_transcript(tx2, dna, start = 72199001))
a <- strsplit(m1, "")[[1]]
b <- strsplit(m2, "")[[1]]
differ <- which(a != b)
paste0(b[differ], differ, a[differ])
#>  [1] "I389M" "Y390F" "L392R" "Q393K" "R399V" "L401A" "A402S" "P403S" "I404H"
#> [10] "T405S" "S406T" "P408L" "T409M" "T412M" "V414M" "A416S" "F421Y" "C424L"
#> [19] "S425A" "G426A" "I428L" "K433E"
```

## 4. The stretch on the structure

```r
pkm2 <- pdb_structure("3SRD")  # human M2 with fructose 1,6-bisphosphate
m <- map_protein(pkm2, m2)
m
#> <protein_mapping> entity 1 (chains A,B,C,D): 100% identity over 531 of 551 structure residues
#>   protein residues 1-531 of 531
```

`protein_pos` in the plot's data joins the exon to the structure:

```r
by_part <- function(d) {
  d <- d[d$polymer, ]
  d$part <- ifelse(d$chain == "A" & d$protein_pos %in% 381:436, "exon 10", d$chain)
  d
}
structure_plot <- ggprotein(m) +
  geom_backbone(aes(colour = part), data = by_part) +
  scale_colour_manual(values = c(A = "#3466a8", B = "#7cbf8a", C = "#a9cbe8", D = "#e3b7cb",
    "exon 10" = "#e8702a"), name = NULL) +
  geom_residue(data = ~ subset(.x, residue_name == "FBP"), fill = "grey15", size = 2.6) +
  geom_residue(data = data.frame(chain = "A", residue = 433), fill = "#e8702a", size = 3) +
  geom_residue_label(aes(label = "K433"), data = data.frame(chain = "A", residue = 433),
    nudge_x = -24, nudge_y = -14) +
  geom_residue_label(aes(label = "activator"), nudge_x = 26, nudge_y = -4,
    data = ~ subset(.x, residue_name == "FBP" & chain == "B"))

pymol_save(structure_plot, "pkm.png")
```

<p align="center"><img src="../man/figures/pkm-pymol.webp" width="70%" alt="The PKM2 tetramer ray-traced by PyMOL: chain A blue with its exon 10 stretch orange, two of its helices against green chain B, chains C and D pale blue and pink, the activator in dark ball and stick and K433 an orange sphere beside it"></p>

The swapped stretch lies where the tetramer's two halves meet. Chain A has 30
residues with an atom within 4.5 Å of chain B, and 22 of them are in the 56
exon 10 encodes; a stretch of that length holds three on average. At 12 of the
22, M1 has a different residue. Chain A's other neighbour, chain C, it touches
mostly elsewhere: 9 of 62.

One of the differences is at the activator. Of the 17 residues within 4 Å of
fructose 1,6-bisphosphate, only K433 changes, to a glutamate in M1, so M1 has a
negative charge where M2 has a positive one beside the activator's phosphates.

The structure shows where the two forms differ, at the contact between the
halves and at the activator's site. It does not show which of the 22 changes
frees M1 from the activator.
