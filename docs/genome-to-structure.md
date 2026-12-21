# From genome to structure: GAPDH's conservation on its crystal structure

This walkthrough takes one genome track, phyloP conservation across GAPDH, and
places it on the enzyme's crystal structure. Each step uses a different tool:

- [ggjbrowse](https://github.com/GMOD/ggjbrowse) reads the genome: the GENCODE
  gene models, the phyloP bigWig and the hg38 sequence, through JBrowse's own
  data engine
- g2p_mapper (`transcript_map()`) gives every codon of the MANE transcript its
  three genome positions, so each base's score reaches its residue, and the
  transcript translates from the genome itself
- p2s_mapper (`map_protein()`) finds that protein in PDB 1U8F's four chains and
  numbers each residue as the crystal does

The whole script is [tools/demo-gapdh.R](../tools/demo-gapdh.R). It runs on
data installed with ggjbrowse, apart from 1U8F, which it fetches from RCSB.

<p align="center"><img src="../man/figures/gapdh-linked.webp" width="80%" alt="A linked figure, top to bottom: GAPDH-201's gene model on chr12; phyloP across it, tall over the coding exons; grey ribbons joining each coding exon's genome span to the residues its codons encode; a bar per residue of its codon's mean phyloP; and GAPDH's tetramer with chain P coloured on the same phyloP scale, its NAD and catalytic C152 marked"></p>

One colour scale runs through the figure: phyloP, per base on the genome
track, and per residue, as the mean over its codon, in the bars and on the
structure. The ribbons are grey and show only which residues each coding exon
encodes. Exon boundaries rarely match structural units, so the figure doesn't
colour the fold by exon.

## 1. Read the genome with ggjbrowse

```r
library(ggjbrowse)
e <- function(f) system.file("extdata", f, package = "ggjbrowse")
region <- "chr12:6,534,201-6,538,700"

genes <- jbrowse_features(e("gapdh_gencode.gff3.gz"), region)
conservation <- jbrowse_wiggle(e("gapdh_phylop100way.bw"), region, width = 4500)  # a bin per base
dna <- jbrowse_sequence(e("gapdh_hg38.fa.gz"), region)
```

## 2. Codons, by g2p_mapper

The MANE Select transcript's CDS parts come straight from the GFF3, with their
phase:

```r
gff <- read.delim(e("gapdh_gencode.gff3.gz"), header = FALSE, comment.char = "#")
mane <- gff[gff$V3 == "CDS" & grepl("Parent=ENST00000229239.10;", gff$V9), ]
tx <- transcript_map(data.frame(chrom = mane$V1, start = mane$V4, end = mane$V5,
  strand = mane$V7, phase = mane$V8))
tx
#> <transcript_map> chr12 +, 336 codons, 6,534,833-6,538,170
```

`tx$codons` has a row per coding base: its protein position, its place in the
codon, and its genome position. Reading those bases from the genome and
translating them gives the protein, which matches UniProt P04406 letter for
letter:

```r
codons <- tx$codons
start <- conservation$regions$start
codons$base <- substring(dna, codons$pos - start, codons$pos - start)
triplets <- tapply(codons$base, codons$protein_pos, paste, collapse = "")
protein <- sub("\\*$", "", paste(Biostrings::GENETIC_CODE[triplets], collapse = ""))
```

The same rows carry each base's phyloP to its residue:

```r
bins <- conservation$bins
codons$phylop <- bins$score[match(codons$pos - 1, bins$start)]  # bins are 0-based
residues <- aggregate(phylop ~ protein_pos, codons, mean)
```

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
chain P, which binds NAD in 1U8F, and greys the other chains:

```r
on_p <- function(d) {
  d <- merge(d, residues, all.x = TRUE)
  d$phylop[d$chain != "P"] <- NA
  d
}
structure_panel <- ggprotein(m, view = protein_view(chains = "P", turn = 200, tilt = 20)) +
  geom_backbone(aes(colour = phylop), data = on_p, fog = 0.7) +
  scale_colour_viridis_c(option = "mako", direction = -1, limits = c(-1, 9),
    oob = scales::squish, na.value = "grey88", name = "phyloP") +
  geom_residue(data = ~ subset(.x, residue_name == "NAD" & chain == "P"), fill = "grey15", size = 4) +
  geom_residue(data = data.frame(chain = "P", residue = 152), fill = "#ffd21f", size = 3.5) +
  geom_residue_label(data = data.frame(chain = "P", residue = 152))

pymol_save(structure_panel, "gapdh.png")
```

<p align="center"><img src="../man/figures/gapdh-pymol.webp" width="70%" alt="Chain P ray-traced by PyMOL in mako blues, darkest where most conserved, with NAD in dark spheres in the Rossmann fold beside a yellow C152, the three other chains grey with their NAD as sticks"></p>

## 4. A question the structure answers

GAPDH is conserved nearly throughout, as you'd expect for an enzyme at the
centre of glycolysis. The colours alone can't tell you whether the constraint
is higher where the chemistry happens. The residue table can: each residue's
coordinates sit beside its conservation, so distance to the NAD and to C152 is
one line:

```r
r <- structure_residues(gapdh, m)
p <- merge(r[r$chain == "P" & r$polymer, ], residues)
site <- rbind(r[r$chain == "P" & r$residue_name == "NAD", c("x", "y", "z")],
  p[p$residue == 152, c("x", "y", "z")])
p$to_site <- apply(p[, c("x", "y", "z")], 1, function(a) min(sqrt(colSums((t(site) - a)^2))))
near <- p$to_site < 8
tapply(p$phylop, near, median)
#> FALSE  TRUE
#>  4.96  5.66
wilcox.test(p$phylop[near], p$phylop[!near])$p.value
#> 0.003
```

The 25 residues within 8 Å of NAD or C152 (measured from each residue's CA)
are more conserved than the rest of the chain.

## 5. The ribbons

The ribbons between the genome and the protein come from the codon table too:
each CDS part's genome span, joined to the lowest and highest protein position
among its codons. GAPDH-201's first exon is all 5' UTR, so its coding exons are
2 to 9. The protein axis is drawn across the same width as the
genome, so patchwork can stack the gene model, the tracks, the ribbons, the
per-residue bars and the structure in one figure.
