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

<p align="center"><img src="../man/figures/gapdh-linked.webp" width="80%" alt="A linked figure, top to bottom: GAPDH-201's gene model on chr12; phyloP across it, tall over the coding exons; a ribbon per coding exon, exons 2 to 9 each in its own colour, joining its genome span to the residues its codons encode; a bar per residue of its codon's mean phyloP; and GAPDH's tetramer with chain P in those same exon colours, its NAD and catalytic C152 marked"></p>

The figure has one colour per coding exon. GAPDH-201's first exon is all
5' UTR, so the coding exons are 2 to 9. A ribbon joins each exon's genome span
to the residues its codons encode, and on the structure chain P's residues take
the colour of the exon that encodes them. A codon split by an intron goes with
the exon that holds two of its three bases.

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
chain P, which binds NAD in 1U8F, and greys the other chains. In the figure it
colours by exon:

```r
residues$exon <- ...  # each residue's exon, from the codon table
on_p <- function(d) {
  d <- merge(d, residues, all.x = TRUE)
  d[d$chain != "P", c("exon", "phylop")] <- NA
  d
}
structure_base <- ggprotein(m, view = protein_view(chains = "P", turn = 200, tilt = 20))
structure_base +
  geom_backbone(aes(colour = exon), data = on_p, fog = 0.7) +
  scale_colour_manual(values = exon_colours, na.value = "grey88")
```

Mapped to `phylop`, the same layer paints conservation on the structure. Here it
is ray-traced by `pymol_save()`, darker for more conserved, on the phyloP scale
of the figure's bars (squished to -1 to 9):

```r
conservation_structure <- structure_base +
  geom_backbone(aes(colour = phylop), data = on_p, fog = 0.7) +
  scale_colour_viridis_c(option = "mako", direction = -1, limits = c(-1, 9),
    oob = scales::squish, na.value = "grey88", name = "phyloP")
pymol_save(conservation_structure, "gapdh-phylop.png")
```

<p align="center"><img src="../man/figures/gapdh-pymol-phylop.webp" width="70%" alt="Chain P ray-traced by PyMOL in mako blues, darkest where most conserved, with NAD in dark spheres in the Rossmann fold beside a yellow C152, the three other chains grey with their NAD as sticks"></p>

## 4. The ribbons

The ribbons between the genome and the protein come from the codon table too:
each CDS part's genome span, joined to the lowest and highest protein position
among its codons. The protein axis is drawn across the same width as the
genome, so patchwork can stack the gene model, the tracks, the ribbons, the
per-residue bars and the structure in one figure.
