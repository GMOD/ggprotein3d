# MET exon 14 skipping, from reads to structure: RNA-seq junctions show
# NCI-H596 joining exon 13 straight to exon 15, its DNA reads carry G>T at the
# first base of the intron after exon 14, and exon 14 encodes every MET residue
# CBL grips in the 3BUX crystal structure, phosphotyrosine 1003 among them.
# Draws the gallery's linked figure and its PyMOL render.
#   Rscript tools/demo-met.R <out dir>
# The reads are CCLE's (Ghandi et al. 2019), the stretch around exons 13 to 15
# aligned to hg38 with HISAT2, as jbrowse-components' MET exon 14 tutorial
# serves them. Needs ggjbrowse (GMOD/ggjbrowse), patchwork, and PyMOL for the
# render (options(ggprotein3d.pymol = <path>)).
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(ggjbrowse)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
reads <- function(f) paste0("https://jbrowse.org/demos/metex14/", f)

# --- MET's coding exons, NM_000245 (MANE Select), from UCSC -----------------
refseq <- jsonlite::fromJSON(paste0(
  "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;",
  "chrom=chr7;start=116670000;end=116800000"
))$ncbiRefSeqSelect
met_tx <- refseq[refseq$name2 == "MET", ]
ends <- function(x) as.integer(strsplit(x, ",")[[1]])
exons <- data.frame(start = ends(met_tx$exonStarts) + 1, end = ends(met_tx$exonEnds))
exons$exon <- seq_len(nrow(exons))
cds <- data.frame(chrom = "chr7",
  start = pmax(exons$start, met_tx$cdsStart + 1),
  end = pmin(exons$end, met_tx$cdsEnd), strand = met_tx$strand)
tx <- transcript_map(cds[cds$start <= cds$end, ])
ex14 <- exons[exons$exon == 14, ]
# the residues exon 14 encodes, the two split codons at its ends included
ex14_residues <- genome_to_protein(tx, c(ex14$start, ex14$end))$protein_pos

# --- the reads, as JBrowse draws them (ggjbrowse) ---------------------------
# exons 13, 14 and 15, each with a little intron either side
around <- exons[exons$exon %in% 13:15, ]
loci <- sprintf("chr7:%d-%d", around$start - 40, around$end + 40)
junctions <- list(pileup = list(show = FALSE), junctions = list(labels = list(show = TRUE)))
exon_axis <- "MET exons 13, 14 and 15 on chr7, 40 bp of intron either side"
# a stack's bands as one panel, titled on its top band
titled <- function(stack, title, x = waiver()) {
  stack[[1]] <- stack[[1]] + labs(title = title)
  stack[[length(stack)]] <- stack[[length(stack)]] + labs(x = x)
  wrap_elements(full = stack & theme(legend.position = "none", plot.title.position = "plot"))
}
# reads joining exon a's end to exon b's start
joining <- function(j, a, b) {
  sum(j$count[j$start == exons$end[exons$exon == a] & j$end == exons$start[exons$exon == b] - 1])
}
skip_rna <- jbrowse_alignments(reads("NCI-H596_RNA.bam"), region = loci, display = junctions, width = 1200)
keep_rna <- jbrowse_alignments(reads("EBC-1_RNA_5pct.bam"), region = loci, display = junctions, width = 1200)
n_skip <- joining(skip_rna$junctions, 13, 15)
n_in <- joining(skip_rna$junctions, 13, 14)
skip <- titled(autoplot(skip_rna), sprintf(
  "NCI-H596 RNA-seq: %d reads join exon 13 straight to exon 15, %d enter exon 14", n_skip, n_in), exon_axis)
keep <- titled(autoplot(keep_rna), sprintf(
  "EBC-1 RNA-seq (5%% of reads): %d reads enter exon 14, %d skip it",
  joining(keep_rna$junctions, 13, 14), joining(keep_rna$junctions, 13, 15)), exon_axis)

# the first base of the intron after exon 14, which reads GT in a donor site
donor <- ex14$end + 1
dna <- jbrowse_alignments(reads("NCI-H596_DNA.bam"),
  region = sprintf("chr7:%d-%d", donor - 10, donor + 10),
  display = list(sort = list(field = "base", pos = donor - 1)), width = 1200)
at_donor <- dna$mismatches[dna$mismatches$position == donor - 1, ]
depth <- dna$coverage$depth[dna$coverage$start == donor - 1]
splice_dna <- titled(autoplot(dna), sprintf(
  "NCI-H596 DNA, sorted on the first base of the intron after exon 14: G>T in %d of %d reads",
  sum(at_donor$base == "T"), depth))

# --- CBL bound to MET's exon 14 peptide, 3BUX -------------------------------
met <- paste(readLines("https://rest.uniprot.org/uniprotkb/P08581.fasta")[-1], collapse = "")
cbl_met <- pdb_structure("3BUX")
m <- map_protein(cbl_met, met, chain = "A")
r <- structure_residues(cbl_met, m)
r <- r[r$chain %in% c("A", "B"), ]
# CBL residues whose CA lies within 8 A of a MET residue's
peptide <- as.matrix(r[r$chain == "A", c("x", "y", "z")])
cbl <- r[r$chain == "B" & r$polymer, ]
near <- apply(as.matrix(cbl[c("x", "y", "z")]), 1, function(p) min(sqrt(colSums((t(peptide) - p)^2))))
grip <- cbl[near < 8, c("chain", "residue", "residue_name")]
print(grip)
parts <- function(d) {
  d <- d[d$chain %in% c("A", "B"), ]
  d$part <- ifelse(d$chain == "B", "CBL TKB domain", "MET, exon 14")
  d
}
structure_panel <- ggprotein(m, view = protein_view(chains = c("A", "B"))) +
  geom_backbone(aes(colour = part), data = parts) +
  scale_colour_manual(values = c("CBL TKB domain" = "#c9d3e0", "MET, exon 14" = "#e66100"), name = NULL) +
  geom_residue(data = grip, fill = "#3f8fa6", size = 1.8, mark = "stick") +
  geom_residue(data = data.frame(chain = "A", residue = 1003), fill = "#d1007a", size = 4, mark = "stick") +
  geom_residue_label(aes(label = "pY1003"), data = data.frame(chain = "A", residue = 1003)) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1))

structure_panel <- structure_panel +
  labs(title = "3BUX: CBL's TKB domain holding MET 998-1005, all of it encoded by exon 14 (p2s_mapper)") +
  theme(plot.title = element_text(size = 10))
figure <- (skip / keep / splice_dna / structure_panel) + plot_layout(heights = c(1, 1, 1.3, 3.6))
ggsave(file.path(out, "met-linked.png"), figure, width = 8, height = 12, dpi = 150, bg = "white")
pymol_save(structure_panel, file.path(out, "met-pymol.png"), width = 1400, height = 1200, dpi = 200)
message("exon 14 encodes residues ", ex14_residues[1], "-", ex14_residues[2],
  "; the structure's MET residues: ", m$description)
message("G>T at chr7:", donor, " in ", sum(at_donor$base == "T"), " of ", depth, " DNA reads")
