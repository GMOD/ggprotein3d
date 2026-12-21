# Genome to protein to structure for GAPDH: ggjbrowse reads the genome's
# tracks, g2p_mapper's codons carry each base's conservation to its residue,
# and p2s_mapper places the residues on a crystal structure. Draws the
# README's linked figure and its PyMOL render.
#   Rscript tools/demo-gapdh.R <out dir>
# Needs ggjbrowse (GMOD/ggjbrowse), Biostrings, patchwork, and PyMOL for the
# render (options(ggprotein3d.pymol = <path>)).
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(ggjbrowse)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# --- the genome, read by ggjbrowse from files installed with it -------------
e <- function(f) system.file("extdata", f, package = "ggjbrowse")
region <- "chr12:6,534,201-6,538,700"
genes <- jbrowse_features(e("gapdh_gencode.gff3.gz"), region)
conservation <- jbrowse_wiggle(e("gapdh_phylop100way.bw"), region, width = 4500)
dna <- jbrowse_sequence(e("gapdh_hg38.fa.gz"), region)
dna_start <- conservation$regions$start # 0-based start of the region

# --- the transcript's codons, by g2p_mapper -------------------------------
gff <- utils::read.delim(e("gapdh_gencode.gff3.gz"), header = FALSE, comment.char = "#")
mane <- gff[gff$V3 == "CDS" & grepl("Parent=ENST00000229239.10;", gff$V9), ]
cds <- data.frame(chrom = mane$V1, start = mane$V4, end = mane$V5,
  strand = mane$V7, phase = as.integer(mane$V8))
tx <- transcript_map(cds)

# translate the transcript from the genome through its codons
codons <- tx$codons
codons$base <- substring(dna, codons$pos - dna_start, codons$pos - dna_start)
triplets <- tapply(codons$base, codons$protein_pos, paste, collapse = "")
protein <- sub("\\*$", "", paste(Biostrings::GENETIC_CODE[triplets], collapse = ""))

# each residue's conservation: the mean phyloP of its codon's three bases
bins <- conservation$bins
codons$phylop <- bins$score[match(codons$pos - 1, bins$start)]
residues <- aggregate(phylop ~ protein_pos, codons, mean)

# --- the protein on a crystal structure, by p2s_mapper ----------------------
gapdh <- pdb_structure("1U8F") # human GAPDH tetramer with NAD, 1.75 A
m <- map_protein(gapdh, protein)

# --- the linked figure ------------------------------------------------------
n <- nchar(protein)
x0 <- min(cds$start) - 150
x1 <- max(cds$end) + 150
# the protein axis drawn under the genome axis, residue 1 to n across the
# same width
to_x <- function(p) x0 + (p - 0.5) / n * (x1 - x0)
phylop_scale <- function(aesthetics, na.value = "grey88") {
  scale_colour_viridis_c(option = "mako", direction = -1, limits = c(-1, 9),
    oob = scales::squish, name = "phyloP", aesthetics = aesthetics, na.value = na.value)
}
genome_x <- function(...) {
  list(coord_cartesian(xlim = c(x0, x1), expand = FALSE, ...),
    scale_x_continuous(labels = scales::label_comma(), position = "top"))
}
panel_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5))

# the MANE transcript alone, as ggjbrowse lays it out
mane_glyphs <- genes
for (t in c("rects", "lines", "chevrons", "arrows")) {
  mane_glyphs[[t]] <- mane_glyphs[[t]][mane_glyphs[[t]]$subfeature %in% 1, ]
}
gene_panel <- ggplot(mane_glyphs) +
  geom_jbrowse_glyphs() +
  scale_y_reverse() +
  genome_x() +
  labs(x = NULL, y = "GAPDH-201") +
  panel_theme + theme(axis.text.y = element_blank())

conservation_panel <- ggplot(conservation) +
  geom_jbrowse_wiggle(aes(fill = score)) +
  phylop_scale("fill") +
  genome_x() +
  labs(x = NULL, y = "phyloP") +
  panel_theme + theme(axis.text.x = element_blank(), legend.position = "none")

# each CDS part named by the transcript exon it lies in: GAPDH-201's first
# exon is all 5' UTR, so its coding exons are 2 to 9
exons <- gff[gff$V3 == "exon" & grepl("Parent=ENST00000229239.10;", gff$V9), ]
cds$exon <- vapply(seq_len(nrow(cds)), function(i) {
  which(exons$V4 <= cds$start[i] & exons$V5 >= cds$end[i])
}, 1L)
exon_names <- paste("exon", cds$exon)

# each CDS part's genome span joined to the residues its codons encode
spans <- do.call(rbind, lapply(seq_len(nrow(cds)), function(i) {
  p <- codons$protein_pos[codons$pos >= cds$start[i] & codons$pos <= cds$end[i]]
  p <- p[p <= n]
  data.frame(exon = exon_names[i],
    x = c(cds$start[i], cds$end[i], to_x(max(p) + 0.5), to_x(min(p) - 0.5)),
    y = c(1, 1, 0, 0))
}))
title_theme <- theme(plot.title = element_text(size = 9, face = "bold", hjust = 0),
  plot.title.position = "plot")
# alternating greys tell neighbouring exons apart; the figure's one colour
# scale is conservation
spans$shade <- factor(match(spans$exon, exon_names) %% 2)
ribbon_panel <- ggplot(spans, aes(x, y, group = exon, fill = shade)) +
  geom_polygon(colour = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("0" = "grey62", "1" = "grey80"), guide = "none") +
  genome_x() + labs(x = NULL, y = NULL,
    title = "Each coding exon's codons: genome span above, the residues they encode below (g2p_mapper)") +
  panel_theme + title_theme + theme(axis.text = element_blank())

# the protein, residue by residue, on the same width
marks <- data.frame(protein_pos = 152, label = "C152")
protein_panel <- ggplot(residues, aes(to_x(protein_pos), phylop, fill = phylop)) +
  geom_col(width = (x1 - x0) / n) +
  geom_text(aes(to_x(protein_pos), 9.6, label = label), data = marks, inherit.aes = FALSE, size = 3) +
  phylop_scale("fill") +
  coord_cartesian(xlim = c(x0, x1), ylim = c(-1, 10.2), expand = FALSE) +
  scale_x_continuous(breaks = to_x(c(1, 50, 100, 150, 200, 250, 300, n)),
    labels = c(1, 50, 100, 150, 200, 250, 300, n)) +
  labs(x = "GAPDH residue", y = "phyloP",
    title = "Each residue's conservation: the mean phyloP of its codon's three bases") +
  panel_theme + title_theme + theme(legend.position = "none")

# the structure, chain P: 1U8F resolves NAD in chains P, Q and R
on_p <- function(d) {
  d <- merge(d, residues, all.x = TRUE)
  d$phylop[d$chain != "P"] <- NA
  d
}
nad <- ~ subset(.x, residue_name == "NAD" & chain == "P")
c152 <- data.frame(chain = "P", residue = 152)
structure_base <- ggprotein(m, view = protein_view(chains = "P", turn = 200, tilt = 20))
site_layers <- list(
  geom_residue(data = nad, fill = "grey15", size = 4),
  geom_residue_label(aes(label = "NAD"), data = nad, nudge_y = -4),
  geom_residue(data = c152, fill = "#ffd21f", size = 3.5),
  geom_residue_label(data = c152)
)

# chain P by conservation, on the same scale as the tracks above it
structure_panel <- structure_base +
  geom_backbone(aes(colour = phylop), data = on_p, fog = 0.7) +
  phylop_scale("colour") +
  guides(colour = guide_colourbar(title = "phyloP,\nmean per\ncodon")) +
  site_layers +
  labs(title = "GAPDH on 1U8F (p2s_mapper): chain P by conservation, the other chains grey") +
  title_theme

gene_panel <- gene_panel + labs(title = "GAPDH-201 (MANE Select) on chr12, from GENCODE (ggjbrowse)") + title_theme
conservation_panel <- conservation_panel + labs(title = "phyloP 100-way conservation per base (ggjbrowse)") + title_theme

figure <- gene_panel / conservation_panel / ribbon_panel / protein_panel / structure_panel +
  plot_layout(heights = c(0.5, 0.9, 0.7, 0.9, 5))
ggsave(file.path(out, "gapdh-linked.png"), figure, width = 8, height = 11.5, dpi = 150, bg = "white")
pymol_save(structure_panel, file.path(out, "gapdh-pymol.png"), width = 1400, height = 1200, dpi = 200)
message("translated protein matches the structure: ", m$description)
