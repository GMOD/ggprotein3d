# Genome to protein to structure for GAPDH: one exon builds the tetramer.
# ggjbrowse reads the genome's tracks, g2p_mapper's codons give each residue
# the exon that encodes it, and p2s_mapper places the residues on the 1U8F
# tetramer. Exon 7 encodes the catalytic domain, which holds most of the
# contacts between subunits, among them the S-loop that reaches into the
# neighbouring subunit's NAD pocket. Draws the README's linked figure and its
# PyMOL render.
#   Rscript tools/demo-gapdh.R <out dir>
# Needs ggjbrowse (GMOD/ggjbrowse), patchwork, and PyMOL for the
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
tx <- transcript_map(e("gapdh_gencode.gff3.gz"), "ENST00000229239")  # MANE Select
cds <- read_cds(e("gapdh_gencode.gff3.gz"), "ENST00000229239")
codons <- tx$codons

# translate the transcript from the genome through its codons
protein <- sub("\\*$", "", translate_transcript(tx, dna, start = dna_start + 1))
n <- nchar(protein)

# the exon each residue's codon starts in; a codon split across a junction
# goes to the exon holding its first base
cds$exon <- seq_len(nrow(cds))
first_base <- codons[codons$codon_base == 1 & codons$protein_pos <= n, ]
first_base$exon <- findInterval(first_base$pos, cds$start)
residues <- data.frame(protein_pos = first_base$protein_pos, exon = first_base$exon)
big_exon <- cds$exon[which.max(cds$end - cds$start)] # exon 7, 413 bases
residues$part <- ifelse(residues$exon == big_exon, "exon 7", "exons 1-6, 8")

# --- the protein on the crystal tetramer, by p2s_mapper ---------------------
gapdh <- pdb_structure("1U8F") # human GAPDH tetramer with NAD, 1.75 A
m <- map_protein(gapdh, protein)

# chain P's contacts: a residue touches a chain when its CA lies within 8 A of
# one of that chain's; and the residues nearest chain Q's NAD, within 12 A of
# the cofactor's centre
r <- structure_residues(gapdh, m)
chain_p <- r[r$chain == "P" & r$polymer, ]
ca_near <- function(a, b, cutoff) {
  d <- sqrt(outer(a$x, b$x, "-")^2 + outer(a$y, b$y, "-")^2 + outer(a$z, b$z, "-")^2)
  apply(d, 1, min) < cutoff
}
contacts <- do.call(rbind, lapply(c("O", "Q", "R"), function(ch) {
  hit <- ca_near(chain_p, r[r$chain == ch & r$polymer, ], 8)
  data.frame(protein_pos = chain_p$protein_pos[hit], lane = paste("touches chain", ch))
}))
nad_q <- r[r$chain == "Q" & r$residue_name == "NAD", ]
s_loop_tip <- chain_p$protein_pos[ca_near(chain_p, nad_q, 12)] # 188-191
contacts <- rbind(contacts, data.frame(protein_pos = s_loop_tip, lane = "near chain Q's NAD"))

interface <- unique(contacts$protein_pos[startsWith(contacts$lane, "touches")])
in_exon7 <- residues$protein_pos[residues$part == "exon 7"]
message(sprintf("exon 7 encodes %d of %d residues; %d of chain P's %d interface residues",
  length(in_exon7), n, sum(interface %in% in_exon7), length(interface)))
message("chain P residues near chain Q's NAD: ", paste(s_loop_tip, collapse = ", "))

# --- colours: chain P by the exon that encodes it, each other chain its own -
part_colours <- c("exons 1-6, 8" = "#3466a8", "exon 7" = "#e8702a")
chain_colours <- c(O = "#7cbf8a", Q = "#ad94d6", R = "#e996b8")
lane_colours <- c(setNames(chain_colours, paste("touches chain", names(chain_colours))),
  "near chain Q's NAD" = "grey15")

# --- the linked figure ------------------------------------------------------
x0 <- min(cds$start) - 150
x1 <- max(cds$end) + 150
# the protein axis drawn under the genome axis, residue 1 to n across the
# same width
to_x <- function(p) x0 + (p - 0.5) / n * (x1 - x0)
genome_x <- function(...) {
  list(coord_cartesian(xlim = c(x0, x1), expand = FALSE, ...),
    scale_x_continuous(labels = scales::label_comma(), position = "top"))
}
panel_theme <- theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.title.y = element_text(angle = 0, vjust = 0.5))
title_theme <- theme(plot.title = element_text(size = 9, face = "bold", hjust = 0),
  plot.title.position = "plot")

# the MANE transcript alone, as ggjbrowse lays it out, its coding exons in
# the colours of the domains they encode and its UTRs grey
mane_glyphs <- genes
for (t in c("rects", "lines", "chevrons", "arrows")) {
  mane_glyphs[[t]] <- mane_glyphs[[t]][mane_glyphs[[t]]$subfeature %in% 1, ]
}
rects <- mane_glyphs$rects
coding <- rects$height == max(rects$height)
rects$color[!coding] <- "grey70"
rects$color[coding] <- part_colours[["exons 1-6, 8"]]
rects$color[coding & rects$start + 1 == cds$start[big_exon]] <- part_colours[["exon 7"]]
mane_glyphs$rects <- rects
exon_labels <- data.frame(x = (cds$start + cds$end) / 2, label = cds$exon)
gene_panel <- ggplot(mane_glyphs) +
  geom_jbrowse_glyphs() +
  geom_text(aes(x, -1.5, label = label), data = exon_labels, inherit.aes = FALSE, size = 2.8, vjust = 0) +
  scale_y_reverse() +
  genome_x(ylim = c(10.5, -5)) +
  labs(x = NULL, y = "GAPDH-201",
    title = "GAPDH-201 (MANE Select) on chr12, from GENCODE (ggjbrowse): coding exons numbered") +
  panel_theme + title_theme + theme(axis.text.y = element_blank())

# conservation marks the coding exons against the introns around them
conservation_panel <- ggplot(conservation) +
  geom_jbrowse_wiggle(fill = "grey35") +
  genome_x() +
  labs(x = NULL, y = "phyloP", title = "phyloP 100-way conservation per base (ggjbrowse)") +
  panel_theme + title_theme + theme(axis.text.x = element_blank())

# each CDS part's genome span joined to the residues its codons encode
spans <- do.call(rbind, lapply(seq_len(nrow(cds)), function(i) {
  p <- residues$protein_pos[residues$exon == i]
  data.frame(exon = i, part = residues$part[residues$exon == i][1],
    x = c(cds$start[i], cds$end[i], to_x(max(p) + 0.5), to_x(min(p) - 0.5)),
    y = c(1, 1, 0, 0))
}))
ribbon_panel <- ggplot(spans, aes(x, y, group = exon, fill = part)) +
  geom_polygon(colour = "white", linewidth = 0.6) +
  scale_fill_manual(values = part_colours, guide = "none") +
  genome_x() + labs(x = NULL, y = NULL,
    title = "Each coding exon's codons: genome span above, the residues they encode below (g2p_mapper)") +
  panel_theme + title_theme + theme(axis.text = element_blank())

# chain P residue by residue: the exon that encodes it, then what it touches
lanes <- c("encoded by", names(lane_colours))
tiles <- rbind(
  data.frame(protein_pos = residues$protein_pos, lane = "encoded by", key = residues$part),
  data.frame(protein_pos = contacts$protein_pos, lane = contacts$lane, key = contacts$lane)
)
contact_panel <- ggplot(tiles, aes(to_x(protein_pos), lane, fill = key)) +
  geom_tile(width = (x1 - x0) / n, height = 0.8) +
  annotate("text", to_x(mean(s_loop_tip)), 0.55, label = "S-loop tip", size = 2.8, hjust = -0.15) +
  scale_fill_manual(values = c(part_colours, lane_colours), guide = "none") +
  scale_y_discrete(limits = rev(lanes)) +
  coord_cartesian(xlim = c(x0, x1), ylim = c(0.5, 5.5), expand = FALSE, clip = "off") +
  scale_x_continuous(breaks = to_x(c(1, 50, 100, 150, 200, 250, 300, n)),
    labels = c(1, 50, 100, 150, 200, 250, 300, n)) +
  labs(x = "GAPDH residue", y = NULL,
    title = "Chain P residue by residue: the exon that encodes it, and the chains its C\u03b1 comes within 8 \u00c5 of") +
  panel_theme + title_theme

# the tetramer: chain P by the exon that encodes it, chains O, Q and R each
# in its own colour; NAD in dark spheres, and chain P's S-loop tip beside
# chain Q's NAD
by_part <- function(d) {
  d <- merge(d, residues, all.x = TRUE)
  d$colour_by <- ifelse(d$chain == "P", d$part, paste("chain", d$chain))
  d
}
nad <- ~ subset(.x, residue_name == "NAD")
q_nad <- ~ subset(.x, residue_name == "NAD" & chain == "Q")
tip <- data.frame(chain = "P", residue = s_loop_tip)
structure_plot <- ggprotein(m, view = protein_view(turn = 60, tilt = -60)) +
  geom_backbone(aes(colour = colour_by), data = by_part) +
  scale_colour_manual(values = c(part_colours, setNames(chain_colours, paste("chain", names(chain_colours)))),
    breaks = c("exons 1-6, 8", "exon 7", paste("chain", c("O", "Q", "R"))),
    labels = c("chain P, exons 1-6 and 8", "chain P, exon 7", paste("chain", c("O", "Q", "R"))),
    name = NULL) +
  geom_residue(data = nad, fill = "grey15", size = 3) +
  geom_residue(data = tip, fill = part_colours[["exon 7"]], size = 3.2)
# PyMOL sets every label at one offset from its atom, which here puts both on
# the NAD, so its render leaves them out
structure_panel <- structure_plot +
  geom_residue_label(aes(label = "chain P's S-loop"), data = tip[4, ], nudge_x = 12, nudge_y = -2) +
  geom_residue_label(aes(label = "chain Q's NAD"), data = q_nad, nudge_x = -12, nudge_y = 3) +
  labs(title = "1U8F (p2s_mapper): exon 7 encodes chain P's catalytic domain, which holds the tetramer together") +
  title_theme

figure <- gene_panel / conservation_panel / ribbon_panel / contact_panel / structure_panel +
  plot_layout(heights = c(0.5, 0.7, 0.7, 0.9, 4.4)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 12, face = "bold"))
ggsave(file.path(out, "gapdh-linked.png"), figure, width = 8, height = 10.8, dpi = 150, bg = "white")
pymol_save(structure_plot, file.path(out, "gapdh-pymol.png"), width = 1400, height = 1200, dpi = 200)
message("translated protein matches the structure: ", m$description)
