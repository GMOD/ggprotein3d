# Genome to protein to structure for PKM: a cell splices in exon 9 or exon 10,
# never both, and so makes pyruvate kinase M1 or M2. ggjbrowse reads GTEx's
# RNA-seq coverage, which shows the choice, g2p_mapper finds the residues the
# two exons encode, and p2s_mapper places them on the M2 tetramer, where they
# lie between its two halves and beside its activator. Draws the gallery's
# linked figure and its PyMOL render.
#   Rscript tools/demo-pkm.R <out dir>
# Needs ggjbrowse (GMOD/ggjbrowse), patchwork, ggrepel, and PyMOL for the
# render (options(ggprotein3d.pymol = <path>)).
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(ggjbrowse)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ucsc <- "https://hgdownload.soe.ucsc.edu"

# --- the two transcripts, from UCSC -----------------------------------------
refseq <- jsonlite::fromJSON(paste0("https://api.genome.ucsc.edu/getData/track?genome=hg38;",
  "track=ncbiRefSeqCurated;chrom=chr15;start=72195000;end=72235000"))$ncbiRefSeqCurated
ends <- function(x) as.integer(strsplit(x, ",")[[1]])
# a transcript from its CDS as the table has it
transcript <- function(name) {
  t <- refseq[startsWith(refseq$name, name), ]
  start <- pmax(ends(t$exonStarts) + 1, t$cdsStart + 1)
  end <- pmin(ends(t$exonEnds), t$cdsEnd)
  coding <- start <= end
  transcript_map(data.frame(chrom = "chr15", start = start[coding], end = end[coding], strand = t$strand))
}
tx1 <- transcript("NM_182470") # M1
tx2 <- transcript("NM_002654") # M2
exons1 <- coding_exons(tx1)
exons2 <- coding_exons(tx2)
# the one exon each has that the other lacks
exon9 <- exons1[!exons1$start %in% exons2$start, ]
exon10 <- exons2[!exons2$start %in% exons1$start, ]
stopifnot(nrow(exon9) == 1, nrow(exon10) == 1)

# both proteins, translated from the genome
region <- "chr15:72,199,001-72,219,200"
dna <- jbrowse_sequence(paste0(ucsc, "/goldenPath/hg38/bigZips/hg38.2bit"), region)
translated <- function(tx) sub("\\*$", "", translate_transcript(tx, dna, start = 72199001))
m1 <- translated(tx1)
m2 <- translated(tx2)
swapped <- c(exon10$protein_start, exon10$protein_end)
stopifnot(nchar(m1) == nchar(m2), swapped == c(exon9$protein_start, exon9$protein_end))
letters1 <- strsplit(m1, "")[[1]]
letters2 <- strsplit(m2, "")[[1]]
differ <- which(letters1 != letters2)
stopifnot(differ >= swapped[1], differ <= swapped[2])
message(sprintf("exons 9 and 10 each encode residues %d-%d of %d; the proteins differ at %d of them: %s",
  swapped[1], swapped[2], nchar(m2), length(differ),
  paste0(letters2[differ], differ, letters1[differ], collapse = " ")))

# --- which exon each tissue uses: GTEx coverage, one donor a tissue ---------
tracks <- jsonlite::fromJSON("https://api.genome.ucsc.edu/list/tracks?genome=hg38;trackLeavesOnly=1")$hg38
tracks <- tracks[startsWith(names(tracks), "gtexCov")]
bigwig <- function(track) paste0(ucsc, track$bigDataUrl)
cl <- parallel::makeCluster(6)
use <- do.call(rbind, parallel::parLapplyLB(cl, tracks, function(track, url, e9, e10) {
  d <- ggjbrowse::jbrowse_wiggle(url(track), "chr15:72202400-72203250", width = 851)$marks
  depth <- function(e) sum(pmax(0, pmin(d$end, e$end) - pmax(d$start, e$start - 1)) * d$score) / (e$end - e$start + 1)
  data.frame(tissue = track$shortLabel, exon9 = depth(e9), exon10 = depth(e10))
}, `environment<-`(bigwig, list2env(list(ucsc = ucsc), parent = baseenv())), exon9, exon10))
parallel::stopCluster(cl)
use$share <- use$exon9 / (use$exon9 + use$exon10)
use <- use[order(use$share), ]
message(sprintf("exon 9's share of the two exons' coverage, over %d tissues: %.0f%% in %s to %.0f%% in %s; muscle %.0f%%, fibroblasts %.0f%%",
  nrow(use), 100 * use$share[1], use$tissue[1], 100 * use$share[nrow(use)], use$tissue[nrow(use)],
  100 * use$share[use$tissue == "Muscle Skeletal"], 100 * use$share[use$tissue == "Cells fibrobl cult"]))

# --- the residues on the M2 tetramer ----------------------------------------
pkm2 <- pdb_structure("3SRD") # human M2 with its activator, fructose 1,6-bisphosphate
m <- map_protein(pkm2, m2)
r <- structure_residues(pkm2, m)
lines <- strsplit(pkm2$text, "\n")[[1]]
atoms <- do.call(rbind, strsplit(trimws(grep("^(ATOM|HETATM)", lines, value = TRUE)), "\\s+"))
colnames(atoms) <- sub("^_atom_site\\.(\\S+).*", "\\1", grep("^_atom_site\\.", lines, value = TRUE))
atoms <- as.data.frame(atoms)
atoms[c("Cartn_x", "Cartn_y", "Cartn_z")] <- lapply(atoms[c("Cartn_x", "Cartn_y", "Cartn_z")], as.numeric)
atoms$protein_pos <- r$protein_pos[match(paste(atoms$auth_asym_id, atoms$auth_seq_id),
  ifelse(r$polymer, paste(r$chain, r$residue), NA))]
polymer <- atoms$group_PDB == "ATOM"
chain_a <- atoms[polymer & atoms$auth_asym_id == "A", ]
# chain A's residues with an atom within `cutoff` of any atom of `others`
touching <- function(others, cutoff) {
  d2 <- outer(chain_a$Cartn_x, others$Cartn_x, "-")^2 + outer(chain_a$Cartn_y, others$Cartn_y, "-")^2 +
    outer(chain_a$Cartn_z, others$Cartn_z, "-")^2
  sort(unique(chain_a$protein_pos[apply(d2, 1, min) < cutoff^2]))
}
near_b <- touching(atoms[polymer & atoms$auth_asym_id == "B", ], 4.5)
near_c <- touching(atoms[polymer & atoms$auth_asym_id == "C", ], 4.5)
near_fbp <- touching(atoms[atoms$auth_comp_id == "FBP", ], 4)
inside <- function(p) sum(p >= swapped[1] & p <= swapped[2])
message(sprintf("chain A touches chain B with %d residues, %d in the swapped stretch, %d of them where M1 and M2 differ; chain C with %d, %d in it",
  length(near_b), inside(near_b), sum(near_b %in% differ), length(near_c), inside(near_c)))
width <- diff(swapped)
windows <- vapply(seq_len(nchar(m2) - width), function(s) sum(near_b >= s & near_b <= s + width), 0L)
message(sprintf("a stretch of that length holds %.0f of them on average", mean(windows)))
message("within 4 A of the activator: ", paste(near_fbp, collapse = " "), "; of these M1 changes ",
  paste0(letters2[intersect(near_fbp, differ)], intersect(near_fbp, differ), letters1[intersect(near_fbp, differ)]))

# --- the linked figure ------------------------------------------------------
M1 <- "#6a3d9a"
M2 <- "#e8702a"
chains <- c(A = "#3466a8", B = "#7cbf8a", C = "#a9cbe8", D = "#e3b7cb")
shown <- c(exon10$start - 2300, exon9$end + 3800)
genome_x <- function(labels = waiver()) {
  scale_x_reverse(limits = rev(shown), expand = c(0, 0), labels = labels, oob = scales::oob_keep)
}
panel_theme <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank(),
  axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 1),
  plot.title = element_text(size = 9, face = "bold"), plot.title.position = "plot")
drawn <- unique(rbind(exons1, exons2)[c("start", "end")])
drawn <- drawn[drawn$end > shown[1] & drawn$start < shown[2], ]
drawn <- drawn[order(-drawn$start), ]
drawn$exon <- 8:11 # as the literature numbers them, exon 1 being untranslated
drawn$fill <- c("grey50", M1, M2, "grey50")
gene_panel <- ggplot(drawn) +
  annotate("segment", x = shown[1], xend = shown[2], y = 0, yend = 0, linewidth = 0.4) +
  geom_rect(aes(xmin = start, xmax = end, ymin = -1, ymax = 1, fill = fill)) +
  geom_text(aes((start + end) / 2, 1.4, label = exon), vjust = 0, size = 2.8) +
  scale_fill_identity() + genome_x(scales::label_comma()) + ylim(-1, 3) +
  labs(x = NULL, y = "PKM exons", title = "PKM on chr15, its 5' end to the left: exon 9 makes M1, exon 10 makes M2") +
  panel_theme + theme(axis.text.y = element_blank())
coverage <- function(track, label, title) {
  w <- jbrowse_wiggle(bigwig(tracks[[track]]), sprintf("chr15:%d-%d", shown[1], shown[2]), width = 1600)
  ggplot(w$marks) +
    geom_rect(aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf, fill = fill), data = drawn[2:3, ], alpha = 0.2) +
    geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = score), fill = "grey30") +
    scale_fill_identity() + genome_x() + labs(x = NULL, y = label, title = title) +
    panel_theme + theme(axis.text.x = element_blank())
}
muscle_panel <- coverage("gtexCovMuscleSkeletal", "muscle", "RNA-seq coverage, GTEx: skeletal muscle uses exon 9")
fibroblast_panel <- coverage("gtexCovCellsCulturedfibroblasts", "fibroblasts", "Cultured fibroblasts use exon 10")
named <- c(`Cells fibrobl cult` = "fibroblasts", Lung = "lung", `Artery Aorta` = "aorta", `Heart Left Ventr` = "heart", `Brain Cortex` = "brain cortex", `Muscle Skeletal` = "muscle")
use$label <- unname(named[use$tissue])
use_panel <- ggplot(use, aes(share, 0)) +
  geom_point(aes(fill = share), shape = 21, size = 2, stroke = 0.3) +
  ggrepel::geom_text_repel(aes(label = label), data = use[!is.na(use$label), ], size = 2.5, seed = 1, nudge_y = 0.6,
    direction = "x", segment.size = 0.2, min.segment.length = 0) +
  scale_fill_gradient(low = M2, high = M1, guide = "none") +
  scale_x_continuous(limits = c(0, 1), labels = scales::label_percent()) + ylim(-0.2, 1) +
  labs(x = NULL, y = "exon 9's\nshare", title = sprintf("The same choice in %d GTEx tissues, one donor each", nrow(use))) +
  panel_theme + theme(axis.text.y = element_blank())

lanes <- c("M1 and M2 differ", "touches chain B", "touches chain C", "touches the activator")
tiles <- data.frame(protein_pos = c(differ, near_b, near_c, near_fbp),
  lane = rep(lanes, c(length(differ), length(near_b), length(near_c), length(near_fbp))))
lane_panel <- ggplot(tiles, aes(protein_pos, factor(lane, rev(lanes)))) +
  annotate("rect", xmin = swapped[1] - 0.5, xmax = swapped[2] + 0.5, ymin = -Inf, ymax = Inf, fill = M2, alpha = 0.2) +
  geom_tile(aes(fill = lane), height = 0.75, width = 1) +
  scale_fill_manual(values = setNames(c(M2, chains[["B"]], chains[["C"]], "grey15"), lanes), guide = "none") +
  scale_x_continuous(limits = c(0, nchar(m2) + 1), expand = c(0, 0), breaks = c(1, 100, 200, 300, 400, 500, nchar(m2))) +
  labs(x = "PKM2 residue, the stretch exon 10 encodes shaded", y = NULL,
    title = "Chain A residue by residue") + panel_theme

by_part <- function(d) {
  d <- d[d$polymer, ]
  in_exon <- d$chain == "A" & d$protein_pos >= swapped[1] & d$protein_pos <= swapped[2]
  d$part <- ifelse(in_exon %in% TRUE, "exon 10", d$chain)
  d
}
activator <- ~ subset(.x, residue_name == "FBP")
k433 <- data.frame(chain = "A", residue = 433)
structure_plot <- ggprotein(m) +
  geom_backbone(aes(colour = part), data = by_part) +
  scale_colour_manual(values = c(chains, "exon 10" = M2), breaks = c("exon 10", names(chains)),
    labels = c("chain A, exon 10", "chain A, the rest", paste("chain", c("B", "C", "D"))), name = NULL) +
  geom_residue(data = activator, fill = "grey15", size = 2.6) +
  geom_residue(data = k433, fill = M2, size = 3) +
  geom_residue_label(aes(label = "K433"), data = k433, nudge_x = -24, nudge_y = -14) +
  geom_residue_label(aes(label = "activator"), data = ~ subset(.x, residue_name == "FBP" & chain == "B"),
    nudge_x = 26, nudge_y = -4)
structure_panel <- structure_plot +
  labs(title = "The M2 tetramer (3SRD): exon 10's stretch lies between chains A and B, K433 beside the activator") +
  theme(plot.title = element_text(size = 9, face = "bold"), plot.title.position = "plot")
figure <- gene_panel / muscle_panel / fibroblast_panel / use_panel / lane_panel / structure_panel +
  plot_layout(heights = c(0.5, 0.6, 0.6, 0.5, 0.8, 4.2)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))
ggsave(file.path(out, "pkm-linked.png"), figure, width = 8, height = 10, dpi = 150, bg = "white")
if (nzchar(Sys.which(getOption("ggprotein3d.pymol", "pymol")))) {
  pymol_save(structure_plot, file.path(out, "pkm-pymol.png"), width = 1400, height = 1200, dpi = 200)
} else {
  message("no PyMOL: pkm-pymol.png not drawn")
}
