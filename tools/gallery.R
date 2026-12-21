# Draws the README gallery: each figure as ggplot2 draws it and as PyMOL
# ray-traces the same plot. Fetches its data from UCSC, RCSB, UniProt and
# AlphaFold DB; needs PyMOL (`pip install pymol-open-source`, or
# options(ggprotein3d.pymol = <path>)) and patchwork.
#   Rscript tools/gallery.R <out dir>
#   python3 tools/to-webp.py <out dir>   # into man/figures/gallery
devtools::load_all(quiet = TRUE)
library(ggplot2)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
uniprot_seq <- function(acc) {
  fa <- readLines(sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", acc))
  paste(fa[-1], collapse = "")
}
legend_inside <- theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
  legend.justification = c(1, 1))
save <- function(name, p, ggplot_plot = p, width = 7, height = 5.6) {
  ggsave(file.path(out, paste0(name, "-ggplot.png")), ggplot_plot,
    width = width, height = height, dpi = 150, bg = "white")
  pymol_save(p, file.path(out, paste0(name, "-pymol.png")),
    width = 1400, height = 1120, dpi = 200)
  message("drew ", name)
}

tp53 <- uniprot_seq("P04637")
tx <- transcript_map(read.csv(ex("NM_000546.6.cds.csv")))

# 1. AlphaFold's confidence, in AlphaFold DB's own bands
af <- alphafold_structure("P04637")
save("plddt", ggprotein(af, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  scale_colour_stepsn(
    colours = c("#FF7D45", "#FFDB13", "#65CBF3", "#0053D6"),
    breaks = c(50, 70, 90), limits = c(0, 100), name = "pLDDT"
  ) +
  geom_residue(data = data.frame(residue = c(175, 248, 273)), fill = "#d1007a", size = 4) +
  geom_residue_label(data = data.frame(residue = c(175, 248, 273))) +
  legend_inside)

# 2. ClinVar's TP53 missense variants, from the genome onto the crystal
clinvar <- jsonlite::fromJSON(paste0(
  "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=clinvarMain;",
  "chrom=chr17;start=7669608;end=7676594"
))$clinvarMain
missense <- clinvar[clinvar$molConseq == "missense variant" &
  clinvar$type == "single nucleotide variant", ]
missense$class <- ifelse(grepl("^(Pathogenic|Likely pathogenic)", missense$clinSign), "pathogenic",
  ifelse(grepl("^(Benign|Likely benign)", missense$clinSign), "benign", NA))
missense <- missense[!is.na(missense$class), ]
tup <- pdb_structure("1TUP")
m1tup <- map_protein(tup, tp53)
placed <- genome_to_residue(data.frame(pos = missense$chromStart + 1, class = missense$class), tx, m1tup)
placed <- placed[!is.na(placed$residue), ]
sites <- aggregate(pos ~ chain + residue + class, placed, length)
names(sites)[names(sites) == "pos"] <- "variants"
# a residue with both keeps its pathogenic count
sites <- sites[order(sites$class != "pathogenic"), ]
sites <- sites[!duplicated(sites[c("chain", "residue")]), ]
save("clinvar", ggprotein(m1tup, view = protein_view(turn = 30, tilt = 50)) +
  geom_backbone(aes(colour = ifelse(chain %in% c("E", "F"), "DNA", "p53"))) +
  scale_colour_manual(values = c(p53 = "#c9d3e0", DNA = "#e1a95f"), guide = "none") +
  geom_residue(aes(fill = class, size = variants), data = sites) +
  scale_fill_manual(values = c(pathogenic = "#c0143c", benign = "#2c7fb8"), name = "ClinVar") +
  scale_size_area(max_size = 6, name = "missense\nvariants") +
  legend_inside)

# 3. AlphaMissense, each residue's mean pathogenicity over its substitutions
pten <- alphafold_structure("P60484")
# AlphaFold DB refuses an agent that is not a browser; read_text() sends one
am <- utils::read.csv(text = read_text("https://alphafold.ebi.ac.uk/files/AF-P60484-F1-aa-substitutions.csv"))
am$protein_pos <- as.integer(gsub("\\D", "", am$protein_variant))
am_res <- aggregate(am_pathogenicity ~ protein_pos, am, mean)
save("alphamissense", ggprotein(pten, view = protein_view(turn = -30, tilt = 20)) +
  geom_backbone(aes(colour = am_pathogenicity), data = function(d) merge(d, am_res, all.x = TRUE)) +
  scale_colour_gradient2(low = "#3b6fb6", mid = "#f2f2f2", high = "#c0143c", midpoint = 0.5,
    limits = c(0, 1), name = "AlphaMissense\nmean") +
  geom_residue(data = data.frame(residue = 124), fill = "#ffd21f", size = 4) +
  geom_residue_label(aes(label = "C124 (catalytic)"), data = data.frame(residue = 124)) +
  legend_inside)

# 4. A drug's pocket: KRAS G12C and sotorasib, residues near the ligand
kras <- pdb_structure("6OIM")
mk <- map_protein(kras, uniprot_seq("P01116"))
r <- structure_residues(kras, mk)
lig <- r[r$residue_name == "MOV", c("x", "y", "z")]
r$to_ligand <- sqrt((r$x - lig$x)^2 + (r$y - lig$y)^2 + (r$z - lig$z)^2)
pocket <- r[r$polymer & r$to_ligand < 9, c("chain", "residue")]
save("pocket", ggprotein(mk, view = protein_view(turn = 300, tilt = -30)) +
  geom_backbone(colour = "#b8c4d6") +
  geom_residue(data = pocket, fill = "#3f8fa6", size = 2.2, mark = "stick") +
  geom_residue(data = ~ subset(.x, residue_name == "MOV"), fill = "#e66100", size = 5, mark = "stick") +
  geom_residue_label(aes(label = "sotorasib"), data = ~ subset(.x, residue_name == "MOV"), nudge_y = -6) +
  geom_residue(data = data.frame(residue = 12), fill = "#d1007a", size = 3.5) +
  geom_residue_label(data = data.frame(residue = 12)))

# 5. An interface computed in R: PD-1 against PD-L1
pd <- pdb_structure("4ZQK")
rp <- pd$residues[pd$residues$polymer, ]
d <- as.matrix(stats::dist(rp[, c("x", "y", "z")]))
other <- outer(rp$chain, rp$chain, `!=`)
rp$interface <- rowSums(d < 9 & other) > 0
roles <- data.frame(chain = rp$chain, residue = rp$residue, ins_code = rp$ins_code,
  role = paste(ifelse(rp$chain == "A", "PD-L1", "PD-1"), ifelse(rp$interface, "interface", "")))
save("interface", ggprotein(pd, view = protein_view(turn = 90)) +
  geom_backbone(aes(colour = trimws(role)), data = function(d) merge(d, roles, all.x = TRUE)) +
  scale_colour_manual(values = c(
    "PD-L1" = "#c6d9ec", "PD-L1 interface" = "#2166ac",
    "PD-1" = "#f4d6c4", "PD-1 interface" = "#d6604d"
  ), name = NULL) +
  legend_inside)

# 6. One protein in 1D and 3D: ClinVar's pathogenic missense counts along
# p53, and on its AlphaFold model, composed with patchwork
maf <- map_protein(af, tp53)
counts <- genome_to_residue(data.frame(pos = missense$chromStart + 1, class = missense$class), tx, maf)
counts <- aggregate(pos ~ protein_pos, counts[counts$class == "pathogenic" & !is.na(counts$protein_pos), ], length)
names(counts)[2] <- "variants"
domains <- data.frame(start = c(1, 94, 325), end = c(61, 292, 355),
  domain = c("transactivation", "DNA-binding", "tetramerization"))
dom_colours <- c("transactivation" = "#8da0cb", "DNA-binding" = "#66c2a5", "tetramerization" = "#fc8d62")
track <- ggplot(counts, aes(protein_pos, variants)) +
  geom_rect(aes(xmin = start, xmax = end, ymin = -2.5, ymax = -0.5, fill = domain),
    data = domains, inherit.aes = FALSE) +
  geom_segment(aes(xend = protein_pos, yend = 0), colour = "grey55") +
  geom_point(colour = "#c0143c", size = 1.4) +
  scale_fill_manual(values = dom_colours, name = NULL) +
  labs(x = "p53 residue", y = "pathogenic\nmissense") +
  theme_minimal(base_size = 10) + theme(legend.position = "top")
by_domain <- function(d) {
  d$domain <- NA_character_
  for (i in seq_len(nrow(domains))) {
    d$domain[!is.na(d$protein_pos) & d$protein_pos >= domains$start[i] & d$protein_pos <= domains$end[i]] <- domains$domain[i]
  }
  d
}
hot <- counts[counts$variants >= 5, ]
structure_plot <- ggprotein(maf, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = domain), data = by_domain) +
  scale_colour_manual(values = dom_colours, na.value = "grey80", guide = "none") +
  geom_residue(aes(size = variants), data = hot, fill = "#c0143c") +
  scale_size_area(max_size = 5, guide = "none")
save("track", structure_plot,
  patchwork::wrap_plots(track, structure_plot, ncol = 1, heights = c(1, 3)),
  height = 7)
