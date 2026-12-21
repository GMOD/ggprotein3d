# Draws the gallery in docs/gallery.md: each figure as ggplot2 draws it and as PyMOL
# ray-traces the same plot. Fetches its data from UCSC, RCSB, UniProt and
# AlphaFold DB; needs PyMOL (`pip install pymol-open-source`, or
# options(ggprotein3d.pymol = <path>)) and patchwork.
#   Rscript tools/gallery.R <out dir>
#   python3 tools/to-webp.py <out dir>   # into man/figures/gallery
devtools::load_all(quiet = TRUE)
library(ggplot2)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
# name some figures after the out dir to draw only those
only <- commandArgs(TRUE)[-1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
uniprot_seq <- function(acc) {
  fa <- readLines(sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", acc))
  paste(fa[-1], collapse = "")
}
legend_inside <- theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
  legend.justification = c(1, 1))
# for a structure that fills its panel, whose legend inside would cover it
legend_below <- theme(legend.position = "bottom", legend.box = "vertical")
# The gallery shows each image about 400 px wide, so each is drawn on a page
# three quarters the size it names, at 200 dpi, which its 11 pt labels and
# legends stay legible at; PyMOL's on the structure's page, its spheres and
# labels as large as ggplot2's
save <- function(name, p, ggplot_plot = p, width = 7, height = 5.6) {
  if (length(only) && !name %in% only) return(invisible())
  ggsave(file.path(out, paste0(name, "-ggplot.png")), ggplot_plot,
    width = width * 0.75, height = height * 0.75, dpi = 200, bg = "white")
  pymol_save(p, file.path(out, paste0(name, "-pymol.png")),
    width = 1400, height = 1120, dpi = 1400 / (7 * 0.75))
  message("drew ", name)
}

tp53 <- uniprot_seq("P04637")
tx <- transcript_map(read.csv(ex("NM_000546.6.cds.csv")))

# CA neighbours within a cutoff, and the nearest distance from each row of a
# to any row of b
ca_count <- function(d, cutoff = 10) {
  rowSums(as.matrix(stats::dist(d[, c("x", "y", "z")])) < cutoff) - 1
}
nearest <- function(a, b) {
  d <- sqrt(outer(a$x, b$x, "-")^2 + outer(a$y, b$y, "-")^2 + outer(a$z, b$z, "-")^2)
  apply(d, 1, min)
}

# 1. AlphaFold's confidence, in AlphaFold DB's own bands: p53 folds two
# domains and leaves the rest disordered, and its hotspots sit in the core
af <- alphafold_structure("P04637")
af_regions <- cut(af$residues$residue, c(0, 93, 292, 324, 356, 393),
  labels = c("1-93", "DNA-binding 94-292", "linker 293-324", "tetramerization 325-356", "357-393"))
print(round(tapply(af$residues$plddt, af_regions, median)))
print(round(tapply(af$residues$plddt < 70, af_regions, mean), 2))
save("plddt", ggprotein(af, view = protein_view(turn = 20)) +
  geom_backbone(aes(colour = plddt)) +
  scale_colour_stepsn(
    colours = c("#FF7D45", "#FFDB13", "#65CBF3", "#0053D6"),
    breaks = c(50, 70, 90), limits = c(0, 100), name = "pLDDT"
  ) +
  geom_residue(data = data.frame(residue = c(175, 248, 273)), fill = "#d1007a", size = 4) +
  # set apart, as the three sit within a few angstroms of one another
  geom_residue_label(data = data.frame(residue = 175), nudge_x = 6, nudge_y = 5) +
  geom_residue_label(data = data.frame(residue = 248), nudge_x = -9, nudge_y = 4) +
  geom_residue_label(data = data.frame(residue = 273), nudge_x = -6, nudge_y = -6) +
  legend_inside)

# 2. ClinVar's TP53 missense variants, from the genome onto the crystal:
# pathogenic ones are buried, benign ones on the surface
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
# chain B, the core domain that sits in the DNA's major groove
placed <- genome_to_residue(data.frame(pos = missense$chromStart + 1, class = missense$class), tx, m1tup,
  chains = "all")
placed <- placed[!is.na(placed$residue) & placed$chain == "B", ]
sites <- aggregate(pos ~ chain + residue + class, placed, length)
names(sites)[names(sites) == "pos"] <- "variants"
# a residue with both keeps its pathogenic count
sites <- sites[order(sites$class != "pathogenic"), ]
sites <- sites[!duplicated(sites[c("chain", "residue")]), ]
tup_b <- structure_residues(tup, m1tup)
tup_b <- tup_b[tup_b$chain == "B" & tup_b$polymer, ]
tup_b$neighbours <- ca_count(tup_b)
sites <- merge(sites, tup_b[c("chain", "residue", "neighbours")])
print(aggregate(neighbours ~ class, sites, median))
message("pathogenic vs benign burial, Wilcoxon p = ",
  signif(wilcox.test(neighbours ~ class, sites)$p.value, 2))
class_fill <- c(pathogenic = "#c0143c", benign = "#2c7fb8")
clinvar_plot <- ggprotein(m1tup, view = protein_view(turn = 30, tilt = 50)) +
  geom_backbone(aes(colour = ifelse(chain %in% c("E", "F"), "DNA", paste("chain", chain)))) +
  scale_colour_manual(values = c(`chain A` = "#c4dcbc", `chain B` = "#d4d8de", `chain C` = "#d7cbe8",
    DNA = "#e1a95f"), name = NULL) +
  geom_residue(aes(fill = class, size = variants), data = sites) +
  scale_fill_manual(values = class_fill, name = "ClinVar,\non chain B") +
  scale_size_area(max_size = 6, name = "missense\nvariants",
    guide = guide_legend(override.aes = list(fill = "grey60"))) +
  theme(legend.position = "right")
burial_plot <- ggplot(sites, aes(neighbours, class, colour = class)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey55") +
  geom_jitter(height = 0.15, width = 0.3, size = 1.3, alpha = 0.8) +
  scale_colour_manual(values = class_fill, guide = "none") +
  labs(x = "C\u03b1 within 10 \u00c5\n(more is more buried)", y = NULL) +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
save("clinvar", clinvar_plot,
  patchwork::wrap_plots(clinvar_plot, burial_plot, ncol = 2, widths = c(3, 1)),
  width = 8.4)

# 3. AlphaMissense, each residue's mean pathogenicity over its substitutions:
# it falls with distance from the catalytic C124
pten <- alphafold_structure("P60484")
# AlphaFold DB refuses an agent that is not a browser; read_text() sends one
am <- utils::read.csv(text = read_text("https://alphafold.ebi.ac.uk/files/AF-P60484-F1-aa-substitutions.csv"))
am$protein_pos <- as.integer(gsub("\\D", "", am$protein_variant))
am_res <- aggregate(am_pathogenicity ~ protein_pos, am, mean)
pten_res <- merge(pten$residues, am_res, by.x = "residue", by.y = "protein_pos")
pten_res$to_c124 <- nearest(pten_res, pten_res[pten_res$residue == 124, ])
# the phosphatase and C2 domains; the C-terminal tail is disordered
pten_folded <- pten_res[pten_res$residue <= 351, ]
print(aggregate(am_pathogenicity ~ cut(to_c124, c(0, 10, 20, 30, 40, 80)), pten_folded, mean))
am_scale <- function() {
  scale_colour_gradient2(low = "#3b6fb6", mid = "#f2f2f2", high = "#c0143c", midpoint = 0.5,
    limits = c(0, 1), name = "AlphaMissense\nmean")
}
am_plot <- ggprotein(pten, view = protein_view(turn = -30, tilt = 20)) +
  geom_backbone(aes(colour = am_pathogenicity), data = function(d) merge(d, am_res, all.x = TRUE)) +
  am_scale() +
  geom_residue(data = data.frame(residue = 124), fill = "#ffd21f", size = 4) +
  geom_residue_label(aes(label = "C124 (catalytic)"), data = data.frame(residue = 124)) +
  legend_inside
distance_plot <- ggplot(pten_folded, aes(to_c124, am_pathogenicity, colour = am_pathogenicity)) +
  geom_point(size = 1.1) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "grey25", linewidth = 0.6) +
  am_scale() + guides(colour = "none") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "\u00c5 from C124 (C\u03b1)", y = "AlphaMissense mean") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
save("alphamissense", am_plot,
  patchwork::wrap_plots(am_plot, distance_plot, ncol = 2, widths = c(2.4, 1)),
  width = 8.4)

# 4. A drug's pocket: KRAS G12C and sotorasib, residues near the ligand. The
# pocket lies under switch II, in the GDP state
kras <- pdb_structure("6OIM")
mk <- map_protein(kras, uniprot_seq("P01116"))
r <- structure_residues(kras, mk)
lig <- r[r$residue_name == "MOV", c("x", "y", "z")]
r$to_ligand <- sqrt((r$x - lig$x)^2 + (r$y - lig$y)^2 + (r$z - lig$z)^2)
pocket <- r[r$polymer & r$to_ligand < 9, c("chain", "residue")]
message("pocket residues: ", paste(pocket$residue, collapse = ", "))
kras_regions <- function(d) {
  d$region <- ifelse(d$residue %in% 10:17, "P-loop", ifelse(d$residue %in% 30:38, "switch I",
    ifelse(d$residue %in% 59:76, "switch II", ifelse(d$residue %in% 87:104, "\u03b13 helix", "rest"))))
  d
}
save("pocket", ggprotein(mk, view = protein_view(turn = 300, tilt = -30)) +
  geom_backbone(aes(colour = region), data = kras_regions) +
  scale_colour_manual(values = c("P-loop" = "#7a5195", "switch I" = "#9fb9d9", "switch II" = "#2a8c82",
    "\u03b13 helix" = "#8fc98a", rest = "#d4d8de"), breaks = c("P-loop", "switch I", "switch II", "\u03b13 helix"),
    name = NULL) +
  geom_residue(data = pocket, fill = "grey30", size = 2.2, mark = "stick") +
  geom_residue(data = ~ subset(.x, residue_name == "GDP"), fill = "grey55", size = 3, mark = "stick") +
  geom_residue_label(aes(label = "GDP"), data = ~ subset(.x, residue_name == "GDP"), nudge_x = 6) +
  geom_residue(data = ~ subset(.x, residue_name == "MOV"), fill = "#e66100", size = 5, mark = "stick") +
  geom_residue_label(aes(label = "sotorasib"), data = ~ subset(.x, residue_name == "MOV"), nudge_x = -7, nudge_y = -5) +
  geom_residue(data = data.frame(residue = 12), fill = "#d1007a", size = 3.5) +
  geom_residue_label(data = data.frame(residue = 12)) +
  legend_inside)

# 5. An interface computed in R: PD-1 against PD-L1, with unbound PD-1 (3RRQ)
# laid on it, whose CC' loop sits 8 A from where it grips PD-L1
pd <- pdb_structure("4ZQK")
rp <- pd$residues[pd$residues$polymer, ]
d <- as.matrix(stats::dist(rp[, c("x", "y", "z")]))
other <- outer(rp$chain, rp$chain, `!=`)
rp$interface <- rowSums(d < 9 & other) > 0
roles <- data.frame(chain = rp$chain, residue = rp$residue, ins_code = rp$ins_code,
  role = paste(ifelse(rp$chain == "A", "PD-L1", "PD-1"), ifelse(rp$interface, "interface", "")))
pd1_seq <- uniprot_seq("Q15116")
pd1_bound <- map_protein(pd, pd1_seq)
pd1_apo <- superpose(map_protein(pdb_structure("3RRQ"), pd1_seq), pd1_bound)
pd1_ca <- function(m) {
  r <- structure_residues(m$structure, m)
  r[r$chain == m$chain & !is.na(r$protein_pos), c("protein_pos", "x", "y", "z")]
}
pd1_pair <- merge(pd1_ca(pd1_bound), pd1_ca(pd1_apo), by = "protein_pos", suffixes = c("", ".apo"))
pd1_pair$moved <- sqrt((pd1_pair$x - pd1_pair$x.apo)^2 + (pd1_pair$y - pd1_pair$y.apo)^2 +
  (pd1_pair$z - pd1_pair$z.apo)^2)
print(pd1_pair[pd1_pair$moved > 4, c("protein_pos", "moved")])
message("PD-1's median move: ", round(median(pd1_pair$moved), 2), " A")
cc_loop <- 70:80
save("interface", ggprotein(list(bound = pd1_bound, unbound = pd1_apo), view = protein_view(turn = 0, tilt = -30)) +
  geom_backbone(aes(colour = trimws(role)), data = function(d) {
    d <- merge(d, roles, all.x = TRUE)
    d$role[d$structure == "unbound"] <- "PD-1 unbound, CC' loop"
    d[d$structure == "bound" | d$protein_pos %in% cc_loop, ]
  }) +
  scale_colour_manual(values = c(
    "PD-L1" = "#c6d9ec", "PD-L1 interface" = "#2166ac",
    "PD-1" = "#f4d6c4", "PD-1 interface" = "#d6604d", "PD-1 unbound, CC' loop" = "#4d4d4d"
  ), name = NULL) +
  geom_residue_label(aes(label = "CC' loop"), data = data.frame(chain = "B", residue = 75), nudge_x = 6) +
  legend_inside)

# 6. One protein in 1D and 3D: ClinVar's pathogenic missense counts along
# p53, and on its AlphaFold model, composed with patchwork
maf <- map_protein(af, tp53)
counts <- genome_to_residue(data.frame(pos = missense$chromStart + 1, class = missense$class), tx, maf)
counts <- aggregate(pos ~ protein_pos, counts[counts$class == "pathogenic" & !is.na(counts$protein_pos), ], length)
names(counts)[2] <- "variants"
message("pathogenic missense in the DNA-binding domain (94-292): ", sum(counts$variants[counts$protein_pos %in% 94:292]),
  " of ", sum(counts$variants))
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

# 7. One base to one contact: the sickle cell variant rs334, from its place
# on chr11 to the valine that joins two hemoglobin molecules in the fibre
hbs <- pdb_structure("2HBS")
refseq <- jsonlite::fromJSON(paste0(
  "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;",
  "chrom=chr11;start=5225000;end=5229000"
))$ncbiRefSeqSelect
hbb_tx <- refseq[refseq$name2 == "HBB", ]
ends <- function(x) as.integer(strsplit(x, ",")[[1]])
hbb_cds <- data.frame(chrom = "chr11",
  start = pmax(ends(hbb_tx$exonStarts), hbb_tx$cdsStart) + 1,
  end = pmin(ends(hbb_tx$exonEnds), hbb_tx$cdsEnd), strand = hbb_tx$strand)
# chain H is the beta chain whose valine 6 reaches the next molecule
mh <- map_protein(hbs, uniprot_seq("P68871"), chain = "H")
rs334 <- genome_to_residue(data.frame(pos = 5227002), transcript_map(hbb_cds), mh)
molecules <- function(d) {
  d$part <- paste(ifelse(d$chain %in% c("A", "B", "C", "D"), "molecule 1", "molecule 2"),
    ifelse(d$chain %in% c("B", "D", "F", "H"), "\u03b2", "\u03b1"))
  d
}
pocket_sites <- data.frame(site = c("B:85", "B:88"))
save("sickle", ggprotein(mh, view = protein_view(turn = 180)) +
  geom_backbone(aes(colour = part), data = molecules) +
  scale_colour_manual(values = c(
    "molecule 1 \u03b1" = "#d9dee6", "molecule 1 \u03b2" = "#8fb3d9",
    "molecule 2 \u03b1" = "#eadfd3", "molecule 2 \u03b2" = "#e3a878"
  ), name = NULL) +
  geom_residue(data = pocket_sites, fill = "#2b8c8c", size = 3) +
  geom_residue_label(aes(label = "F85, L88"), data = data.frame(site = "B:88"), nudge_x = -7, nudge_y = -4) +
  geom_residue(data = rs334, fill = "#d1007a", size = 4) +
  geom_residue_label(aes(label = "V6 (rs334)"), data = rs334, nudge_x = 6, nudge_y = 4) +
  geom_distance("H:6", "B:88", label = FALSE) +
  theme(legend.position = "bottom"))

# 8. What moves when KRAS switches on: the GDP state superposed on the GTP
# state, each residue colored by how far its CA moved
kras_seq <- uniprot_seq("P01116")
kras_on <- map_protein(pdb_structure("6GOD"), kras_seq)
kras_off <- superpose(map_protein(pdb_structure("4OBE"), kras_seq, chain = "A"), kras_on)
ca <- function(m) {
  r <- structure_residues(m$structure, m)
  r[r$chain == m$chain & !is.na(r$protein_pos), c("protein_pos", "x", "y", "z")]
}
pair <- merge(ca(kras_on), ca(kras_off), by = "protein_pos", suffixes = c("", ".off"))
pair$moved <- sqrt((pair$x - pair$x.off)^2 + (pair$y - pair$y.off)^2 + (pair$z - pair$z.off)^2)
switches <- c(28:40, 57:72) # switch I and II, with a few residues either side
hotspots <- data.frame(residue = c(12, 13, 61))
save("switch", ggprotein(list(GTP = kras_on, GDP = kras_off), view = protein_view(turn = 270, tilt = 15)) +
  geom_backbone(aes(colour = moved), data = function(d) {
    d <- merge(d[d$chain == "A", ], pair[c("protein_pos", "moved")], all.x = TRUE)
    # the GDP state only at the switches, in the scale's na.value
    d$moved[d$structure == "GDP"] <- NA
    d[d$structure == "GTP" | d$protein_pos %in% switches, ]
  }) +
  scale_colour_gradient(low = "#dfe3e8", high = "#c0143c", limits = c(0, 5), oob = scales::squish,
    na.value = "#2c7fb8", name = "GTP state:\nC\u03b1 moved (\u00c5)") +
  geom_residue(data = ~ subset(.x, structure == "GTP" & residue_name == "GNP"),
    fill = "#4d4d4d", size = 4, mark = "stick") +
  geom_residue(data = hotspots, fill = "#f2b705", size = 3.2) +
  geom_residue_label(data = data.frame(residue = 12), nudge_x = 3, nudge_y = -6) +
  geom_residue_label(data = data.frame(residue = 13), nudge_x = 6, nudge_y = 1) +
  geom_residue_label(data = data.frame(residue = 61)) +
  # beside the structure, which the colour bar would cover inside the panel
  theme(legend.position = "right"))
print(pair[pair$protein_pos %in% c(12, 13, 61), c("protein_pos", "moved")])
print(summary(pair$moved[!pair$protein_pos %in% switches]))

# 9. What an isoform keeps of an interface: RAD51C isoform 2's AlphaFold
# model, 134 of the canonical 376 residues, laid on the canonical chain of
# AlphaFold DB's predicted RAD51C-XRCC3 complex through the stretch both fold
# alike, as isoform-explorer superposes it
rad51c <- uniprot_seq("O43502")
complex <- map_protein(read_structure("https://alphafold.ebi.ac.uk/files/AF-0000000210436430-model_v1.cif"),
  rad51c, chain = "A")
isoform <- superpose(map_protein(alphafold_structure("O43502-2"), rad51c), complex, on = 90:134)
cr <- complex$structure$residues
xrcc3 <- as.matrix(cr[cr$chain == "B", c("x", "y", "z")])
contacts <- cr[cr$chain == "A", c("chain", "residue")]
contacts$to_xrcc3 <- apply(as.matrix(cr[cr$chain == "A", c("x", "y", "z")]), 1,
  function(p) min(sqrt(colSums((t(xrcc3) - p)^2))))
contacts <- contacts[contacts$to_xrcc3 < 8, ]
contacts$isoform <- ifelse(contacts$residue <= 134, "kept", "lost")
message("RAD51C residues within 8 A of XRCC3: ", nrow(contacts), ", of them in isoform 2: ",
  sum(contacts$isoform == "kept"))
rad_parts <- function(d) {
  # the complex's disordered tails, below pLDDT 50, left out
  d <- d[d$structure == "isoform 2" | d$plddt >= 50, ]
  d$part <- ifelse(d$structure == "isoform 2", "RAD51C isoform 2 (O43502-2)",
    ifelse(d$chain == "B", "XRCC3",
      ifelse(d$protein_pos <= 134, "RAD51C 1-134, in both", "RAD51C 135-376, canonical only")))
  d
}
save("isoform", ggprotein(list(complex = complex, `isoform 2` = isoform), view = protein_view(tilt = -60)) +
  geom_backbone(aes(colour = part), data = rad_parts) +
  scale_colour_manual(values = c(
    "RAD51C isoform 2 (O43502-2)" = "#2c7fb8", "RAD51C 1-134, in both" = "#9a9a9a",
    "RAD51C 135-376, canonical only" = "#d9c6e8", "XRCC3" = "#f2c49b"
  ), name = NULL, guide = guide_legend(ncol = 2)) +
  geom_residue(aes(fill = isoform), data = contacts, size = 1.8) +
  scale_fill_manual(values = c(kept = "#2c7fb8", lost = "#c0143c"), name = "contacts with XRCC3") +
  legend_below)

# 10. An interface only some isoforms carry: AlphaFold DB's predicted complex
# of APP with the protease KLK11, APP colored by the isoforms that carry each
# residue. APP695, the neuronal isoform, lacks residues 289-363, the Kunitz
# protease-inhibitor domain and OX-2
app <- uniprot_seq("P05067")
app_klk11 <- map_protein(read_structure("https://alphafold.ebi.ac.uk/files/AF-0000000210569523-model_v1.cif"),
  app, chain = "A")
# APP751's own model, which keeps the Kunitz domain and not OX-2, folds it
# as the complex does
kunitz_fit <- attr(superpose(map_protein(alphafold_structure("P05067-8"), app), app_klk11, on = 289:344),
  "superposition")
ar <- app_klk11$structure$residues
klk11 <- as.matrix(ar[ar$chain == "B", c("x", "y", "z")])
app_contacts <- ar[ar$chain == "A", c("chain", "residue")]
app_contacts$to_klk11 <- apply(as.matrix(ar[ar$chain == "A", c("x", "y", "z")]), 1,
  function(p) min(sqrt(colSums((t(klk11) - p)^2))))
app_contacts <- app_contacts[app_contacts$to_klk11 < 8, ]
message("APP residues within 8 A of KLK11: ", nrow(app_contacts), " (", paste(range(app_contacts$residue), collapse = "-"),
  "); APP751's Kunitz domain on the complex's: ", sprintf("%.2f A over %d CA", kunitz_fit$rmsd, kunitz_fit$pairs))
app_parts <- function(d) {
  # APP's folded domains, E1, Kunitz with OX-2, and E2; its linkers and tail
  # are disordered in the model
  folded <- d$chain == "B" | d$protein_pos %in% c(18:190, 287:364, 374:565)
  d <- d[folded & d$plddt >= 50, ]
  d$part <- ifelse(d$chain == "B", "KLK11",
    ifelse(d$protein_pos %in% 289:344, "Kunitz domain: APP770, APP751",
      ifelse(d$protein_pos %in% 345:363, "OX-2: APP770", "APP770, APP751, APP695")))
  d
}
save("kunitz", ggprotein(app_klk11, view = protein_view(turn = 270)) +
  geom_backbone(aes(colour = part), data = app_parts) +
  scale_colour_manual(values = c(
    "APP770, APP751, APP695" = "#b8c4d6", "Kunitz domain: APP770, APP751" = "#e66100",
    "OX-2: APP770" = "#8c6bb1", KLK11 = "#e6d3a3"
  ), name = NULL, guide = guide_legend(ncol = 2)) +
  geom_residue(data = app_contacts, fill = "#c0143c", size = 2.2) +
  legend_below)

# 11. Facets: ClinVar's TP53 missense variants split by significance, one
# panel each, on AlphaFold's whole chain. The backbone layer has no `class`
# column, so ggplot2 draws it in every panel; the variants split. Pathogenic
# ones keep to the DNA-binding domain, benign ones spread over the chain, and
# the uncertain ones fall between, AlphaMissense calling about half of them
# likely pathogenic. PyMOL draws one panel, so this figure is ggplot2's alone
significance <- ifelse(grepl("^(Pathogenic|Likely pathogenic)", clinvar$clinSign), "Pathogenic",
  ifelse(grepl("^(Benign|Likely benign)", clinvar$clinSign), "Benign",
    ifelse(grepl("^Uncertain", clinvar$clinSign), "Uncertain", NA)))
is_missense <- clinvar$molConseq == "missense variant" & clinvar$type == "single nucleotide variant"
variants <- cbind(class = significance[is_missense], genome_to_protein(tx, clinvar$chromStart[is_missense] + 1))
variants <- variants[!is.na(variants$class) & !is.na(variants$protein_pos), ]
am53 <- utils::read.csv(text = read_text("https://alphafold.ebi.ac.uk/files/AF-P04637-F1-aa-substitutions.csv"))
am53$protein_pos <- as.integer(gsub("\\D", "", am53$protein_variant))
am53_res <- aggregate(am_pathogenicity ~ protein_pos, am53, mean)
variants$am <- am53_res$am_pathogenicity[match(variants$protein_pos, am53_res$protein_pos)]
variants$dbd <- variants$protein_pos %in% 94:292
print(aggregate(cbind(dbd, likely_pathogenic = am > 0.564) ~ class, variants, mean))
n <- table(variants$class)
by_class <- aggregate(pos ~ class + protein_pos, variants, length)
names(by_class)[names(by_class) == "pos"] <- "variants"
by_class$residue <- by_class$protein_pos
by_class$am_pathogenicity <- am53_res$am_pathogenicity[match(by_class$residue, am53_res$protein_pos)]
by_class$class <- factor(by_class$class, c("Pathogenic", "Uncertain", "Benign"),
  labels = sprintf("%s (%d)", c("Pathogenic", "Uncertain", "Benign"), n[c("Pathogenic", "Uncertain", "Benign")]))
facet_plot <- ggprotein(af, view = protein_view(turn = 20)) +
  geom_backbone(colour = "grey80") +
  geom_residue(aes(size = variants, fill = am_pathogenicity), data = by_class) +
  scale_fill_gradient2(low = "#3b6fb6", mid = "#f2f2f2", high = "#c0143c", midpoint = 0.5,
    limits = c(0, 1), name = "AlphaMissense\nmean") +
  scale_size_area(max_size = 3.5, name = "ClinVar missense\nvariants",
    guide = guide_legend(override.aes = list(fill = "grey60"))) +
  facet_wrap(~class) +
  theme(legend.position = "bottom", strip.text = element_text(size = 11))
if (!length(only) || "facets" %in% only) {
  ggsave(file.path(out, "facets-ggplot.png"), facet_plot, width = 10 * 0.75, height = 4 * 0.75 * 1.15,
    dpi = 200, bg = "white")
  message("drew facets")
}
