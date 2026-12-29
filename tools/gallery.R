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
    # each colour at the middle of its band, or ggplot2 blends neighbours
    values = c(25, 60, 80, 95) / 100,
    breaks = c(50, 70, 90), limits = c(0, 100), name = "pLDDT"
  ) +
  geom_residue(data = data.frame(residue = c(175, 248, 273)), fill = "#d1007a", size = 4) +
  # set apart, as the three sit within a few angstroms of one another
  geom_residue_label(data = data.frame(residue = c(175, 248, 273)), nudge_x = c(6, -9, -6), nudge_y = c(5, 4, -6)) +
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
# buried residues score high wherever they are, so the trend is also asked of
# residues equally buried: rank correlations, with and without burial
burial <- rank(ca_count(pten_folded))
from_site <- rank(pten_folded$to_c124)
score <- rank(pten_folded$am_pathogenicity)
message(sprintf("AlphaMissense against distance from C124: rho = %.2f, and %.2f with burial held fixed",
  cor(from_site, score), cor(resid(lm(from_site ~ burial)), resid(lm(score ~ burial)))))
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

# 5. An interface computed in R, and a drug that takes it: PD-1 bound to PD-L1
# (4ZQK) beside PD-1 bound to pembrolizumab (5GGS), in one frame. Facets, so
# ggplot2's alone
pd1_seq <- uniprot_seq("Q15116")
with_ligand <- map_protein(pdb_structure("4ZQK"), pd1_seq)
with_drug <- superpose(map_protein(pdb_structure("5GGS"), pd1_seq, chain = "Y"), with_ligand)
residues_of <- function(m, chains) {
  r <- structure_residues(m$structure, m)
  r[r$chain %in% chains & r$polymer, ]
}
pdl1 <- residues_of(with_ligand, "A")
fab <- residues_of(with_drug, c("C", "D")) # the Fab on PD-1 chain Y
touched <- function(m, partner) {
  r <- residues_of(m, m$chain)
  r$protein_pos[nearest(r, partner) < 8]
}
by_pdl1 <- touched(with_ligand, pdl1)
by_drug <- touched(with_drug, fab)
resolved <- intersect(residues_of(with_ligand, with_ligand$chain)$protein_pos, residues_of(with_drug, "Y")$protein_pos)
# only the residues both crystals resolve can be compared
by_pdl1 <- intersect(by_pdl1, resolved)
by_drug <- intersect(by_drug, resolved)
shared <- intersect(by_pdl1, by_drug)
message(sprintf("PD-1 residues touched by PD-L1: %d, by pembrolizumab: %d, by both: %d (%s), hypergeometric p = %.1g",
  length(by_pdl1), length(by_drug), length(shared), paste(shared, collapse = ", "),
  phyper(length(shared) - 1, length(by_pdl1), length(resolved) - length(by_pdl1), length(by_drug), lower.tail = FALSE)))
message(sprintf("PD-L1 CA within 4 A of one of the antibody's: %d of %d", sum(nearest(pdl1, fab) < 4), nrow(pdl1)))
partners <- c("PD-L1 (4ZQK)", "pembrolizumab (5GGS)")
interface_plot <- ggprotein(setNames(list(with_ligand, with_drug), partners),
  view = protein_view(turn = 0, tilt = -30)) +
  geom_backbone(aes(colour = part), data = function(d) {
    d$structure <- factor(d$structure, partners)
    ligand <- d$structure == partners[1]
    d$part <- ifelse(d$chain == ifelse(ligand, with_ligand$chain, "Y"),
      ifelse(d$protein_pos %in% shared, "PD-1, touched by both", "PD-1"),
      # the antibody's variable domains, which hold its binding site
      ifelse(ligand & d$chain == "A", "PD-L1",
        ifelse(!ligand & d$chain %in% c("C", "D") & d$residue <= 115, "pembrolizumab", NA)))
    d[d$polymer & !is.na(d$part), ]
  }) +
  scale_colour_manual(values = c("PD-1" = "#e4e6ea", "PD-1, touched by both" = "#c0143c", "PD-L1" = "#8fb3d9",
    pembrolizumab = "#e3a878"), name = NULL) +
  facet_wrap(~structure) +
  theme(legend.position = "bottom", strip.text = element_text(size = 11), plot.margin = margin(8, 4, 4, 4))
if (!length(only) || "interface" %in% only) {
  ggsave(file.path(out, "interface-ggplot.png"), interface_plot, width = 10 * 0.75, height = 5 * 0.75,
    dpi = 200, bg = "white")
  message("drew interface")
}

# 6. One base to one contact: the sickle cell variant rs334, from its place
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

# 7. What moves when KRAS switches on: the GDP state superposed on the GTP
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

# 8. An interface only some isoforms carry: AlphaFold DB's predicted complex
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
# the same domain on a real protease: chymotrypsin in 1CA0, chain D its inhibitor
on_protease <- superpose(map_protein(pdb_structure("1CA0"), app, chain = "D"), app_klk11, on = 289:344)
seen <- structure_residues(on_protease$structure, on_protease)
seen_kunitz <- seen[seen$chain == "D" & seen$polymer, ]
protease <- seen[!seen$chain %in% c("D", "I") & seen$polymer, ]
seen_contacts <- seen_kunitz$protein_pos[nearest(seen_kunitz, protease) < 8]
message("of these, touching chymotrypsin in 1CA0: ", length(intersect(app_contacts$residue, seen_contacts)),
  "; KLK11 CA within 2 A of one of chymotrypsin's: ", sum(nearest(ar[ar$chain == "B", ], protease) < 2),
  " of ", sum(ar$chain == "B"))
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

# 9. One isoform, two antibodies: CD22-alpha skips residues 241-417, part of what
# epratuzumab touches and none of what m971 does. Both crystals are laid on
# AlphaFold's model of the whole protein, which neither holds
cd22_seq <- uniprot_seq("P20273")
skipped <- 241:417
stopifnot(identical(uniprot_seq("P20273-2"), paste0(substr(cd22_seq, 1, 240), substr(cd22_seq, 418, 847))))
cd22 <- alphafold_structure("P20273")
epratuzumab <- superpose(pdb_structure("5VL3"), cd22)
m971 <- superpose(pdb_structure("7O52"), cd22)
cd22_plot <- ggprotein(list(CD22 = cd22, epratuzumab = epratuzumab, m971 = m971))
cd22_data <- cd22_plot$data
# the CD22 residues of one crystal's `chain` within 8 A of its `fab`
touched <- function(id, chain, fab) {
  r <- cd22_data[cd22_data$structure == id & cd22_data$polymer, ]
  on <- r[r$chain == chain, ]
  on$protein_pos[nearest(on, r[r$chain %in% fab, ]) < 8]
}
epitopes <- list(epratuzumab = touched("epratuzumab", "Q", c("H", "L")), m971 = touched("m971", "U", c("H", "L")))
for (id in names(epitopes)) {
  message(id, " touches ", length(epitopes[[id]]), " CD22 residues, and CD22-alpha lacks ",
    sum(epitopes[[id]] %in% skipped))
}
epitope <- data.frame(protein_pos = unlist(epitopes, use.names = FALSE))
epitope$kept <- ifelse(epitope$protein_pos %in% skipped, "contact CD22-\u03b1 lacks", "contact it keeps")
save("cd22", cd22_plot +
  geom_backbone(aes(colour = part), data = function(d) {
    # CD22's signal peptide, membrane helix and tail left out, and one Fab of each
    d <- d[ifelse(d$structure == "CD22", d$residue %in% 20:687, d$chain %in% c("H", "L")), ]
    d$part <- ifelse(d$structure != "CD22", as.character(d$structure),
      ifelse(d$residue %in% skipped, "CD22, skipped in CD22-\u03b1", "CD22"))
    d
  }) +
  scale_colour_manual(values = c(CD22 = "grey75", "CD22, skipped in CD22-\u03b1" = "#e69f00",
    epratuzumab = "#8fb8de", m971 = "#a7d3a6"), name = NULL, guide = guide_legend(ncol = 2)) +
  geom_residue(aes(fill = kept), data = epitope, size = 2.2) +
  scale_fill_manual(values = c("contact CD22-\u03b1 lacks" = "#c0143c", `contact it keeps` = "#3a3a3a"), name = NULL) +
  legend_below)

# 10. Facets: ClinVar's TP53 missense variants split by significance, one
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
