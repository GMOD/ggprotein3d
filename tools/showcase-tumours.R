# Draws docs/showcase.md's tumour figure: for each of 25 cancer genes, whether
# the missense mutations MSK-IMPACT found gather on the structure more tightly
# than their clustering in the sequence explains, and FBXW7's own hotspots
# around the degron it grips. Needs patchwork and ggrepel.
#   Rscript tools/showcase-tumours.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# A UniProt entry's sequence, through read_text()'s cache
uniprot_sequence <- function(accession) {
  fasta <- strsplit(read_text(sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", accession)), "\n")[[1]]
  paste(fasta[-1], collapse = "")
}

GENES <- c(KRAS = "P01116", HRAS = "P01112", NRAS = "P01111", BRAF = "P15056", PIK3CA = "P42336",
  EGFR = "P00533", ERBB2 = "P04626", IDH1 = "O75874", CTNNB1 = "P35222", AKT1 = "P31749",
  FGFR3 = "P22607", MAP2K1 = "Q02750", RAC1 = "P63000", SPOP = "O43791", PPP2R1A = "P30153",
  TP53 = "P04637", PTEN = "P60484", VHL = "P40337", SMAD4 = "Q13485", FBXW7 = "Q969H0",
  STK11 = "Q15831", CDKN2A = "P42771", NF2 = "P35240", CDH1 = "P12830", KEAP1 = "Q14145")
ENTREZ <- c(KRAS = 3845, HRAS = 3265, NRAS = 4893, BRAF = 673, PIK3CA = 5290, EGFR = 1956,
  ERBB2 = 2064, IDH1 = 3417, CTNNB1 = 1499, AKT1 = 207, FGFR3 = 2261, MAP2K1 = 5604, RAC1 = 5879,
  SPOP = 8405, PPP2R1A = 5518, TP53 = 7157, PTEN = 5728, VHL = 7428, SMAD4 = 4089, FBXW7 = 55294,
  STK11 = 6794, CDKN2A = 1029, NF2 = 4771, CDH1 = 999, KEAP1 = 9817)

# --- the mutations: MSK-IMPACT, 10,000 patients, through cBioPortal ---------
cache <- file.path(out, "mutations.rds")
if (!file.exists(cache)) {
  h <- curl::new_handle()
  curl::handle_setheaders(h, "Content-Type" = "application/json")
  curl::handle_setopt(h, postfields = as.character(jsonlite::toJSON(list(
    entrezGeneIds = unname(ENTREZ), sampleListId = jsonlite::unbox("msk_impact_2017_all")))))
  got <- curl::curl_fetch_memory(paste0("https://www.cbioportal.org/api/molecular-profiles/",
    "msk_impact_2017_mutations/mutations/fetch?projection=SUMMARY"), h)
  if (got$status_code >= 400) stop("cBioPortal answered ", got$status_code)
  saveRDS(jsonlite::fromJSON(rawToChar(got$content)), cache)
}
mutations <- readRDS(cache)
mutations$gene <- names(ENTREZ)[match(mutations$entrezGeneId, ENTREZ)]
mutations <- mutations[mutations$mutationType == "Missense_Mutation" & mutations$proteinPosStart > 0, ]
mutations <- mutations[!duplicated(mutations[c("patientId", "gene", "proteinPosStart")]), ]

# --- how tightly each gene's mutations gather -------------------------------
# A ball of 10 A around the busiest residue, against the busiest window of the
# same number of residues in the sequence. Both count only residues the model
# places with pLDDT 50 or more. Two nulls: the same counts dealt again over
# those residues, 1,000 times, which any run of neighbouring hotspots beats;
# and the counts slid along the sequence to every other start, which keeps
# those runs and asks only what the fold adds
gather <- function(gene) {
  # seeded from the gene's own name, so the deal does not depend on which
  # worker takes it or how many there are
  set.seed(sum(utf8ToInt(gene)))
  r <- alphafold_structure(GENES[[gene]])$residues
  hit <- mutations[mutations$gene == gene & mutations$proteinPosStart <= nrow(r), ]
  hit <- hit[substr(hit$proteinChange, 1, 1) == r$aa[hit$proteinPosStart], ]
  per_residue <- tabulate(hit$proteinPosStart, nrow(r))
  modelled <- r$plddt >= 50
  counted <- ifelse(modelled, per_residue, 0)
  total <- sum(counted)
  near <- (as.matrix(dist(r[c("x", "y", "z")])) < 10) * 1
  in_ball <- drop(near %*% counted)
  centre <- which.max(in_ball)
  size <- sum(near[centre, ])
  run <- cumsum(c(0, counted))
  # each column one arrangement of the counts, all taken in one product
  own <- counted[modelled]
  busiest_ball <- function(arrangements) apply(near[modelled, modelled] %*% arrangements, 2, max)
  dealt <- busiest_ball(replicate(1000, sample(own)))
  slid <- busiest_ball(vapply(seq_along(own) - 1, function(by) {
    own[(seq_along(own) - 1 + by) %% length(own) + 1]
  }, numeric(length(own))))
  data.frame(gene = gene, residues = nrow(r), tumours = sum(per_residue),
    placed = total / sum(per_residue), centre = paste0(r$aa[centre], centre), size = size,
    ball = in_ball[centre] / total,
    window = max(run[(size + 1):(nrow(r) + 1)] - run[1:(nrow(r) - size + 1)]) / total,
    dealt = mean(dealt) / total, p_dealt = (1 + sum(dealt >= in_ball[centre])) / 1001,
    p = mean(slid >= in_ball[centre]))
}
# V8 hangs in a forked worker, so the readers are a socket cluster
# one thread each for the matrix library, or the workers fight over the cores
cl <- parallel::makeCluster(max(1, min(5, parallel::detectCores() - 2)),
  rscript_envs = c(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1"))
on.exit(parallel::stopCluster(cl))
invisible(parallel::clusterCall(cl, function(wd, mutations, GENES) {
  setwd(wd)
  devtools::load_all(quiet = TRUE)
  assign("mutations", mutations, globalenv())
  assign("GENES", GENES, globalenv())
  NULL
}, getwd(), mutations, GENES))
spread <- do.call(rbind, parallel::parLapplyLB(cl, names(GENES), gather))
# a gene whose mutations fall mostly on residues the model leaves disordered
# cannot be placed, and is left out
enough <- spread$placed >= 0.7
message(sum(!enough), " genes left out, too little of them modelled: ",
  paste(sprintf("%s (%.0f%%)", spread$gene[!enough], 100 * spread$placed[!enough]), collapse = ", "))
shown <- spread[enough, ]
shown$q_dealt <- p.adjust(shown$p_dealt, "BH")
shown$q <- p.adjust(shown$p, "BH")
message(sprintf("of %d genes, %d gather more tightly than scattered mutations would (q < 0.05), and %d more than their clustering in the sequence explains",
  nrow(shown), sum(shown$q_dealt < 0.05), sum(shown$q < 0.05)))
print(shown[order(shown$p), c("gene", "tumours", "centre", "size", "ball", "window", "q_dealt", "p", "q")],
  row.names = FALSE, digits = 2)

# --- FBXW7, whose hotspots are far apart in the sequence --------------------
# 2OVR: the F-box protein with Skp1 and a cyclin E degron, the short peptide
# it marks for degradation
fbxw7 <- uniprot_sequence("Q969H0") # the protein the structure is mapped to
complex <- map_protein(pdb_structure("2OVR"), fbxw7)
r <- structure_residues(complex$structure, complex)
counts <- tabulate(mutations$proteinPosStart[mutations$gene == "FBXW7"], nchar(fbxw7))
sites <- data.frame(protein_pos = which(counts > 0), tumours = counts[counts > 0])
sites <- sites[sites$protein_pos %in% r$protein_pos, ]
degron <- r[r$chain == "C" & r$polymer, ]
sites$to_degron <- vapply(sites$protein_pos, function(p) {
  at <- r[match(p, r$protein_pos), ]
  min(sqrt((degron$x - at$x)^2 + (degron$y - at$y)^2 + (degron$z - at$z)^2))
}, 0)
top <- head(sites[order(-sites$tumours), ], 6)
message("FBXW7's six busiest residues, and how far each is from the degron:")
print(top, row.names = FALSE, digits = 2)
busiest <- head(top, 3)
message(sprintf("the three busiest span %d residues of sequence, hold %d of the %d tumours, and all lie within %.1f A of the degron",
  diff(range(busiest$protein_pos)), sum(busiest$tumours), sum(sites$tumours), max(busiest$to_degron)))
propeller <- r[r$chain == "B" & !is.na(r$protein_pos), ]
reach <- apply(outer(propeller$x, degron$x, "-")^2 + outer(propeller$y, degron$y, "-")^2 +
  outer(propeller$z, degron$z, "-")^2, 1, min) < 100
message(sprintf("%d of FBXW7's %d residues lie within 10 A of it: three taken at random all would with p = %.1g",
  sum(reach), length(reach), choose(sum(reach), 3) / choose(length(reach), 3)))

# --- the figure -------------------------------------------------------------
small <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
sweep <- ggplot(shown, aes(window, ball)) +
  geom_abline(colour = "grey65", linewidth = 0.3) +
  geom_point(aes(size = tumours, fill = q < 0.05), shape = 21, colour = "grey25", stroke = 0.3) +
  ggrepel::geom_text_repel(aes(label = gene), size = 2.4, seed = 1, max.overlaps = Inf,
    box.padding = 0.3, max.time = 3, max.iter = 1e5, min.segment.length = 0,
    segment.colour = "grey60", segment.size = 0.2) +
  scale_fill_manual(values = c(`TRUE` = "#c0143c", `FALSE` = "white"),
    labels = c(`TRUE` = "yes (q < 0.05)", `FALSE` = "no"), breaks = c("TRUE", "FALSE"),
    name = "tighter than the\nsequence explains",
    guide = guide_legend(override.aes = list(size = 3))) +
  scale_size_area(max_size = 5, name = "tumours") +
  scale_x_continuous(limits = c(0, 1)) + scale_y_continuous(limits = c(0, 1)) +
  labs(x = "share within one window of the sequence",
    y = "share within 10 \u00c5 on the structure") +
  small + theme(legend.position = "right", legend.spacing.y = unit(1, "mm"))
along <- ggplot(sites, aes(protein_pos, tumours)) +
  geom_segment(aes(xend = protein_pos, yend = 0, colour = to_degron < 10), linewidth = 0.5) +
  geom_point(aes(colour = to_degron < 10), size = 1.1) +
  geom_text(aes(label = paste0("R", protein_pos)), data = busiest, size = 2.5, angle = 90, hjust = 0, nudge_y = 3) +
  scale_y_continuous(limits = c(0, 78), breaks = c(0, 20, 40, 60)) +
  scale_colour_manual(values = c(`TRUE` = "#c0143c", `FALSE` = "grey70"), guide = "none") +
  labs(x = "FBXW7 residue (the modelled part of 2OVR)", y = "tumours") + small
pieces <- function(d) {
  d <- d[d$polymer, ]
  d$part <- c(A = "Skp1", B = "FBXW7", C = "cyclin E degron")[d$chain]
  d
}
structure_panel <- ggprotein(complex, view = protein_view(turn = 120, tilt = 20)) +
  geom_backbone(aes(colour = part), data = pieces) +
  # the degron is eight residues, and would be a thread beside the propeller
  geom_backbone(aes(colour = part), data = ~ subset(pieces(.x), chain == "C"), tube_radius = 0.75) +
  scale_colour_manual(values = c(Skp1 = "#c9ced6", FBXW7 = "#9fb9d9", `cyclin E degron` = "#1b7f79"),
    breaks = c("FBXW7", "cyclin E degron", "Skp1"), name = NULL) +
  geom_residue(aes(size = tumours, fill = to_degron < 10), data = sites) +
  scale_fill_manual(values = c(`TRUE` = "#c0143c", `FALSE` = "grey70"), guide = "none") +
  scale_size_area(max_size = 5, guide = "none") +
  geom_residue_label(aes(label = "R465"), data = data.frame(protein_pos = 465), nudge_x = 14, nudge_y = -7) +
  geom_residue_label(aes(label = "R479"), data = data.frame(protein_pos = 479), nudge_x = 6, nudge_y = 13) +
  geom_residue_label(aes(label = "R505"), data = data.frame(protein_pos = 505), nudge_x = -14, nudge_y = 8) +
  theme(legend.position = "bottom")
fig <- (sweep / along + plot_layout(heights = c(2.1, 1)) | structure_panel) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "tumours.png"), fig, width = 9, height = 5.2, dpi = 200, bg = "white")
