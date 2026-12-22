# Draws docs/showcase.md's KRAS figure: every KRAS structure in the PDB,
# superposed on one core and compared by the shape of its two switches. Needs
# patchwork. Downloads a few hundred megabytes of mmCIF into <out dir>/pdb,
# and reuses them on a second run.
#   Rscript tools/showcase-kras.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
files <- file.path(out, "pdb")
dir.create(files, showWarnings = FALSE, recursive = TRUE)

# --- every PDB entry whose chain is KRAS ------------------------------------
kras <- paste(strsplit(read_text("https://rest.uniprot.org/uniprotkb/P01116.fasta"), "\n")[[1]][-1],
  collapse = "")
hits <- jsonlite::fromJSON(read_text(paste0("https://search.rcsb.org/rcsbsearch/v2/query?json=",
  utils::URLencode(as.character(jsonlite::toJSON(list(
    query = list(type = "terminal", service = "text", parameters = list(
      attribute = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
      operator = "exact_match", value = "P01116")),
    return_type = "entry",
    request_options = list(return_all_hits = TRUE)
  ), auto_unbox = TRUE)), reserved = TRUE))))$result_set$identifier
want <- file.path(files, paste0(hits, ".cif.gz"))
missing <- !file.exists(want) | file.size(want) < 1000
if (any(missing)) {
  curl::multi_download(sprintf("https://files.rcsb.org/download/%s.cif.gz", hits[missing]), want[missing],
    progress = FALSE)
}
message(length(hits), " entries")

# --- each one's switches, in one frame --------------------------------------
# the core the structures are fitted on, outside the switches, and the
# switch residues the shapes are compared over
core <- setdiff(2:164, 25:76)
switches <- c(25:40, 57:75)
onto <- map_protein(read_structure(file.path(files, "6GOD.cif.gz")), kras) # a GTP-state structure
onto$structure$text <- ""
read_one <- function(id) {
  tryCatch({
    m <- suppressMessages(superpose(map_protein(read_structure(file.path(files, paste0(id, ".cif.gz"))), kras),
      onto, on = core))
    m$structure$text <- "" # the file itself is not needed again, and is large
    m
  }, error = function(e) {
    message(id, ": ", conditionMessage(e))
    NULL
  })
}
# V8 hangs in a forked worker, so the readers are a socket cluster
cl <- parallel::makeCluster(max(1, min(6, parallel::detectCores() - 2)))
on.exit(parallel::stopCluster(cl))
invisible(parallel::clusterCall(cl, function(wd, kras, onto, core) {
  setwd(wd)
  devtools::load_all(quiet = TRUE)
  for (n in c("kras", "onto", "core")) assign(n, get(n), globalenv())
  NULL
}, getwd(), kras, onto, core))
parallel::clusterExport(cl, "files", environment())
fits <- parallel::parLapplyLB(cl, hits, read_one)
names(fits) <- hits
fits <- Filter(Negate(is.null), fits)

placed <- function(m) {
  r <- structure_residues(m$structure, m)
  r[r$chain == m$chain, ]
}
switch_shape <- function(m) {
  r <- placed(m)
  as.vector(t(as.matrix(r[match(switches, r$protein_pos), c("x", "y", "z")])))
}
shape <- t(vapply(fits, switch_shape, numeric(3 * length(switches))))
whole <- !is.na(rowSums(shape))
# a few structures swing switch I right out, in a crystal of KRAS held by
# another protein; they would set the scale of every comparison on their own
spread <- sqrt(rowMeans((shape - rep(apply(shape[whole, ], 2, median), each = nrow(shape)))^2) * 3)
keep <- whole & spread < 4.5

# --- what each one holds ----------------------------------------------------
# a GTP analogue, since a crystal of the GTP state cannot hold GTP itself
GTP_LIKE <- c("GNP", "GCP", "GSP", "GTP", "GTN")
# what crystals carry that is not a drug: the nucleotide, the metal, buffers
# and cryoprotectants
INCIDENTAL <- c(GTP_LIKE, "GDP", "MG", "EDO", "GOL", "CL", "CA", "NA", "CO", "ACT", "SO4", "PO4", "PEG",
  "CIT", "FMT", "AF3", "PCW", "FAR", "ZN", "DMS", "MN", "PGE", "SCN", "IMD", "NO3", "K", "TRS", "MES",
  "EPE", "PG4", "1PE", "P6G", "ALF", "BEF", "MLI", "IOD", "BME", "DTT", "FLC", "NH4", "UNX")
held <- do.call(rbind, lapply(names(fits), function(id) {
  r <- placed(fits[[id]])
  ligands <- r[!r$polymer, ]
  drug <- ligands[!ligands$residue_name %in% INCIDENTAL, ]
  pocket <- r[match(c(95, 96, 99), r$protein_pos), ] # the face of helix a3 under switch II
  data.frame(id = id,
    state = if (any(GTP_LIKE %in% ligands$residue_name)) "GTP state" else
      if ("GDP" %in% ligands$residue_name) "GDP state" else "no nucleotide",
    to_pocket = {
      pocket <- pocket[stats::complete.cases(pocket[c("x", "y", "z")]), ]
      if (nrow(drug) && nrow(pocket)) {
        min(sqrt(outer(drug$x, pocket$x, "-")^2 + outer(drug$y, pocket$y, "-")^2 +
          outer(drug$z, pocket$z, "-")^2))
      } else NA_real_
    })
}))
held$drug <- ifelse(!is.na(held$to_pocket) & held$to_pocket < 9, "a switch II pocket drug", "")
compared <- keep & held$state != "no nucleotide"
held$group <- trimws(paste(held$state, held$drug))
message(sprintf("%d read, %d compared; %s", length(fits), sum(compared),
  paste(names(table(held$group[compared])), table(held$group[compared]), collapse = ", ")))

# --- does the shape of the switches alone tell the state? -------------------
apart <- as.matrix(dist(shape[compared, ]))
diag(apart) <- Inf
state <- held$state[compared]
nearest <- state[apart.min <- apply(apart, 1, which.min)]
message(sprintf("the nearest other structure has the same nucleotide in %.0f%% of them; always guessing %s: %.0f%%",
  100 * mean(nearest == state), names(which.max(table(state))), 100 * max(prop.table(table(state)))))

with_drug <- held$drug[compared] != ""
to_each <- function(rows) apply(apart[, rows, drop = FALSE], 1, min)
both_ways <- data.frame(state = state, drug = with_drug,
  to_gdp_drug = to_each(state == "GDP state" & with_drug),
  to_gtp_plain = to_each(state == "GTP state" & !with_drug))
gtp_drug <- both_ways[both_ways$state == "GTP state" & both_ways$drug, ]
message(sprintf("of the %d GTP-state structures holding a pocket drug, %d sit nearer a drug-bound GDP structure than any plain GTP one",
  nrow(gtp_drug), sum(gtp_drug$to_gdp_drug < gtp_drug$to_gtp_plain)))

axes <- prcomp(shape[compared, ])
message("PC1 and PC2 hold ", paste(round(100 * summary(axes)$importance[2, 1:2]), collapse = "% and "), "%")
at <- data.frame(held[compared, ], axes$x[, 1:2])
# the structure nearest the middle of each group, to draw
middle <- do.call(rbind, lapply(split(at, at$group), function(g) {
  g[which.min(rowSums((cbind(g$PC1, g$PC2) - rep(apply(cbind(g$PC1, g$PC2), 2, median), each = nrow(g)))^2)), ]
}))
print(middle[c("id", "group", "PC1", "PC2")], row.names = FALSE)
saveRDS(list(at = at, middle = middle), file.path(out, "kras.rds"))

# --- the figure -------------------------------------------------------------
colours <- setNames(c("#2c7fb8", "#7fbf7b", "#c0143c", "#e66100"),
  c("GDP state", "GDP state a switch II pocket drug", "GTP state", "GTP state a switch II pocket drug"))
labels <- setNames(c("GDP", "GDP + pocket drug", "GTP analogue", "GTP analogue + pocket drug"), names(colours))
small <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
cloud <- ggplot(at, aes(PC1, PC2, colour = group)) +
  geom_point(size = 1, alpha = 0.75) +
  geom_point(data = middle, size = 3.4, shape = 21, fill = NA, stroke = 0.8) +
  ggrepel::geom_text_repel(aes(label = id), data = middle, size = 2.6, show.legend = FALSE,
    seed = 1, box.padding = 1.4, point.padding = 8, force = 30, min.segment.length = 0,
    segment.size = 0.25) +
  scale_colour_manual(values = colours, labels = labels, name = NULL) +
  coord_equal() + labs(x = "PC1 of the switches' shape", y = "PC2") +
  small + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2)))
drawn <- fits[middle$id]
names(drawn) <- middle$group
parts <- function(d) {
  d <- d[d$chain %in% vapply(drawn, `[[`, "", "chain") & d$polymer, ]
  d$part <- ifelse(d$protein_pos %in% 25:40, "switch I", ifelse(d$protein_pos %in% 57:75, "switch II", "core"))
  d
}
structures <- ggprotein(drawn, view = protein_view(turn = 190, tilt = 25, chains = onto$chain)) +
  geom_backbone(aes(colour = structure, alpha = part == "core"),
    data = ~ subset(parts(.x), part != "core" | structure == names(drawn)[1])) +
  scale_colour_manual(values = setNames(unname(colours[middle$group]), middle$group), labels = labels,
    breaks = middle$group, name = NULL, guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 0.25, `FALSE` = 1), guide = "none") +
  geom_residue(data = ~ subset(.x, structure == names(drawn)[1] & residue_name %in% c("GDP", GTP_LIKE)),
    fill = "grey35", size = 2.5, mark = "stick") +
  geom_residue_label(aes(label = "nucleotide"),
    data = ~ subset(.x, structure == names(drawn)[1] & residue_name %in% c("GDP", GTP_LIKE))[1, ],
    nudge_x = 1, nudge_y = -14) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -1, size = 2.8, colour = "grey30",
    label = "the middle structure of each group,\nits switches drawn over one core")
fig <- (cloud | structures) + plot_layout(widths = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "kras.png"), fig, width = 8.4, height = 4.4, dpi = 200, bg = "white")
