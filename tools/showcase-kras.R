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
# how many atoms each ligand has, by its component id
ligand_atoms <- function(text) {
  lines <- strsplit(text, "\n")[[1]]
  columns <- sub("^_atom_site\\.(\\S+).*", "\\1", grep("^_atom_site\\.", lines, value = TRUE))
  atoms <- strsplit(trimws(grep("^HETATM", lines, value = TRUE)), "\\s+")
  at <- function(column) vapply(atoms, `[`, "", match(column, columns))
  one <- paste(at("auth_asym_id"), at("auth_seq_id"))[at("type_symbol") != "H"]
  name <- at("auth_comp_id")[at("type_symbol") != "H"]
  vapply(split(one, name), function(x) max(table(x)), 0L)
}
read_one <- function(id) {
  tryCatch({
    m <- suppressMessages(superpose(map_protein(read_structure(file.path(files, paste0(id, ".cif.gz"))), kras),
      onto, on = core))
    m$atoms <- ligand_atoms(m$structure$text)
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
invisible(parallel::clusterCall(cl, function(wd, kras, onto, core, ligand_atoms) {
  setwd(wd)
  devtools::load_all(quiet = TRUE)
  for (n in c("kras", "onto", "core", "ligand_atoms")) assign(n, get(n), globalenv())
  NULL
}, getwd(), kras, onto, core, ligand_atoms))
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
  # a drug has 20 atoms or more, which leaves out fragments and the
  # cryoprotectants the list above misses
  large <- names(which(fits[[id]]$atoms >= 20))
  drug <- ligands[ligands$residue_name %in% setdiff(large, INCIDENTAL), ]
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
# RMS distance over the switches' CA atoms, in angstroms
apart <- as.matrix(dist(shape[compared, ])) / sqrt(length(switches))
diag(apart) <- Inf
state <- held$state[compared]
agrees <- function(d) mean(state[apply(d, 1, which.min)] == state)
message(sprintf("the nearest other structure has the same nucleotide in %.0f%% of them; always guessing %s: %.0f%%",
  100 * agrees(apart), names(which.max(table(state))), 100 * max(prop.table(table(state)))))

# the same with near-duplicates out of the running: no structure may match one
# from its own paper, or one in the same crystal form (space group, and a cell
# within 5% on every side)
asked <- sprintf(paste0("{entries(entry_ids:[%s]){rcsb_id rcsb_primary_citation{title} ",
  "symmetry{space_group_name_H_M} cell{length_a length_b length_c}}}"),
  paste0('"', held$id[compared], '"', collapse = ","))
h <- curl::new_handle()
curl::handle_setheaders(h, "Content-Type" = "application/json")
curl::handle_setopt(h, postfields = as.character(jsonlite::toJSON(list(query = asked), auto_unbox = TRUE)))
got <- curl::curl_fetch_memory("https://data.rcsb.org/graphql", h)
if (got$status_code >= 400) stop("RCSB answered ", got$status_code)
entries <- jsonlite::fromJSON(rawToChar(got$content), flatten = TRUE)$data$entries
entries <- entries[match(held$id[compared], entries$rcsb_id), ]
same <- function(x) {
  s <- outer(x, x, "==")
  !is.na(s) & s
}
close_to <- function(x) {
  s <- abs(outer(x, x, "-")) < 0.05 * outer(x, x, pmax)
  !is.na(s) & s
}
form <- same(entries$symmetry.space_group_name_H_M) & close_to(entries$cell.length_a) &
  close_to(entries$cell.length_b) & close_to(entries$cell.length_c)
apart_strict <- apart
apart_strict[form | same(entries$rcsb_primary_citation.title)] <- Inf
stopifnot(all(is.finite(apply(apart_strict, 1, min))))
message(sprintf("with its own paper and crystal form left out: %.0f%%", 100 * agrees(apart_strict)))

# --- does a pocket drug bring the two states together? ----------------------
group <- held$group[compared]
between <- function(a, b) {
  d <- apart[group == a, group == b]
  stats::median(d[is.finite(d)])
}
with_drug <- function(s) paste(s, "a switch II pocket drug")
message(sprintf("median distance between a GDP and a GTP structure's switches: %.1f A without a drug, %.1f A with one",
  between("GDP state", "GTP state"), between(with_drug("GDP state"), with_drug("GTP state"))))
for (one in list(25:40, 57:75)) { # switch I, switch II
  these <- rep(switches %in% one, each = 3)
  d <- as.matrix(dist(shape[compared, these])) / sqrt(length(one))
  message(sprintf("  over residues %d-%d alone: %.1f A without a drug, %.1f A with one", one[1], one[length(one)],
    stats::median(d[group == "GDP state", group == "GTP state"]),
    stats::median(d[group == with_drug("GDP state"), group == with_drug("GTP state")])))
}
message(sprintf("and within a group: GDP %.1f A, GTP %.1f A, GDP with a drug %.1f A, GTP with a drug %.1f A",
  between("GDP state", "GDP state"), between("GTP state", "GTP state"),
  between(with_drug("GDP state"), with_drug("GDP state")), between(with_drug("GTP state"), with_drug("GTP state"))))
gtp_drug <- group == with_drug("GTP state")
nearest_in <- function(g) apply(apart[gtp_drug, group == g], 1, min)
message(sprintf("of the %d GTP-state structures holding a pocket drug, from %d papers, %d sit nearer a drug-bound GDP structure than any plain GTP one",
  sum(gtp_drug), length(unique(entries$rcsb_primary_citation.title[gtp_drug])),
  sum(nearest_in(with_drug("GDP state")) < nearest_in("GTP state"))))

axes <- prcomp(shape[compared, ])
message("PC1 and PC2 hold ", paste(round(100 * summary(axes)$importance[2, 1:2]), collapse = "% and "), "%")
at <- data.frame(held[compared, ], axes$x[, 1:2])
# the structure nearest the middle of each group, to draw
middle <- do.call(rbind, lapply(split(at, at$group), function(g) {
  g[which.min((g$PC1 - median(g$PC1))^2 + (g$PC2 - median(g$PC2))^2), ]
}))
print(middle[c("id", "group", "PC1", "PC2")], row.names = FALSE)

# --- the figure -------------------------------------------------------------
groups <- c("GDP state", "GTP state", with_drug("GDP state"), with_drug("GTP state"))
colours <- setNames(c("#2c7fb8", "#c0143c", "#4dac26", "#e66100"), groups)
labels <- setNames(c("GDP", "GTP or analogue", "GDP + pocket drug", "GTP or analogue + pocket drug"), groups)
cloud <- ggplot(at, aes(PC1, PC2, colour = group)) +
  geom_point(size = 0.9, alpha = 0.6) +
  geom_point(aes(fill = group), data = middle, size = 3, shape = 21, colour = "black", stroke = 0.6) +
  ggrepel::geom_label_repel(aes(label = id), data = middle, size = 2.5, show.legend = FALSE, seed = 1,
    box.padding = 0.9, min.segment.length = 0, segment.colour = "black", segment.size = 0.3, label.size = 0.2) +
  scale_colour_manual(values = colours, breaks = groups, labels = labels, name = NULL,
    aesthetics = c("colour", "fill")) +
  coord_equal() + labs(x = "PC1 of the switches' shape", y = "PC2") +
  theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1)), fill = "none")

# two structures' switches over one grey core, so that a panel shows only
# what the nucleotide changes
pair <- function(which, title) {
  drawn <- fits[middle$id[match(which, middle$group)]]
  names(drawn) <- which
  chain <- setNames(vapply(drawn, `[[`, "", "chain"), which)
  parts <- function(d) {
    d$structure <- as.character(d$structure)
    d <- d[d$chain == chain[d$structure] & d$polymer & !is.na(d$protein_pos), ]
    d$core <- !d$protein_pos %in% c(25:40, 57:75)
    d$shown <- ifelse(d$core, "core", d$structure)
    d
  }
  nucleotide <- ~ subset(.x, structure == which[1] & chain == chain[[1]] & residue_name == "GDP")
  ggprotein(drawn, view = protein_view(turn = 0, tilt = 25, chains = chain[[1]])) +
    geom_backbone(aes(colour = shown), data = ~ subset(parts(.x), !core | structure == which[1])) +
    scale_colour_manual(values = c(colours, core = "#dfe2e7"), guide = "none") +
    # behind the switches from here
    geom_residue(data = nucleotide, fill = "grey25", size = 2.5, on_top = TRUE) +
    geom_residue_label(aes(label = "GDP"), data = nucleotide, nudge_x = 5, nudge_y = -20) +
    labs(title = title) + theme(plot.title = element_text(size = 9, hjust = 0.5))
}
fig <- (cloud | (pair(groups[1:2], "no drug") /
  pair(groups[3:4], "a drug in the switch II pocket"))) + plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "kras.png"), fig, width = 8.4, height = 5.4, dpi = 200, bg = "white")
