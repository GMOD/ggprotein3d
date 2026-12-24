# Writes the ProteinView specs the docs figures and the spec check use, one
# JSON file per figure, and draws each figure's ggplot2 half. The check-*.json
# are no figure's: plots whose spec the plugin once refused or drew otherwise.
#   Rscript tools/specs.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
out <- commandArgs(TRUE)[1]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
af <- read_structure(ex("AF-P04637-F1.cif.gz"),
  url = "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.cif")
tup <- read_structure(ex("1TUP.cif.gz"), url = "https://files.rcsb.org/download/1TUP.cif")
p53 <- paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tx <- transcript_map(read.csv(ex("NM_000546.6.cds.csv")))

hot <- data.frame(residue = c(175, 248, 273), kind = c("structural", "contact", "contact"))
figures <- list(
  plddt = ggprotein(af, view = protein_view(turn = 20)) +
    geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_c(name = "pLDDT") +
    geom_residue(aes(fill = kind), data = hot, size = 4) +
    scale_fill_manual(values = c(structural = "#e69f00", contact = "#d1007a"), name = NULL) +
    geom_residue_label(data = hot, nudge_x = c(6, -9, -6), nudge_y = c(5, 4, -6)),
  variants = {
    m <- map_protein(tup, p53)
    v <- genome_to_residue(
      data.frame(pos = c(7675088, 7674220, 7673802), id = c("R175H", "R248W", "R273H")),
      tx, m
    )
    ggprotein(m, view = protein_view(turn = 30, tilt = 50)) +
      geom_backbone(aes(colour = chain)) +
      scale_colour_manual(
        values = c(A = "#4c72b0", B = "#9fb7d9", C = "#c5d3e8", E = "#e1a95f", F = "#d98c3a"),
        labels = c(A = "p53 A", B = "p53 B", C = "p53 C", E = "DNA E", F = "DNA F"), name = NULL
      ) +
      geom_residue(data = ~ subset(.x, !polymer), fill = "grey50", size = 2.5) +
      # R175 lies behind a strand from here
      geom_residue(data = v, fill = "#d1007a", size = 4, on_top = TRUE) +
      geom_residue_label(aes(label = id), data = v) +
      geom_distance("A:248", "B:248")
  }
)

# the superposition figure: its ggplot2 third, its spec, and its PyMOL third
# where PyMOL is installed
figures$superpose <- ggprotein(list(`1TUP` = tup, AlphaFold = superpose(af, tup)),
  view = protein_view(chains = "A")) +
  geom_backbone(aes(colour = structure),
    data = ~ subset(.x, chain == "A" & residue %in% 94:292)) +
  scale_colour_manual(values = c(`1TUP` = "#5b9bd5", AlphaFold = "#e69f00"), name = NULL)
turned <- protein_view(turn = 30, tilt = 50)
sites <- data.frame(site = c("H:6", "B:88"))
checks <- list(
  # a crystal whose second molecule its first biological assembly leaves out
  `check-assembly` = ggprotein(pdb_structure("2HBS")) + geom_backbone(aes(colour = chain)) +
    geom_residue(data = sites) + geom_distance("H:6", "B:88"),
  # a column named as a field of the view is
  `check-field-name` = ggprotein(af) + geom_backbone(aes(colour = exon), data = ~ transform(.x, exon = residue %/% 50)),
  # chains the plugin's own field does not name, and ones the scale leaves out
  `check-chain-groups` = ggprotein(tup, view = turned) +
    geom_backbone(aes(colour = ifelse(nucleotide, "DNA", paste("p53", chain)))),
  `check-limits` = ggprotein(tup, view = turned) + geom_backbone(aes(colour = chain)) +
    scale_colour_manual(values = c(A = "red"), limits = "A", na.value = "grey30"),
  # a colour for the DNA alone, and names and labels left blank
  `check-dna-blank` = ggprotein(tup, view = turned) + geom_backbone(aes(colour = ifelse(nucleotide, "DNA", NA))) +
    geom_residue(aes(fill = k), data = data.frame(site = c("A:248", "B:248"), k = c("", "contact"))) +
    geom_residue_label(aes(label = k), data = data.frame(site = c("A:248", "B:248"), k = c("", "contact"))),
  `check-date` = ggprotein(af) + geom_backbone(aes(colour = as.Date("2026-01-01") + residue)) + labs(colour = "solved"),
  # a data function that drops the plot's attributes, over two structures
  `check-merge` = ggprotein(list(a = af, b = superpose(tup, af))) +
    geom_backbone(aes(colour = v), data = ~ merge(subset(.x, !nucleotide), data.frame(protein_pos = 1:393, v = 1:393)))
)
for (name in c(names(figures), names(checks))) {
  figure <- c(figures, checks)[[name]]
  if (name %in% names(figures)) {
    ggsave(file.path(out, paste0(name, "-ggplot.png")), figure, width = 7, height = 5.2, dpi = 120, bg = "white")
  }
  spec <- list(views = list(protein3d_spec(figure, show_alignment = FALSE, height = 600)))
  writeLines(jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null", digits = NA),
    file.path(out, paste0(name, ".json")))
}
if (nzchar(pymol_executable())) {
  pymol_save(figures$superpose, file.path(out, "superpose-pymol.png"), width = 840, height = 624, dpi = 120)
}
