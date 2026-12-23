# Writes the ProteinView specs the docs figures and the spec check use, one
# JSON file per figure, and draws each figure's ggplot2 half.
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
for (name in names(figures)) {
  ggsave(file.path(out, paste0(name, "-ggplot.png")), figures[[name]],
    width = 7, height = 5.2, dpi = 120, bg = "white")
  spec <- list(views = list(protein3d_spec(figures[[name]], show_alignment = FALSE, height = 600)))
  writeLines(jsonlite::toJSON(spec, auto_unbox = TRUE, null = "null", digits = NA),
    file.path(out, paste0(name, ".json")))
}
if (nzchar(pymol_executable())) {
  pymol_save(figures$superpose, file.path(out, "superpose-pymol.png"), width = 840, height = 624, dpi = 120)
}
