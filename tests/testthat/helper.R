ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
af_url <- "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.cif"
af <- function() read_structure(ex("AF-P04637-F1.cif.gz"), url = af_url)
tup <- function() read_structure(ex("1TUP.cif.gz"))
p53 <- function() paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tp53_tx <- function() transcript_map(read.csv(ex("NM_000546.6.cds.csv")))
