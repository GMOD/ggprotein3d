#' Map a protein sequence onto a structure
#'
#' Finds the chain of `structure` that is `protein` and aligns the two, by
#' p2s_mapper's rules: an exact match wins outright, else the polymer entity
#' with the highest identity over the shorter sequence, DNA and RNA never
#' taken. Tags, linkers and missing loops of a construct map to nothing.
#'
#' @param structure A [read_structure()] structure.
#' @param protein The protein, one letter per residue: a string, a
#'   `Biostrings::AAString`, or `NULL` for the sequence of the structure's
#'   first protein entity. A trailing stop `*` is ignored.
#' @param chain Optional author chain id to map to, in place of the chain the
#'   alignment would pick.
#' @param algorithm `"smith_waterman"` (local, the default) or
#'   `"needleman_wunsch"` (global).
#' @return A `protein_mapping`: a list with `entity`, `chains` (every author
#'   chain of the mapped entity), `protein`, `quality` (identity, coverage),
#'   `description`, `low_similarity` (`TRUE` when the match may be chance),
#'   `alignment` (the two aligned strings) and `positions`, a data frame with a
#'   row per aligned residue: `protein_pos` (1-based), `structure_pos`
#'   (1-based in the entity's sequence), `label_seq_id`, and `residue` and
#'   `ins_code` (author number and insertion code on the mapping's chain, `NA`
#'   for a residue the model does not resolve), and the `structure` it maps.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "1TUP.cif.gz", package = "ggprotein3d"))
#' p53 <- readLines(system.file("extdata", "P04637.fasta", package = "ggprotein3d"))[-1]
#' m <- map_protein(s, paste(p53, collapse = ""))
#' m
#' head(m$positions)
map_protein <- function(structure, protein = NULL, chain = NULL,
                        algorithm = c("smith_waterman", "needleman_wunsch")) {
  stopifnot(inherits(structure, "protein_structure"))
  algorithm <- match.arg(algorithm)
  ents <- structure$entities
  if (is.null(protein)) {
    first <- which(!ents$nucleic_acid)[1]
    if (is.na(first)) stop("the structure has no protein entity", call. = FALSE)
    protein <- ents$sequence[first]
  }
  protein <- toupper(gsub("\\s", "", as.character(protein)))
  if (length(protein) != 1 || is.na(protein) || !nzchar(protein)) {
    stop("map_protein() takes one protein sequence, its residues one letter each", call. = FALSE)
  }
  align <- function(k) {
    out <- js_call("chooseEntity", list(
      protein = protein, algorithm = algorithm,
      entities = lapply(k, function(i) list(seq = ents$sequence[i], nucleicAcid = ents$nucleic_acid[i]))
    ))
    if (!is.null(out)) out$entity <- k[out$index + 1]
    out
  }
  if (is.null(chain)) {
    out <- align(seq_len(nrow(ents)))
  } else {
    k <- which(vapply(ents$chains, function(cs) chain %in% cs, NA))
    if (!length(k)) stop("the structure has no chain ", chain, call. = FALSE)
    if (length(k) > 1) {
      # an author chain id two entities share, such as a protein and the
      # peptide bound to it
      out <- align(k)
    } else {
      out <- js_call("alignEntity", list(
        protein = protein, seq = ents$sequence[k], algorithm = algorithm
      ))
      if (!is.null(out)) out$entity <- k
    }
  }
  if (!length(out$pairs$structure)) {
    stop("the protein aligns to no protein chain of the structure", call. = FALSE)
  }
  k <- out$entity
  seq_ids <- ents$seq_ids[[k]]
  chains <- ents$chains[[k]]
  # the file may name chains it has no atoms of
  held <- chains[chains %in% polymer_residues(structure, ents$entity[k])$chain]
  first_chain <- chain %||% c(held, chains)[1]
  struct_pos <- as.integer(out$pairs$structure) + 1L
  positions <- data.frame(
    protein_pos = as.integer(out$pairs$transcript) + 1L,
    structure_pos = struct_pos,
    label_seq_id = seq_ids[struct_pos]
  )
  on_chain <- chain_residues(structure, ents$entity[k], first_chain, positions$label_seq_id)
  positions$residue <- on_chain$residue
  positions$ins_code <- on_chain$ins_code
  positions$aa <- substring(protein, positions$protein_pos, positions$protein_pos)
  positions <- positions[order(positions$protein_pos), ]
  rownames(positions) <- NULL
  structure(
    list(
      entity = ents$entity[k], chains = chains, chain = first_chain,
      protein = protein, algorithm = algorithm,
      quality = out$quality, description = out$description,
      low_similarity = isTRUE(out$lowSimilarity),
      alignment = c(protein = out$transcriptAligned, structure = out$structureAligned),
      positions = positions, structure = structure
    ),
    class = "protein_mapping"
  )
}

#' @export
print.protein_mapping <- function(x, ...) {
  cat(sprintf(
    "<protein_mapping> entity %s (chain%s %s): %s\n",
    x$entity, if (length(x$chains) > 1) "s" else "",
    paste(x$chains, collapse = ","), x$description
  ))
  if (x$low_similarity) cat("  low similarity: the match may be chance\n")
  rng <- range(x$positions$protein_pos)
  cat(sprintf("  protein residues %d-%d of %d\n", rng[1], rng[2], nchar(x$protein)))
  invisible(x)
}

#' Convert positions between protein and structure
#'
#' @param mapping A [map_protein()] mapping.
#' @param protein_pos 1-based protein positions.
#' @param residue Author residue numbers on `chain`.
#' @param chain Author chain id, one of the mapped entity's; the mapping's
#'   chain by default. Chains of one entity share `label_seq_id` but each has
#'   its own author numbering.
#' @param ins_code Insertion codes of `residue`, `""` for none.
#' @return `protein_to_residue()`: a data frame with `protein_pos`, `chain`,
#'   `residue`, `ins_code` and `label_seq_id`, `NA` where the chain has no
#'   residue for the position. `residue_to_protein()`: the protein positions,
#'   `NA` for a residue outside the alignment.
#' @export
protein_to_residue <- function(mapping, protein_pos, chain = mapping$chain) {
  check_chain(mapping, chain)
  pos <- mapping$positions
  label <- pos$label_seq_id[match(protein_pos, pos$protein_pos)]
  on_chain <- chain_residues(mapping$structure, mapping$entity, chain, label)
  data.frame(
    protein_pos = as.integer(protein_pos),
    chain = rep_len(chain, length(protein_pos)),
    residue = on_chain$residue,
    ins_code = on_chain$ins_code,
    label_seq_id = label
  )
}

#' @rdname protein_to_residue
#' @export
residue_to_protein <- function(mapping, residue, chain = mapping$chain, ins_code = "") {
  check_chain(mapping, chain)
  r <- polymer_residues(mapping$structure, mapping$entity, chain)
  label <- r$label_seq_id[match(paste(residue, ins_code), paste(r$residue, r$ins_code))]
  pos <- mapping$positions
  pos$protein_pos[match(label, pos$label_seq_id)]
}

check_chain <- function(mapping, chain) {
  if (length(chain) != 1 || !chain %in% mapping$chains) {
    stop("chain ", paste(chain, collapse = ","), " is not one the protein maps to (",
      paste(mapping$chains, collapse = ","), ")", call. = FALSE)
  }
}

# An entity's residues, on one chain where it is named, whose author id another
# entity may share
polymer_residues <- function(structure, entity, chain = NULL) {
  r <- structure$residues
  r[r$polymer & r$entity == entity & (is.null(chain) | r$chain %in% chain), ]
}

# The author number and insertion code of each label_seq_id on one chain
chain_residues <- function(structure, entity, chain, label_seq_id) {
  r <- polymer_residues(structure, entity, chain)
  hit <- match(label_seq_id, r$label_seq_id)
  data.frame(residue = r$residue[hit], ins_code = r$ins_code[hit])
}
