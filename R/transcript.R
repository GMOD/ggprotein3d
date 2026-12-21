#' A transcript's codons on the genome
#'
#' Maps each codon of a transcript's coding sequence to its genome positions,
#' with g2p_mapper: either strand, CDS phase, and a codon split by an intron.
#'
#' @param cds The transcript's CDS parts, one row per part, 1-based closed
#'   coordinates as GFF3 and `GenomicRanges` write them: a
#'   `GenomicRanges::GRanges` (such as one element of
#'   `GenomicFeatures::cdsBy(txdb, "tx")`), or a data frame with `seqnames`
#'   (or `chrom`), `start`, `end`, `strand` (`"+"` or `"-"`) and optionally
#'   `phase`. Only the phase of the first part in transcription order is read;
#'   absent, it is 0.
#' @param partial_codon How to number a CDS whose first codon is partial:
#'   `"counted"` makes it position 1, as JBrowse translates it, and
#'   `"dropped"` numbers from the first complete codon, as NCBI protein FASTA
#'   and `gffread -y` do.
#' @return A `transcript_map`: `chrom`, `strand`, and `codons`, a data frame
#'   with a row per coding base: `protein_pos` (1-based), `codon_base` (1 to
#'   3, in transcription order) and `pos` (1-based genome position).
#' @export
#' @examples
#' tp53 <- read.csv(system.file("extdata", "NM_000546.6.cds.csv", package = "ggprotein3d"))
#' tx <- transcript_map(tp53)
#' genome_to_protein(tx, 7674220)
#' protein_to_genome(tx, 248)
transcript_map <- function(cds, partial_codon = c("counted", "dropped")) {
  partial_codon <- match.arg(partial_codon)
  cds <- as_cds_frame(cds)
  strand <- unique(cds$strand)
  chrom <- unique(cds$chrom)
  if (length(strand) != 1 || !strand %in% c("+", "-")) {
    stop("the CDS parts need one strand, + or -", call. = FALSE)
  }
  if (length(chrom) != 1) stop("the CDS parts need one chromosome", call. = FALSE)
  first <- if (strand == "+") which.min(cds$start) else which.max(cds$end)
  parts <- lapply(seq_len(nrow(cds)), function(i) {
    list(
      refName = chrom, start = cds$start[i] - 1, end = cds$end[i], type = "CDS",
      phase = if (i == first) cds$phase[i] else 0
    )
  })
  feature <- list(
    refName = chrom, start = min(cds$start) - 1, end = max(cds$end),
    strand = if (strand == "+") 1 else -1, type = "mRNA", subfeatures = parts
  )
  out <- js_call("codons", list(feature = feature, partialCodon = partial_codon))
  codons <- data.frame(
    protein_pos = as.integer(out$codons$protein) + 1L,
    codon_base = as.integer(out$codons$base) + 1L,
    pos = as.numeric(out$codons$genome) + 1
  )
  structure(
    list(chrom = chrom, strand = strand, codons = codons),
    class = "transcript_map"
  )
}

as_cds_frame <- function(cds) {
  if (inherits(cds, "GRanges")) {
    meta <- as.data.frame(S4Vectors::mcols(cds))
    cds <- data.frame(
      chrom = as.character(GenomicRanges::seqnames(cds)),
      start = GenomicRanges::start(cds), end = GenomicRanges::end(cds),
      strand = as.character(GenomicRanges::strand(cds)),
      phase = if ("phase" %in% names(meta)) meta$phase else NA
    )
  }
  cds <- as.data.frame(cds)
  if (!"chrom" %in% names(cds) && "seqnames" %in% names(cds)) cds$chrom <- cds$seqnames
  missing_cols <- setdiff(c("chrom", "start", "end", "strand"), names(cds))
  if (length(missing_cols)) {
    stop("the CDS table lacks ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (!"phase" %in% names(cds)) cds$phase <- 0
  cds$phase[is.na(cds$phase)] <- 0
  cds$chrom <- as.character(cds$chrom)
  cds$strand <- as.character(cds$strand)
  cds
}

#' @export
print.transcript_map <- function(x, ...) {
  n <- max(x$codons$protein_pos)
  cat(sprintf(
    "<transcript_map> %s %s, %d codons, %s-%s\n", x$chrom, x$strand, n,
    format(min(x$codons$pos), big.mark = ","), format(max(x$codons$pos), big.mark = ",")
  ))
  invisible(x)
}

#' Convert positions between genome and protein
#'
#' @param transcript A [transcript_map()].
#' @param pos 1-based genome positions.
#' @param protein_pos 1-based protein positions.
#' @return `genome_to_protein()`: a data frame with `pos`, `protein_pos` and
#'   `codon_base`, `NA` for a position outside the coding sequence.
#'   `protein_to_genome()`: a data frame with a row per contiguous piece of
#'   each codon: `protein_pos`, `chrom`, `start`, `end` (1-based closed), and
#'   `strand`; a codon split by an intron has two rows.
#' @export
genome_to_protein <- function(transcript, pos) {
  cod <- transcript$codons
  hit <- match(pos, cod$pos)
  data.frame(pos = pos, protein_pos = cod$protein_pos[hit], codon_base = cod$codon_base[hit])
}

#' @rdname genome_to_protein
#' @export
protein_to_genome <- function(transcript, protein_pos) {
  cod <- transcript$codons
  rows <- lapply(protein_pos, function(p) {
    g <- sort(cod$pos[cod$protein_pos == p])
    if (!length(g)) {
      return(data.frame(protein_pos = p, chrom = transcript$chrom, start = NA_real_, end = NA_real_, strand = transcript$strand))
    }
    piece <- cumsum(c(1, diff(g) != 1))
    data.frame(
      protein_pos = p, chrom = transcript$chrom,
      start = tapply(g, piece, min), end = tapply(g, piece, max),
      strand = transcript$strand, row.names = NULL
    )
  })
  do.call(rbind, rows)
}

#' Place genome positions on a structure's residues
#'
#' Genome to protein through the transcript, then protein to structure through
#' the mapping: for each variant or position, the codon it falls in, the
#' protein residue, and that residue on every chain of the structure that is
#' the protein.
#'
#' @param x Genome positions: a numeric vector of 1-based positions, a data
#'   frame with a `pos` column (its other columns are kept, such as a VCF's
#'   `ref`, `alt` or a score), or a `GenomicRanges::GRanges`, placed by its
#'   start.
#' @param transcript A [transcript_map()].
#' @param mapping A [map_protein()] mapping of the transcript's protein.
#' @param chains Which chains of the mapped entity to report: `"first"` (the
#'   mapping's chain) or `"all"`, one row per chain.
#' @return `x` as a data frame with `protein_pos`, `codon_base`, `aa` (the
#'   reference amino acid), `chain`, `residue` (author number), `ins_code`,
#'   `label_seq_id`
#'   and `plddt` added; `NA` where a position misses the coding sequence or
#'   the structure.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz", package = "ggprotein3d"))
#' tx <- transcript_map(read.csv(system.file("extdata", "NM_000546.6.cds.csv",
#'   package = "ggprotein3d")))
#' m <- map_protein(s)
#' genome_to_residue(c(7674220, 7673802, 7675088), tx, m)
genome_to_residue <- function(x, transcript, mapping, chains = c("first", "all")) {
  chains <- match.arg(chains)
  if (inherits(x, "GRanges")) {
    x <- data.frame(pos = GenomicRanges::start(x), as.data.frame(S4Vectors::mcols(x)))
  } else if (!is.data.frame(x)) {
    x <- data.frame(pos = x)
  }
  if (!"pos" %in% names(x)) stop("x needs a pos column", call. = FALSE)
  g <- genome_to_protein(transcript, x$pos)
  x$protein_pos <- g$protein_pos
  x$codon_base <- g$codon_base
  x$aa <- rep(NA_character_, nrow(x))
  hit <- !is.na(x$protein_pos)
  if (any(hit)) x$aa[hit] <- substring(mapping$protein, x$protein_pos[hit], x$protein_pos[hit])
  use <- if (chains == "all") mapping$chains else mapping$chain
  out <- do.call(rbind, lapply(use, function(ch) {
    r <- protein_to_residue(mapping, x$protein_pos, chain = ch)
    cbind(x, r[, c("chain", "residue", "ins_code", "label_seq_id")])
  }))
  res <- mapping$structure$residues
  key <- paste(out$chain, out$label_seq_id)
  out$plddt <- res$plddt[match(key, paste(res$chain, res$label_seq_id))]
  rownames(out) <- NULL
  out
}
