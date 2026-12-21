#' A transcript's codons on the genome
#'
#' Maps each codon of a transcript's coding sequence to its genome positions,
#' with g2p_mapper: either strand, CDS phase, and a codon split by an intron.
#'
#' @param cds The transcript's CDS parts: a GFF3 or GTF file (path or URL,
#'   gzipped or not) together with `transcript`, a `GenomicFeatures` TxDb
#'   together with `transcript`, or the parts themselves, one row per part in
#'   1-based closed coordinates as GFF3 and `GenomicRanges` write them: a
#'   `GenomicRanges::GRanges` (such as one element of
#'   `GenomicFeatures::cdsBy(txdb, "tx")`), or a data frame with `seqnames`
#'   (or `chrom`), `start`, `end`, `strand` (`"+"` or `"-"`) and optionally
#'   `phase`. Only the phase of the first part in transcription order is read;
#'   absent, it is 0.
#' @param transcript With a file or TxDb, the transcript's id, with or
#'   without its version: `"ENST00000229239"`, `"ENST00000229239.10"` or
#'   `"NM_000546.6"`. See [read_cds()].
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
#' # or straight from an annotation file
#' gff <- system.file("extdata", "tp53_refseq.gff3.gz", package = "ggprotein3d")
#' transcript_map(gff, "NM_000546")
#' genome_to_protein(tx, 7674220)
#' protein_to_genome(tx, 248)
transcript_map <- function(cds, transcript = NULL, partial_codon = c("counted", "dropped")) {
  partial_codon <- match.arg(partial_codon)
  if (is.character(cds) && length(cds) == 1) {
    cds <- read_cds(cds, transcript)
  } else if (inherits(cds, "TxDb")) {
    cds <- txdb_cds(cds, transcript)
  }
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

#' A transcript's CDS parts from an annotation file
#'
#' Reads the CDS records of one transcript from a GFF3 or GTF file, streaming
#' it so a genome-wide annotation such as GENCODE's never sits in memory
#' whole. A record belongs to the transcript when its `Parent` (GFF3) or
#' `transcript_id` (GFF3 or GTF) names it, with the prefixes Ensembl and
#' RefSeq put before an id (`transcript:`, `rna-`) set aside. An id without
#' a version matches any version; with one, only that version.
#'
#' @param file A GFF3 or GTF file, path or URL, gzipped or not.
#' @param transcript The transcript id.
#' @return A data frame with a row per CDS part: `chrom`, `start`, `end`
#'   (1-based closed), `strand`, `phase` and `transcript`, the id as the file
#'   writes it.
#' @export
#' @examples
#' gff <- system.file("extdata", "tp53_refseq.gff3.gz", package = "ggprotein3d")
#' read_cds(gff, "NM_000546")
read_cds <- function(file, transcript) {
  if (!is.character(transcript) || length(transcript) != 1 || !nzchar(transcript)) {
    stop("name the transcript, such as \"ENST00000269305\" or \"NM_000546.6\"", call. = FALSE)
  }
  bare <- sub("\\.\\d+$", "", transcript)
  con <- if (grepl("^https?://", file)) {
    gzcon(url(file, open = "rb"))
  } else if (grepl("\\.gz$", file)) {
    gzfile(file, open = "rt")
  } else {
    file(file, open = "rt")
  }
  on.exit(close(con))
  hits <- character()
  repeat {
    lines <- readLines(con, n = 100000L, warn = FALSE)
    if (!length(lines)) break
    keep <- grepl(bare, lines, fixed = TRUE)
    lines <- lines[keep]
    lines <- lines[grepl("\tCDS\t", lines, fixed = TRUE)]
    hits <- c(hits, lines)
  }
  if (!length(hits)) {
    stop("the file has no CDS records for ", transcript, call. = FALSE)
  }
  cols <- strsplit(hits, "\t", fixed = TRUE)
  attrs <- vapply(cols, `[`, "", 9)
  owners <- lapply(attrs, record_transcripts)
  matches <- function(id) {
    id == transcript | (bare == transcript & sub("\\.\\d+$", "", id) == bare)
  }
  owner <- vapply(owners, function(ids) {
    hit <- ids[matches(ids)]
    if (length(hit)) hit[1] else NA_character_
  }, "")
  keep <- !is.na(owner)
  if (!any(keep)) {
    stop("the file has no CDS records for ", transcript, call. = FALSE)
  }
  found <- unique(owner[keep])
  if (length(found) > 1) {
    stop(transcript, " names several transcripts: ", paste(found, collapse = ", "),
      "; give its version", call. = FALSE)
  }
  cols <- cols[keep]
  field <- function(k) vapply(cols, `[`, "", k)
  phase <- suppressWarnings(as.integer(field(8)))
  data.frame(
    chrom = field(1), start = as.numeric(field(4)), end = as.numeric(field(5)),
    strand = field(7), phase = ifelse(is.na(phase), 0L, phase),
    transcript = found
  )
}

# The transcript ids a GFF3 or GTF record names: GFF3's Parent and
# transcript_id, GTF's transcript_id, with the prefixes Ensembl
# (transcript:) and RefSeq (rna-) put before an id set aside
record_transcripts <- function(attr) {
  gtf <- regmatches(attr, regexpr('transcript_id "[^"]+"', attr))
  ids <- sub('transcript_id "([^"]+)"', "\\1", gtf)
  pairs <- strsplit(strsplit(attr, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  for (kv in pairs) {
    if (length(kv) == 2 && trimws(kv[1]) %in% c("Parent", "transcript_id")) {
      ids <- c(ids, strsplit(utils::URLdecode(kv[2]), ",", fixed = TRUE)[[1]])
    }
  }
  unique(sub("^(transcript:|rna-)", "", ids))
}

txdb_cds <- function(txdb, transcript) {
  rlang::check_installed("GenomicFeatures", "to read a TxDb")
  cds <- GenomicFeatures::cdsBy(txdb, by = "tx", use.names = TRUE)
  ids <- names(cds)
  hit <- which(ids == transcript | sub("\\.\\d+$", "", ids) == transcript)
  if (!length(hit)) stop("the TxDb has no coding transcript ", transcript, call. = FALSE)
  if (length(hit) > 1) {
    stop(transcript, " names several transcripts: ", paste(ids[hit], collapse = ", "), call. = FALSE)
  }
  cds[[hit]]
}

#' Translate a transcript from the genome
#'
#' Reads each codon's bases off the genome through the transcript's codons,
#' complementing them on the minus strand, and translates them with the
#' standard genetic code. The protein comes from the genome the transcript is
#' annotated on, so it is the sequence to align to a structure even where a
#' reference protein differs.
#'
#' @param transcript A [transcript_map()].
#' @param sequence The genome sequence covering the transcript's coding
#'   sequence: a string, or a `Biostrings::DNAString`.
#' @param start The 1-based genome position of `sequence`'s first base.
#' @return The protein, one letter per codon, `*` for a stop and `X` for a
#'   codon with a base other than A, C, G or T or one cut short.
#' @export
#' @examples
#' tx <- transcript_map(data.frame(chrom = "chr1", start = 1, end = 12, strand = "+"))
#' translate_transcript(tx, "ATGGCCTGGTAA")
translate_transcript <- function(transcript, sequence, start = 1) {
  sequence <- toupper(as.character(sequence))
  cod <- transcript$codons
  at <- cod$pos - start + 1
  if (any(at < 1 | at > nchar(sequence))) {
    stop("the sequence does not cover the transcript's coding sequence, ",
      format(min(cod$pos), big.mark = ","), "-", format(max(cod$pos), big.mark = ","),
      call. = FALSE)
  }
  base <- substring(sequence, at, at)
  if (transcript$strand == "-") base <- chartr("ACGT", "TGCA", base)
  # bases in codon order, a partial first codon padded where its missing
  # bases would be
  triplets <- vapply(split(seq_along(base), cod$protein_pos), function(i) {
    b <- rep("N", 3)
    b[cod$codon_base[i]] <- base[i]
    paste(b, collapse = "")
  }, "")
  aa <- unname(GENETIC_CODE[triplets])
  aa[is.na(aa)] <- "X"
  paste(aa, collapse = "")
}

GENETIC_CODE <- local({
  bases <- c("T", "C", "A", "G")
  codons <- paste0(rep(bases, each = 16), rep(rep(bases, each = 4), 4), rep(bases, 16))
  aa <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
  stats::setNames(aa, codons)
})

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
