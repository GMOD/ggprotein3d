#' A transcript's codons on the genome
#'
#' Maps each codon of a transcript's coding sequence to its genome positions,
#' with g2p_mapper: either strand, CDS phase, and a codon split by an intron.
#'
#' @param cds The transcript's CDS parts: a GFF3 or GTF file (path or URL,
#'   gzipped or not) together with `transcript`, or the parts themselves, one
#'   row per part in 1-based closed coordinates as GFF3 and `GenomicRanges`
#'   write them: a `GenomicRanges::GRanges`, such as a TxDb's transcript
#'   `GenomicFeatures::cdsBy(txdb, "tx", use.names = TRUE)[["ENST00000229239.10"]]`,
#'   or a data frame with `seqnames`
#'   (or `chrom`), `start`, `end`, `strand` (`"+"` or `"-"`) and optionally
#'   `phase`. Only the phase of the first part in transcription order is read;
#'   absent, it is 0.
#' @param transcript With a file, the transcript's id, with or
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
    protein_pos = as.integer(out$protein) + 1L,
    codon_base = as.integer(out$base) + 1L,
    pos = as.numeric(out$genome) + 1
  )
  structure(
    list(chrom = chrom, strand = strand, codons = codons),
    class = "transcript_map"
  )
}

#' A transcript's CDS parts from an annotation file
#'
#' Reads the CDS records of one transcript from a GFF3 or GTF file, a part at a
#' time so a genome-wide annotation such as GENCODE's never sits in memory
#' whole; one at a URL is downloaded to a temporary file first. A record belongs to the transcript when its `Parent` (GFF3) or
#' `transcript_id` (GFF3 or GTF) names it, with the prefixes Ensembl and
#' RefSeq put before an id (`transcript:`, `rna-`) set aside. An id without
#' a version matches any version; with one, only that version, or a record
#' with none, as Ensembl's GFF3 files write their ids, which a message says.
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
  unversioned <- function(id) sub("\\.\\d+$", "", id)
  bare <- unversioned(transcript)
  local <- file
  if (grepl("^https?://", file)) {
    local <- tempfile()
    on.exit(unlink(local), add = TRUE)
    curl::curl_download(file, local)
  }
  # gzfile() reads a plain file too, and every part of a bgzipped one
  con <- gzfile(local, open = "rt")
  on.exit(close(con), add = TRUE, after = FALSE)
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
    id == transcript | id == bare | (bare == transcript & unversioned(id) == bare)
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
  if (found == bare && bare != transcript) {
    message("the file gives no version for ", bare, ", so it may not be ", transcript)
  }
  cols <- cols[keep]
  field <- function(k) vapply(cols, `[`, "", k)
  as_cds_frame(data.frame(
    chrom = field(1), start = as.numeric(field(4)), end = as.numeric(field(5)),
    strand = field(7), phase = field(8),
    transcript = found
  ))
}

# The transcript ids a GFF3 or GTF record names: GFF3's Parent and
# transcript_id, GTF's transcript_id, with the prefixes Ensembl
# (transcript:) and RefSeq (rna-) put before an id set aside. Ensembl's GTF
# holds the version apart, in transcript_version
record_transcripts <- function(attr) {
  gtf <- function(field) {
    m <- regmatches(attr, regexec(paste0(field, ' "([^"]+)"'), attr))[[1]]
    m[-1]
  }
  ids <- gtf("transcript_id")
  version <- gtf("transcript_version")
  if (length(ids) && length(version) && !grepl("\\.\\d+$", ids)) ids <- paste0(ids, ".", version)
  pairs <- strsplit(strsplit(attr, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  for (kv in pairs) {
    if (length(kv) == 2 && trimws(kv[1]) %in% c("Parent", "transcript_id")) {
      ids <- c(ids, strsplit(utils::URLdecode(kv[2]), ",", fixed = TRUE)[[1]])
    }
  }
  unique(sub("^(transcript:|rna-)", "", ids))
}

#' Translate a transcript from the genome
#'
#' Reads each codon's bases off the genome through the transcript's codons,
#' complementing them on the minus strand, and translates them with the
#' standard genetic code. The protein comes from the genome the transcript is
#' annotated on, so it is the sequence to align to a structure even where a
#' reference protein differs. A gene read by another code, as most species'
#' mitochondrial genes are, has other residues, so take its protein from UniProt
#' or RefSeq instead. A stop codon before the last is a sign of one, and warned of.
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
  inside <- which(aa[-length(aa)] == "*")
  if (length(inside)) {
    warning("the protein has a stop codon at residue ", inside[1], " of ", length(aa),
      ": the transcript may be read by another genetic code than the standard one, as a mitochondrion's is, ",
      "or `sequence` or `start` may be another genome's", call. = FALSE)
  }
  paste(aa, collapse = "")
}

GENETIC_CODE <- local({
  bases <- c("T", "C", "A", "G")
  codons <- paste0(rep(bases, each = 16), rep(rep(bases, each = 4), 4), rep(bases, 16))
  aa <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
  stats::setNames(aa, codons)
})

as_cds_frame <- function(cds) {
  one_transcript <- function(ids) {
    if (length(ids) > 1) {
      stop("the CDS parts are of several transcripts: ", paste(utils::head(ids, 5), collapse = ", "),
        if (length(ids) > 5) ", ...", "; pass one's", call. = FALSE)
    }
  }
  if (inherits(cds, "GRangesList")) {
    one_transcript(names(cds) %||% seq_along(cds))
    cds <- unlist(cds)
  }
  if (inherits(cds, "GRanges")) {
    meta <- as.data.frame(S4Vectors::mcols(cds))
    cds <- data.frame(
      chrom = as.character(GenomicRanges::seqnames(cds)),
      start = GenomicRanges::start(cds), end = GenomicRanges::end(cds),
      strand = as.character(GenomicRanges::strand(cds)),
      transcript = if ("transcript_id" %in% names(meta)) as.character(meta$transcript_id) else NA,
      phase = if ("phase" %in% names(meta)) meta$phase else NA
    )
  }
  cds <- as.data.frame(cds)
  if (!"chrom" %in% names(cds) && "seqnames" %in% names(cds)) cds$chrom <- cds$seqnames
  missing_cols <- setdiff(c("chrom", "start", "end", "strand"), names(cds))
  if (length(missing_cols)) {
    stop("the CDS table lacks ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (!nrow(cds)) stop("there are no CDS parts", call. = FALSE)
  if (anyNA(cds$start) || anyNA(cds$end)) stop("a CDS part lacks a start or an end", call. = FALSE)
  ids <- unique(cds[["transcript"]] %||% cds[["transcript_id"]])
  one_transcript(ids[!is.na(ids)])
  # GFF3 writes "." for no phase
  cds$phase <- if ("phase" %in% names(cds)) {
    suppressWarnings(as.integer(as.character(cds$phase)))
  } else {
    0L
  }
  cds$phase[is.na(cds$phase)] <- 0L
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
  at <- if (is.numeric(pos)) pos else as.numeric(as.character(pos))
  hit <- match(at, cod$pos)
  data.frame(pos = pos, protein_pos = cod$protein_pos[hit], codon_base = cod$codon_base[hit])
}

#' @rdname genome_to_protein
#' @export
protein_to_genome <- function(transcript, protein_pos) {
  cod <- transcript$codons
  pieces <- lapply(protein_pos, function(p) {
    g <- sort(cod$pos[cod$protein_pos %in% p])
    if (!length(g)) return(list(start = NA_real_, end = NA_real_))
    breaks <- which(diff(g) != 1)
    list(start = g[c(1, breaks + 1)], end = g[c(breaks, length(g))])
  })
  n <- vapply(pieces, function(x) length(x$start), 0L)
  data.frame(
    protein_pos = rep(protein_pos, n), chrom = rep(transcript$chrom, sum(n)),
    start = as.numeric(unlist(lapply(pieces, `[[`, "start"))),
    end = as.numeric(unlist(lapply(pieces, `[[`, "end"))),
    strand = rep(transcript$strand, sum(n))
  )
}

#' The residues each coding exon encodes
#'
#' @param transcript A [transcript_map()].
#' @return A data frame with a row per coding exon, in transcription order:
#'   `exon`, counted from the first coding exon, so an exon that is all
#'   untranslated has no number; `chrom`, `start`, `end` (1-based closed,
#'   coding bases only) and `strand`; and `protein_start` and `protein_end`,
#'   the first and last residue with a base in the exon. A codon split by an
#'   intron belongs to both its exons, and the stop codon counts as a residue
#'   when the CDS includes it.
#' @export
#' @examples
#' tp53 <- read.csv(system.file("extdata", "NM_000546.6.cds.csv", package = "ggprotein3d"))
#' coding_exons(transcript_map(tp53))
coding_exons <- function(transcript) {
  cod <- transcript$codons
  cod <- cod[order(cod$pos, decreasing = transcript$strand == "-"), ]
  exon <- cumsum(c(TRUE, abs(diff(cod$pos)) != 1))
  each <- function(x, f) as.vector(tapply(x, exon, f))
  data.frame(
    exon = unique(exon), chrom = transcript$chrom,
    start = each(cod$pos, min), end = each(cod$pos, max), strand = transcript$strand,
    protein_start = each(cod$protein_pos, min), protein_end = each(cod$protein_pos, max)
  )
}

# Chromosome names as one style writes them: "17" for "chr17", "M" for "MT",
# and a human chromosome for its RefSeq accession, NC_000017.11
plain_chrom <- function(chrom) {
  chrom <- sub("^chr", "", as.character(chrom), ignore.case = TRUE)
  human <- grepl("^NC_0000(0[1-9]|1[0-9]|2[0-4])\\.\\d+$", chrom)
  chrom[human] <- c(1:22, "X", "Y")[as.integer(substr(chrom[human], 8, 9))]
  chrom[grepl("^(MT|NC_012920\\.\\d+)$", chrom)] <- "M"
  chrom
}

# Which positions are on the transcript's chromosome. An accession of another
# genome cannot be told from a chromosome's name, so the positions are taken
# as they are, with a warning
on_chrom <- function(chrom, transcript) {
  here <- plain_chrom(transcript$chrom)
  there <- plain_chrom(chrom)
  accession <- function(x) grepl("^[A-Z]{1,6}_?\\d+\\.\\d+$", x)
  if (length(there) && accession(here) != all(accession(there))) {
    warning("cannot tell whether ", there[1], " is the transcript's chromosome, ",
      transcript$chrom, ", so every position is taken to be on it", call. = FALSE)
    return(rep(TRUE, length(there)))
  }
  there %in% here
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
#'   `ref`, `alt` or a score, but for those this function adds), or a
#'   `GenomicRanges::GRanges`, placed by its start. A position whose `chrom`
#'   (or `seqnames`) is not the transcript's chromosome misses it, with `17`
#'   and `chr17` the same; a table without either is taken to be on it.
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
    x <- data.frame(
      chrom = as.character(GenomicRanges::seqnames(x)), pos = GenomicRanges::start(x),
      as.data.frame(S4Vectors::mcols(x))
    )
  } else if (!is.data.frame(x)) {
    x <- data.frame(pos = x)
  }
  if (!"pos" %in% names(x)) stop("x needs a pos column", call. = FALSE)
  x <- x[setdiff(names(x), c("protein_pos", "codon_base", "aa", "chain", "residue",
    "ins_code", "label_seq_id", "plddt"))]
  g <- genome_to_protein(transcript, x$pos)
  chrom <- x[["chrom"]] %||% x[["seqnames"]]
  if (!is.null(chrom)) g[!on_chrom(chrom, transcript), c("protein_pos", "codon_base")] <- NA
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
  res <- res[res$polymer & res$entity == mapping$entity, ]
  key <- paste(out$chain, out$label_seq_id)
  out$plddt <- res$plddt[match(key, paste(res$chain, res$label_seq_id))]
  rownames(out) <- NULL
  out
}
