#' Read a protein structure
#'
#' Reads an mmCIF or PDB file, local or by URL, into its polymer entities and
#' one point per residue. `alphafold_structure()` and `pdb_structure()` fetch
#' one by accession. Where AlphaFold DB has models of only parts of an entry, as
#' of the SARS-CoV-2 polyprotein `"P0DTD1"`, `alphafold_structure()` takes the
#' longest, whose residues are numbered from 1.
#'
#' Residues are numbered as the protein3d plugin's Mol* view numbers them, so
#' a structure read here and opened with [protein3d()] agree residue for
#' residue:
#' - `residue` is the author number (`auth_seq_id`), the one papers cite: in
#'   1TUP, p53's R248 is chain A residue 248
#' - `label_seq_id` is the position in the entity's full sequence, observed or
#'   not, which is how Mol* addresses a residue
#'
#' @param file A path or URL of an mmCIF or PDB file, gzipped or not.
#' @param url Optional, where the same file is served, for a local copy of a
#'   public file: [protein3d()] then has the view fetch it there, where a
#'   local file otherwise travels inside the link.
#' @param uniprot A UniProt accession, such as `"P04637"`.
#' @param pdb A four-character PDB id, such as `"1TUP"`.
#' @return A `protein_structure`: a list with `id`, `title`, `source`, `models`
#'   (how many the file holds, of which the first is read), `entities` (a data frame, one row per polymer entity) and `residues` (see
#'   [structure_residues()]).
#' @export
#' @examples
#' tp53 <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz",
#'   package = "ggprotein3d"))
#' tp53
read_structure <- function(file, url = NULL) {
  remote <- grepl("^https?://", file)
  text <- read_text(file)
  s <- js_call("readStructure", list(text = text))
  if (!is.null(url)) {
    return(new_structure(s, source = url, remote = TRUE, text = text))
  }
  new_structure(s, source = file, remote = remote, text = text)
}

#' @rdname read_structure
#' @param version AlphaFold DB model version. `NULL` asks AlphaFold DB's
#'   prediction API for the current model.
#' @export
alphafold_structure <- function(uniprot, version = NULL) {
  stopifnot(is.character(uniprot), length(uniprot) == 1)
  url <- if (is.null(version)) {
    api <- sprintf("https://alphafold.ebi.ac.uk/api/prediction/%s", uniprot)
    listing <- tryCatch(read_text(api), error = function(e) {
      # its answer for an accession it has never folded, or that is none
      if (!grepl("^HTTP 40[04] ", conditionMessage(e))) stop(e)
      "[]"
    })
    js_call("alphaFoldUrl", list(listing = listing)) %||%
      stop("AlphaFold DB has no model of ", uniprot, call. = FALSE)
  } else {
    sprintf(
      "https://alphafold.ebi.ac.uk/files/AF-%s-F1-model_%s.cif",
      uniprot, version
    )
  }
  s <- read_structure(url)
  s$uniprot <- uniprot
  s
}

#' @rdname read_structure
#' @export
pdb_structure <- function(pdb) {
  stopifnot(is.character(pdb), length(pdb) == 1, nchar(pdb) == 4)
  s <- read_structure(sprintf("https://files.rcsb.org/download/%s.cif", toupper(pdb)))
  s$pdb <- toupper(pdb)
  s
}

# AlphaFold DB refuses an agent that names curl, which reads as an outage
read_text <- function(file) {
  cache <- the$downloads %||% (the$downloads <- new.env(parent = emptyenv()))
  if (grepl("^https?://", file)) {
    if (!is.null(cache[[file]])) {
      return(cache[[file]])
    }
    h <- curl::new_handle(useragent = "Mozilla/5.0 (ggprotein3d)")
    res <- curl::curl_fetch_memory(file, handle = h)
    if (res$status_code >= 400) {
      stop(sprintf("HTTP %d fetching %s", res$status_code, file), call. = FALSE)
    }
    raw <- res$content
  } else {
    if (!file.exists(file)) stop("no such file: ", file, call. = FALSE)
    raw <- readBin(file, "raw", file.size(file))
  }
  text <- rawToChar(gunzip(raw))
  if (grepl("^https?://", file)) cache[[file]] <- text
  text
}

# Bytes, unzipped if they are gzipped. bgzip writes a file as many gzip
# members one after another, which memDecompress() never returns from and
# gzcon() stops after the first of; gzfile() reads them all.
gunzip <- function(raw) {
  if (length(raw) < 2 || raw[1] != as.raw(0x1f) || raw[2] != as.raw(0x8b)) return(raw)
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(raw, f)
  con <- gzfile(f, open = "rb")
  on.exit(close(con), add = TRUE, after = FALSE)
  chunks <- list()
  while (length(chunk <- readBin(con, "raw", 2^22))) chunks[[length(chunks) + 1]] <- chunk
  do.call(c, chunks)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

new_structure <- function(s, source, remote, text) {
  r <- s$residues
  residues <- data.frame(
    chain = as.character(r$chain),
    entity = as.character(r$entity),
    label_seq_id = as.integer(r$labelSeqId),
    residue = as.integer(r$authSeqId),
    ins_code = as.character(r$insCode),
    residue_name = as.character(r$compId),
    x = as.numeric(r$x), y = as.numeric(r$y), z = as.numeric(r$z),
    gx = as.numeric(r$gx), gy = as.numeric(r$gy), gz = as.numeric(r$gz),
    b_factor = as.numeric(r$b),
    polymer = as.logical(r$polymer),
    nucleotide = as.logical(r$nucleotide),
    aa = as.character(r$aa)
  )
  residues$ss <- if (isTRUE(s$hasSs)) as.character(r$ss) else residue_trace_ss(residues)
  residues$plddt <- if (isTRUE(s$plddt)) residues$b_factor else NA_real_
  entities <- data.frame(
    entity = vapply(s$entities, function(e) e$entityId, ""),
    chains = I(lapply(s$entities, function(e) as.character(e$chains))),
    length = vapply(s$entities, function(e) nchar(e$seq), 0L),
    nucleic_acid = vapply(s$entities, function(e) isTRUE(e$nucleicAcid), NA),
    uniprot = vapply(s$entities, function(e) e$uniProt$accession %||% NA_character_, ""),
    sequence = vapply(s$entities, function(e) e$seq, "")
  )
  entities$seq_ids <- I(lapply(s$entities, function(e) as.integer(e$seqIds)))
  structure(
    list(
      id = s$id, title = s$title, format = s$format, plddt = isTRUE(s$plddt),
      models = as.integer(s$models), source = source, remote = remote, text = text,
      entities = entities, residues = residues
    ),
    class = "protein_structure"
  )
}

#' @export
print.protein_structure <- function(x, ...) {
  cat(sprintf("<protein_structure> %s%s\n", x$id, if (nzchar(x$title)) paste0(": ", x$title) else ""))
  for (i in seq_len(nrow(x$entities))) {
    e <- x$entities[i, ]
    cat(sprintf(
      "  entity %s, chain%s %s: %d %s%s\n",
      e$entity, if (length(e$chains[[1]]) > 1) "s" else "",
      paste(e$chains[[1]], collapse = ","), e$length,
      if (e$nucleic_acid) "nucleotides" else "residues",
      if (!is.na(e$uniprot)) paste0(" (UniProt ", e$uniprot, ")") else ""
    ))
  }
  lig <- unique(x$residues$residue_name[!x$residues$polymer])
  if (length(lig)) cat("  ligands:", paste(lig, collapse = ", "), "\n")
  if (x$plddt) cat("  B-factor column holds pLDDT\n")
  invisible(x)
}

#' The residues of a structure
#'
#' One row per residue of the structure's first model, its point the CA atom
#' (a nucleotide's C4'), a ligand's the centroid of its atoms. With a
#' [map_protein()] mapping, `protein_pos` gives each residue of the mapped
#' chains its 1-based position in the protein.
#'
#' `ss` is each residue's secondary structure, `"H"` in a helix, `"E"` in a
#' strand and `"C"` elsewhere, as the file records it (an mmCIF file's
#' `struct_conf` and `struct_sheet_range`, a PDB file's `HELIX` and `SHEET`),
#' which is what PyMOL and Mol* draw. A file that records none, as a bare
#' model often does, has it read off the shape of its CA trace instead.
#'
#' @param structure A [read_structure()] structure.
#' @param mapping Optional, a [map_protein()] mapping of this structure.
#' @return A data frame: `chain` (author chain id), `entity`, `label_seq_id`,
#'   `residue` (author number), `ins_code`, `residue_name`, `aa`, `ss`, `x`,
#'   `y`, `z` (angstroms), `gx`, `gy`, `gz` (the guide atom a cartoon is
#'   oriented by: an amino acid's carbonyl O, a nucleotide's N1 or N3, else
#'   `NA`), `b_factor` (its CA's, a nucleotide's O3', or its first atom's),
#'   `plddt` (the B-factor of a model that states it holds pLDDT, else `NA`),
#'   `polymer`, `nucleotide`, and `protein_pos` with a mapping.
#' @export
structure_residues <- function(structure, mapping = NULL) {
  r <- structure$residues
  if (!is.null(mapping)) {
    hit <- r$entity %in% mapping$entity & r$chain %in% mapping$chains
    pos <- mapping$positions
    r$protein_pos <- NA_integer_
    r$protein_pos[hit] <- pos$protein_pos[match(r$label_seq_id[hit], pos$label_seq_id)]
  }
  r
}
