ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
af_url <- "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.cif"
af <- function() read_structure(ex("AF-P04637-F1.cif.gz"), url = af_url)
tup <- function() read_structure(ex("1TUP.cif.gz"))
p53 <- function() paste(readLines(ex("P04637.fasta"))[-1], collapse = "")
tp53_tx <- function() transcript_map(read.csv(ex("NM_000546.6.cds.csv")))

# The colour the plugin paints each residue of `r` from a spec's
# encoding.color, by the rules its docs/per-residue-values.md gives: a field of
# its own reads the residue, and a lookup the protein position of the mapped
# entity's chains, or each residue's site. A name a scale does not list is an
# error, since the plugin deals it a palette colour
painted <- function(spec, r, mapping) {
  color <- spec$encoding$color
  if (!is.null(color$value)) return(rep(color$value, nrow(r)))
  own <- c(chain = "chain", plddt = "plddt", bFactor = "b_factor", residueName = "residue_name", residue = "residue")
  lookup <- spec$transform[[1]]
  on <- rep(TRUE, nrow(r))
  v <- if (color$field %in% names(own)) {
    r[[own[[color$field]]]]
  } else {
    stopifnot(identical(lookup$as, color$field), !anyDuplicated(names(lookup$from$values)))
    by_site <- identical(lookup$from$key, "site")
    if (!by_site) on <- r$entity %in% mapping$entity
    unlist(lookup$from$values)[if (by_site) paste0(r$chain, ":", r$residue, r$ins_code) else as.character(r$protein_pos)]
  }
  s <- color$scale
  out <- if (s$type == "ordinal") {
    at <- match(as.character(v), unlist(s$domain))
    if (is.null(s$unknown) && any(on & is.na(at) & !is.na(v))) stop("the plugin deals a colour to a name the scale leaves out")
    ifelse(is.na(at) & !is.na(v), s$unknown %||% NA, unlist(s$range)[at])
  } else if (s$type == "threshold") {
    unlist(s$range)[findInterval(v, unlist(s$domain)) + 1]
  } else {
    along <- switch(s$type, log = log, symlog = function(x) sign(x) * log1p(abs(x)), identity)
    t <- (along(v) - along(s$domainMin)) / (along(s$domainMax) - along(s$domainMin))
    stops <- grDevices::col2rgb(unlist(s$range))
    # read off a table of 256 colours
    t <- round(pmin(pmax(t, 0), 1) * 255) / 255
    channel <- function(k) stats::approx(seq(0, 1, length.out = ncol(stops)), stops[k, ], t)$y
    rgb <- vapply(1:3, channel, numeric(length(v)))
    ifelse(is.na(t), NA, grDevices::rgb(round(ifelse(is.na(rgb), 0, rgb)), maxColorValue = 255))
  }
  out[is.na(out)] <- s$invalid %||% "#CCCCCC"
  ifelse(on, out, "#CCCCCC")
}

# How many of the residues a plot of one structure draws the 3D view paints
# another colour, and how many its warning says
painted_otherwise <- function(p) {
  said <- 0
  spec <- withCallingHandlers(protein3d_spec(p), warning = function(w) {
    n <- regmatches(conditionMessage(w), regexec("gives (\\d+) of", conditionMessage(w)))[[1]][2]
    if (!is.na(n)) said <<- as.integer(n)
    invokeRestart("muffleWarning")
  })
  meta <- attr(p$data, "protein3d")
  # the colours ggplot2 built, the last layer's and panel's of a residue's
  layers <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomBackbone"), NA))
  drawn <- do.call(rbind, lapply(ggplot2::ggplot_build(p)$data[layers], `[`, c("chain", "seq", "colour")))
  drawn <- drawn[!duplicated(drawn[c("chain", "seq")], fromLast = TRUE), ]
  r <- structure_residues(meta$structure, meta$mapping)
  r <- r[match(paste(drawn$chain, drawn$seq), paste(r$chain, r$label_seq_id)), ]
  view <- grDevices::col2rgb(painted(spec, r, meta$mapping))
  plot <- grDevices::col2rgb(drawn$colour)
  # no value is a grey in both, and the two greys differ
  grey <- function(m) m[1, ] == m[2, ] & m[2, ] == m[3, ] & m[1, ] > 0 & m[1, ] < 255
  c(painted = sum(apply(abs(view - plot), 2, max) > 10 & !(grey(view) & grey(plot))), said = said)
}
