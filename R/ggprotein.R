#' A protein structure as a ggplot
#'
#' Starts a ggplot of a structure's residues, projected onto the page by
#' `view`. Its data is [structure_residues()] with the projected `px`, `py`
#' and `depth` (angstroms toward the viewer) added, and `depth_cue`, depth
#' from 0 at the back to 1 at the front, which the layers shade by; and `x`, `y` map to `px`, `py`, so any ggplot2 geom
#' draws residues as well as the `geom_backbone()`, `geom_residue()`,
#' `geom_residue_label()` and `geom_distance()` layers do.
#'
#' The same plot compiles to an interactive Mol* view with [protein3d()]:
#' the backbone's color scale, each residue layer, each distance and the
#' view's angle carry over.
#'
#' Several structures draw in one plot from a list of them, named or not,
#' such as a crystal and a model [superpose()] has moved onto it. The first
#' sets the angle, and is the one residue tables, sites and distances name;
#' the data gains a `structure` column of the list's names, to color or
#' filter by, and every structure's `protein_pos` is in the first's protein.
#'
#' @param x A [read_structure()] structure, or a [map_protein()] mapping,
#'   whose protein positions then reach the data as `protein_pos`. A
#'   structure alone is mapped to its own first protein entity. Or a list of
#'   either, to draw them together.
#' @param mapping Default aesthetics, added to the residue mapping.
#' @param view A [protein_view()].
#' @return A ggplot.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz", package = "ggprotein3d"))
#' ggprotein(s) +
#'   geom_backbone(ggplot2::aes(colour = plddt)) +
#'   ggplot2::scale_colour_viridis_c(name = "pLDDT")
#'
#' # the model on the crystal it predicts
#' crystal <- read_structure(system.file("extdata", "1TUP.cif.gz", package = "ggprotein3d"))
#' ggprotein(list(crystal = crystal, AlphaFold = superpose(s, crystal))) +
#'   geom_backbone(ggplot2::aes(colour = structure))
ggprotein <- function(x, mapping = ggplot2::aes(), view = protein_view()) {
  parts <- if (inherits(x, c("protein_mapping", "protein_structure"))) list(x) else x
  if (!is.list(parts) || !length(parts) ||
    !all(vapply(parts, inherits, NA, c("protein_mapping", "protein_structure")))) {
    stop("ggprotein() takes a structure, a mapping, or a list of them", call. = FALSE)
  }
  if (inherits(parts[[1]], "protein_mapping")) {
    m <- parts[[1]]
    s <- m$structure
  } else {
    s <- parts[[1]]
    m <- if (any(!s$entities$nucleic_acid)) map_protein(s) else NULL
  }
  residues <- structure_residues(s, m)
  others <- unname(lapply(parts[-1], also_mapping, reference = m))
  ids <- NULL
  if (length(parts) > 1) {
    ids <- names(parts) %||% rep("", length(parts))
    unnamed <- !nzchar(ids)
    ids[unnamed] <- vapply(parts[unnamed], function(p) {
      id <- if (inherits(p, "protein_mapping")) p$structure$id else p$id
      if (nzchar(id)) id else "structure"
    }, "")
    ids <- make.unique(ids)
    residues <- do.call(rbind, c(
      list(with_structure(residues, ids[1])),
      Map(function(o, id) with_structure(structure_residues(o$structure, o$mapping), id), others, ids[-1])
    ))
    residues$structure <- factor(residues$structure, levels = ids)
  }
  first <- if (is.null(ids)) rep(TRUE, nrow(residues)) else residues$structure == ids[1]
  # what tells the chains drawn apart: two structures may both have a chain A,
  # and two entities of one structure one author id
  chain_by <- c(if (!is.null(ids)) "structure", "chain")
  polymers <- unique(residues[residues$polymer, c(chain_by, "entity")])
  if (anyDuplicated(polymers[chain_by])) chain_by <- c(chain_by, "entity")
  data <- project_residues(residues, view, view_frame(residues[first, , drop = FALSE], view))
  attr(data, "protein3d") <- list(
    structure = s, mapping = m, view = attr(data, "view"), structures = ids,
    others = others, chain_by = chain_by
  )
  base <- ggplot2::aes(
    x = .data$px, y = .data$py, depth = .data$depth, cue = .data$depth_cue,
    chain = !!rlang::expr(paste(!!!lapply(chain_by, function(by) rlang::expr(.data[[!!by]])))),
    seq = .data$label_seq_id, ss = .data$ss
  )
  if (!is.null(data$guide_px)) {
    base <- utils::modifyList(base, ggplot2::aes(
      guide_x = .data$guide_px, guide_y = .data$guide_py, guide_depth = .data$guide_depth,
      nucleotide = .data$nucleotide, page_x = .data$px, page_y = .data$py
    ))
  }
  if (any(data$nucleotide)) {
    data$base_ring <- base_rings(data, attr(data, "protein3d"))
    base <- utils::modifyList(base, ggplot2::aes(ring = .data$base_ring))
  }
  ggplot2::ggplot(data, utils::modifyList(base, mapping)) +
    ggplot2::coord_fixed() +
    ggplot2::theme_void()
}

# The atoms round a base, a pyrimidine's one ring and the two a purine's share an
# edge of, and the sugar's that holds it. A 7-deazapurine has a C7
RING_ATOMS <- c("N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9")
SUGAR_ATOM <- "C1'"

# Each nucleotide's base in the page's frame: a matrix of its ring's atoms, 6 or
# 9 rows in RING_ATOMS' order, then its sugar's C1'. NULL for any other residue,
# and for a base that lacks one of them
base_rings <- function(data, meta) {
  out <- vector("list", nrow(data))
  k <- structure_number(data, meta)
  for (i in unique(k[data$nucleotide])) {
    s <- plot_structures(meta)[[i]]
    a <- structure_atoms(s)$atoms
    a <- a[s$residues$nucleotide[a$row], ]
    a$atom <- sub("*", "'", a$atom, fixed = TRUE)
    a$atom[a$atom == "C7" & !paste(a$row, "N7") %in% paste(a$row, a$atom)] <- "N7"
    a <- a[a$atom %in% c(RING_ATOMS, SUGAR_ATOM) & !duplicated(a[c("row", "atom")]), ]
    a <- a[order(a$row, match(a$atom, c(RING_ATOMS, SUGAR_ATOM))), ]
    xyz <- unname(sweep(as.matrix(a[c("x", "y", "z")]), 2, meta$view$center) %*% t(meta$view$rotation))
    at <- split(seq_len(nrow(a)), a$row)
    pyrimidine <- c(RING_ATOMS[1:6], SUGAR_ATOM)
    whole <- vapply(at, function(j) {
      # thymine's methyl is a C7 or C5M, and no part of a ring
      identical(a$atom[j], c(RING_ATOMS, SUGAR_ATOM)) || identical(setdiff(a$atom[j], "N7"), pyrimidine)
    }, NA)
    here <- which(k == i & data$nucleotide)
    row <- as.character(match(stick_key(data[here, ]), stick_key(s$residues)))
    out[here] <- lapply(row, function(r) {
      if (!isTRUE(whole[r])) return(NULL)
      j <- at[[r]]
      if (!"N9" %in% a$atom[j]) j <- j[a$atom[j] != "N7"]
      xyz[j, , drop = FALSE]
    })
  }
  out
}

with_structure <- function(residues, id) {
  if (is.null(residues$protein_pos)) residues$protein_pos <- NA_integer_
  residues$structure <- id
  residues
}

# A structure drawn beside the plot's first, mapped to the first's protein
# where it holds it
also_mapping <- function(part, reference) {
  if (inherits(part, "protein_mapping")) return(list(structure = part$structure, mapping = part))
  m <- if (!is.null(reference) && any(!part$entities$nucleic_acid)) {
    tryCatch(map_protein(part, reference$protein, algorithm = reference$algorithm), error = function(e) NULL)
  }
  if (isTRUE(m$low_similarity)) m <- NULL
  list(structure = part, mapping = m)
}

# Each structure of a plot, whose `meta` ggprotein() keeps, and its mapping
# where it has one
plot_structures <- function(meta) c(list(meta$structure), lapply(meta$others, `[[`, "structure"))
plot_mappings <- function(meta) c(list(meta$mapping), lapply(meta$others, `[[`, "mapping"))

# Which of a plot's structures each row of its data `d` is of, by number. In a
# plot of one, a `structure` column is the user's. A layer whose data relabels
# the structures keeps their order, the factor's
structure_number <- function(d, meta) {
  if (is.null(meta$structures) || is.null(d$structure)) return(rep(1L, nrow(d)))
  k <- match(as.character(d$structure), meta$structures)
  if (anyNA(k) && is.factor(d$structure)) as.integer(d$structure) else k
}

# The plot's first structure's residues, which a site or a residue table
# names
reference_residues <- function(d) {
  ids <- attr(d, "protein3d")$structures
  if (is.null(ids) || is.null(d$structure)) return(d)
  d[d$structure == ids[1], , drop = FALSE]
}

#' The angle a structure is drawn from
#'
#' Centers the structure on its residues and, with `orient = "principal"`,
#' turns its longest axis across the page and its shortest toward the
#' viewer, then applies the rotations in order, in degrees, about the page's
#' axes: `turn` about the vertical, `tilt` about the horizontal, `spin` about
#' the line of sight.
#'
#' @param turn,tilt,spin Rotations in degrees.
#' @param orient `"principal"` to start from the structure's principal axes,
#'   `"file"` from the file's own x, y and z.
#' @param chains Optional author chain ids the centering and principal axes
#'   are computed from; every polymer chain by default.
#' @return A `protein_view`.
#' @export
protein_view <- function(turn = 0, tilt = 0, spin = 0,
                         orient = c("principal", "file"), chains = NULL) {
  structure(
    list(turn = turn, tilt = tilt, spin = spin, orient = match.arg(orient), chains = chains),
    class = "protein_view"
  )
}

rotation_about <- function(axis, degrees) {
  a <- degrees * pi / 180
  c <- cos(a)
  s <- sin(a)
  switch(axis,
    x = matrix(c(1, 0, 0, 0, c, s, 0, -s, c), 3),
    y = matrix(c(c, 0, -s, 0, 1, 0, s, 0, c), 3),
    z = matrix(c(c, s, 0, -s, c, 0, 0, 0, 1), 3)
  )
}

# The rows of `rotation` are the page's x, y and toward-the-viewer axes in
# the structure's coordinates; a proper rotation, so the plugin's camera
# sees what the page shows rather than its mirror image
view_frame <- function(residues, view) {
  use <- residues$polymer
  if (!is.null(view$chains)) {
    lacks <- setdiff(view$chains, residues$chain)
    if (length(lacks)) {
      stop("protein_view() centers on chains, and the structure has no chain ", paste(lacks, collapse = ", "),
        call. = FALSE)
    }
    use <- use & residues$chain %in% view$chains
  }
  if (!any(use)) use <- rep(TRUE, nrow(residues))
  xyz <- as.matrix(residues[use, c("x", "y", "z")])
  center <- colMeans(xyz)
  basis <- diag(3)
  if (view$orient == "principal" && nrow(xyz) >= 3) {
    basis <- t(eigen(stats::cov(xyz), symmetric = TRUE)$vectors)
    if (det(basis) < 0) basis[3, ] <- -basis[3, ]
  }
  turns <- rotation_about("z", view$spin) %*% rotation_about("x", view$tilt) %*%
    rotation_about("y", view$turn)
  list(rotation = turns %*% basis, center = center)
}

project_residues <- function(residues, view, frame = view_frame(residues, view)) {
  xyz <- sweep(as.matrix(residues[, c("x", "y", "z")]), 2, frame$center)
  p <- xyz %*% t(frame$rotation)
  residues$px <- p[, 1]
  residues$py <- p[, 2]
  residues$depth <- p[, 3]
  # each residue's guide atom, which orients its cartoon, on the page too
  if (all(c("gx", "gy", "gz") %in% names(residues))) {
    g <- sweep(as.matrix(residues[, c("gx", "gy", "gz")]), 2, frame$center) %*% t(frame$rotation)
    residues$guide_px <- g[, 1]
    residues$guide_py <- g[, 2]
    residues$guide_depth <- g[, 3]
  }
  # 0 farthest, 1 nearest, over the whole structure, so every layer's depth
  # cue agrees
  rng <- range(residues$depth[residues$polymer], residues$depth, finite = TRUE)
  residues$depth_cue <- (residues$depth - rng[1]) / max(diff(rng), 1e-9)
  attr(residues, "view") <- c(frame, list(spec = view))
  residues
}
