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
#' @param x A [read_structure()] structure, or a [map_protein()] mapping,
#'   whose protein positions then reach the data as `protein_pos`. A
#'   structure alone is mapped to its own first protein entity.
#' @param mapping Default aesthetics, added to the residue mapping.
#' @param view A [protein_view()].
#' @return A ggplot.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz", package = "ggprotein3d"))
#' ggprotein(s) +
#'   geom_backbone(ggplot2::aes(colour = plddt)) +
#'   ggplot2::scale_colour_viridis_c(name = "pLDDT")
ggprotein <- function(x, mapping = ggplot2::aes(), view = protein_view()) {
  if (inherits(x, "protein_mapping")) {
    m <- x
    s <- x$structure
  } else {
    stopifnot(inherits(x, "protein_structure"))
    s <- x
    m <- if (any(!s$entities$nucleic_acid)) map_protein(s) else NULL
  }
  data <- project_residues(structure_residues(s, m), view)
  attr(data, "protein3d") <- list(
    structure = s, mapping = m, view = attr(data, "view")
  )
  base <- ggplot2::aes(
    x = .data$px, y = .data$py, depth = .data$depth, cue = .data$depth_cue,
    chain = .data$chain,
    seq = .data$label_seq_id, ss = .data$ss
  )
  ggplot2::ggplot(data, utils::modifyList(base, mapping)) +
    ggplot2::coord_fixed() +
    ggplot2::theme_void()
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
  if (!is.null(view$chains)) use <- use & residues$chain %in% view$chains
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

project_residues <- function(residues, view) {
  frame <- view_frame(residues, view)
  xyz <- sweep(as.matrix(residues[, c("x", "y", "z")]), 2, frame$center)
  p <- xyz %*% t(frame$rotation)
  residues$px <- p[, 1]
  residues$py <- p[, 2]
  residues$depth <- p[, 3]
  # 0 farthest, 1 nearest, over the whole structure, so every layer's depth
  # cue agrees
  rng <- range(residues$depth[residues$polymer], residues$depth, finite = TRUE)
  residues$depth_cue <- (residues$depth - rng[1]) / max(diff(rng), 1e-9)
  attr(residues, "view") <- c(frame, list(spec = view))
  residues
}
