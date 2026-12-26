#' Superpose one structure on another
#'
#' Moves `x` as a rigid body onto `onto`, fitting the CA atoms of the residues
#' the two share. Residues pair through one protein: both are mapped to it
#' with [map_protein()], so a model and a crystal of the same protein, or two
#' constructs of it, pair residue for residue whatever their numbering.
#'
#' The fit is least squares (Kabsch), then refined as PyMOL's `super` refines
#' one: pairs farther apart than `cutoff` times the RMSD are left out and the
#' rest fitted again, up to `cycles` times, so a domain that moves or a
#' disordered tail does not drag the fit off the rigid core.
#'
#' @param x The structure to move: a [read_structure()] structure, or a
#'   [map_protein()] mapping of it.
#' @param onto The structure it is moved onto, likewise. Given two structures,
#'   both are mapped to the first of `onto`'s proteins that `x` holds; given
#'   one mapping, both to its protein. Two mappings must be of the same
#'   protein.
#' @param on Optional protein positions (1-based) to fit on, such as one
#'   domain's; every shared residue by default.
#' @param cycles How many times to refit without the outlying pairs; 0 for
#'   one fit on every pair.
#' @param cutoff A pair is left out when farther apart than this many times
#'   the RMSD.
#' @return `x`, a structure or a mapping as it was given, its residues moved.
#'   `attr(, "superposition")` holds `rmsd` (angstroms, over the pairs
#'   fitted), `pairs` (how many were fitted), `shared` (how many the two
#'   share), and the `rotation` and `translation` applied:
#'   `xyz %*% t(rotation) + translation`. The structure keeps the whole move
#'   from its file's coordinates as `transform`, which [pymol_save()] applies.
#' @seealso [ggprotein()], which draws several structures in one plot.
#' @export
#' @examples
#' ex <- function(f) system.file("extdata", f, package = "ggprotein3d")
#' crystal <- read_structure(ex("1TUP.cif.gz"))
#' model <- read_structure(ex("AF-P04637-F1.cif.gz"))
#' fitted <- superpose(model, crystal)
#' attr(fitted, "superposition")$rmsd
superpose <- function(x, onto, on = NULL, cycles = 5, cutoff = 2) {
  if (inherits(onto, "protein_mapping")) {
    target <- onto
    mobile <- if (inherits(x, "protein_mapping")) x else map_protein(x, target$protein)
  } else if (inherits(x, "protein_mapping")) {
    mobile <- x
    target <- map_protein(onto, mobile$protein)
  } else {
    mobile <- map_to_shared(x, onto)
    target <- map_protein(onto, mobile$protein)
  }
  if (!identical(mobile$protein, target$protein)) {
    stop("superpose() pairs residues through one protein: map both structures to the same sequence", call. = FALSE)
  }
  if (mobile$low_similarity || target$low_similarity) {
    warning("the two structures may not share a protein: ",
      (if (mobile$low_similarity) mobile else target)$description, call. = FALSE)
  }
  ca <- function(m) {
    r <- structure_residues(m$structure, m)
    r <- r[r$chain == m$chain & !is.na(r$protein_pos), ]
    if (!is.null(on)) r <- r[r$protein_pos %in% on, ]
    r
  }
  a <- ca(mobile)
  b <- ca(target)
  shared <- intersect(a$protein_pos, b$protein_pos)
  if (length(shared) < 3) {
    stop("the structures share ", length(shared), " residue(s) to fit on; a fit needs three", call. = FALSE)
  }
  xyz <- function(r) as.matrix(r[match(shared, r$protein_pos), c("x", "y", "z")])
  p <- xyz(a)
  q <- xyz(b)
  keep <- rep(TRUE, nrow(p))
  for (cycle in seq_len(cycles + 1)) {
    fit <- kabsch(p[keep, , drop = FALSE], q[keep, , drop = FALSE])
    apart <- sqrt(rowSums((move_points(p, fit) - q)^2))
    rmsd <- sqrt(mean(apart[keep]^2))
    # a hair's allowance, so the rounding of an exact fit leaves no pair out
    core <- keep & apart <= cutoff * rmsd + 1e-8
    if (cycle > cycles || all(core == keep) || sum(core) < 3) break
    keep <- core
  }
  s <- mobile$structure
  for (cols in list(c("x", "y", "z"), c("gx", "gy", "gz"))) {
    s$residues[, cols] <- move_points(s$residues[, cols], fit)
  }
  # what has moved the residues from where the file has them, for a renderer
  # that reads the file
  before <- s$transform %||% list(rotation = diag(3), translation = c(0, 0, 0))
  s$transform <- list(
    rotation = fit$rotation %*% before$rotation,
    translation = drop(fit$rotation %*% before$translation) + fit$translation
  )
  out <- if (inherits(x, "protein_mapping")) {
    x$structure <- s
    x
  } else {
    s
  }
  attr(out, "superposition") <- list(
    rmsd = rmsd, pairs = sum(keep), shared = length(shared),
    rotation = fit$rotation, translation = fit$translation
  )
  message(sprintf("superposed on %d of %d shared CA atoms, RMSD %.2f \u00c5", sum(keep), length(shared), rmsd))
  out
}

# `x` mapped to the first of `onto`'s proteins it holds; to the first at all,
# whose low similarity superpose() then reports, where it holds none
map_to_shared <- function(x, onto) {
  proteins <- unique(onto$entities$sequence[!onto$entities$nucleic_acid])
  if (!length(proteins)) stop("the structure to move onto has no protein entity", call. = FALSE)
  maps <- lapply(proteins, function(p) tryCatch(map_protein(x, p), error = function(e) NULL))
  maps <- maps[!vapply(maps, is.null, NA)]
  if (!length(maps)) stop("the structures share no protein", call. = FALSE)
  shared <- which(!vapply(maps, `[[`, NA, "low_similarity"))
  maps[[c(shared, 1)[1]]]
}

# The proper rotation and the translation that bring the points `p` nearest
# the points `q`, row for row, as move_points() applies them
kabsch <- function(p, q) {
  cp <- colMeans(p)
  cq <- colMeans(q)
  s <- svd(crossprod(sweep(p, 2, cp), sweep(q, 2, cq)))
  flip <- diag(c(1, 1, sign(det(s$v %*% t(s$u)))))
  rotation <- s$v %*% flip %*% t(s$u)
  list(rotation = rotation, translation = cq - drop(rotation %*% cp))
}

# Points, a row each, turned by a `move`'s rotation and then shifted by its
# translation
move_points <- function(xyz, move) {
  xyz <- as.matrix(xyz)
  xyz %*% t(move$rotation) + rep(move$translation, each = nrow(xyz))
}
