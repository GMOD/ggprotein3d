#' A structure's backbone as a cartoon
#'
#' Draws each polymer chain as a cartoon through its residues' points: a
#' helix as a coiled ribbon, a strand as a flat arrow and the rest as a
#' smooth tube, outlined, with the farther parts fogged. Each stretch takes
#' the aesthetics of its residue, so `colour` maps any residue column:
#' `plddt`, `chain`, or a column joined on. A chain breaks where residues
#' are missing from the model.
#'
#' The cartoon is solid, as PyMOL's and Mol*'s are: a tube round its curve, a
#' helix as a tube flattened into an oval, as PyMOL's default helices are,
#' and a strand as a box as thick as `ribbon_thickness`. A strand's ribbon
#' lies in its residues' peptide planes, where PyMOL lays it and Mol* very
#' nearly, and a helix's on the cylinder its residues coil round. The curve
#' is Mol*'s: a spline through the residues' points, tighter through a
#' helix, which keeps its coil round. Each residue is drawn from half way to
#' the one before it to half way to the next, so a helix or strand takes its
#' shape where it takes its color. Every surface is lit by PyMOL's default
#' lighting.
#'
#' The drawing is vector graphics: flat polygons, painted from the back. To
#' find which polygons show and the order to paint them in, the layer
#' ray-casts the cartoon into an image with pixels `sampling` mm wide when
#' the plot is drawn. A polygon hidden at every pixel is left out. Two
#' polygons that pass through each other, as a [superpose()]d model's strand
#' and its crystal's do, are each cut along the line they meet on, so each
#' shows on the side where it is nearer, as in a ray-traced image. An outline
#' is drawn wherever a surface turns out of sight in front of a farther one.
#' A piece whose `alpha` is below 1 hides nothing, and what is behind it
#' shows through.
#'
#' Several backbone layers are sorted with one another by depth, and so are
#' [geom_residue()]'s spheres. A layer that draws the same residues again, in
#' another color, shows over the first.
#'
#' Helices and strands are the residues' `ss` (see [structure_residues()]),
#' the file's own record of them, which [protein3d()] and [pymol_save()] draw
#' too; without the `ss` aesthetic they are read off the shape of the trace.
#' A nucleic acid draws as a thicker tube, with each base a plate on a stick, as
#' PyMOL draws it.
#'
#' @inheritParams ggplot2::geom_path
#' @param cartoon `FALSE` to draw helices and strands as tube too.
#' @param ribbon_width Width of a helix's ribbon, in angstroms.
#' @param strand_width Width of a strand's ribbon, in angstroms; its arrowhead
#'   is half as wide again. This, `ribbon_width` and `tube_radius` are by
#'   default the sizes PyMOL draws.
#' @param ribbon_thickness Thickness of a helix's or strand's ribbon, in
#'   angstroms, whose side shows where it turns edge-on; 0 for a flat ribbon.
#' @param tube_radius Radius of the tube, in angstroms, for a piece whose
#'   `linewidth` does not set its width in mm.
#' @param nucleic_radius Radius of a nucleic acid's tube, in angstroms; its
#'   bases' sticks are half as thick.
#' @param rungs Whether a nucleic acid draws its bases.
#' @param bases `FALSE` to draw a base as a rung from the backbone across it, as
#'   PyMOL's ladder does, in place of a plate. One whose ring lacks an atom in the
#'   file is a rung.
#' @param shade How far the cartoon is lit as PyMOL lights it, 0 to 1: a
#'   surface turned from the light darkens and one turned to it catches a
#'   highlight; 0 for flat color.
#' @param smooth Pieces each residue's stretch is drawn in.
#' @param outline Color of the outline; `NA` for none.
#' @param outline_width Width of the outline, in mm; on a page small enough
#'   that the tube is thinner than 2.5 times this, two fifths of the tube's
#'   width.
#' @param crease_width Width of the line along the edge where a strand's
#'   face meets its side, in mm; 0 for none.
#' @param fog How far the back of the structure fades toward `background`,
#'   0 to 1. The front 45% of its depth keeps its color, as under PyMOL's
#'   fog.
#' @param background The color fog fades toward; by default the theme's, its
#'   panel's or else its plot's, and white where neither has one, as under
#'   [ggplot2::theme_void()].
#' @param taper How much thinner the tube's back is than its front, 0 to 1.
#' @param sampling Width, in mm, of the pixels of the image that decides
#'   which polygons show, and 0.08 angstroms at most, so that a small panel's
#'   outlines are resolved. A smaller width resolves finer overlaps and takes
#'   longer.
#' @section Aesthetics: `x`, `y`, `depth`, `chain`, `seq` and `ss`, which
#'   [ggprotein()] maps, and `colour`, `alpha`, and `linewidth`, the tube's
#'   width in mm, in place of `tube_radius`.
#' @export
geom_backbone <- function(mapping = NULL, data = NULL, ..., cartoon = TRUE,
                          ribbon_width = 2.7, strand_width = 2,
                          ribbon_thickness = 0.5, tube_radius = 0.2,
                          nucleic_radius = 0.5, rungs = TRUE, bases = TRUE, shade = 0.5, smooth = 10,
                          outline = "grey15", outline_width = 0.2, crease_width = 0.1,
                          fog = 0.55, background = NULL, taper = 0, sampling = 0.1,
                          na.rm = FALSE, inherit.aes = TRUE) {
  smooth <- max(1, round(smooth))
  ggplot2::layer(
    stat = StatBackbone, geom = GeomBackbone, data = data, mapping = mapping,
    position = "identity", show.legend = NA, inherit.aes = inherit.aes,
    params = list(
      cartoon = cartoon, ribbon_width = ribbon_width, strand_width = strand_width,
      ribbon_thickness = ribbon_thickness, tube_radius = tube_radius,
      nucleic_radius = nucleic_radius, rungs = rungs, bases = bases,
      shade = shade, smooth = smooth, outline = outline %||% NA, outline_width = outline_width,
      crease_width = crease_width, fog = fog, background = background, taper = taper,
      sampling = sampling, na.rm = na.rm, ...
    )
  )
}

# The arguments of geom_backbone() its drawing takes, and their defaults
LOOK <- c("ribbon_width", "strand_width", "ribbon_thickness", "tube_radius", "nucleic_radius", "shade", "smooth",
  "outline", "outline_width", "crease_width", "fog", "background", "taper", "sampling")
cartoon_look <- function(...) {
  utils::modifyList(as.list(formals(geom_backbone))[LOOK], list(...))
}

# A chain breaks where its numbering skips a residue, which a missing
# residue of an mmCIF file always does, or where the next residue is farther
# than a nucleotide's step, the longer of a polymer's two, from the last
MAX_STEP <- 8.5

# The curve through a run's points, `k` pieces to each step, as Mol* splines
# its trace: a Hermite curve whose tangent at each point is `tension` times
# the step between its two neighbours. A tension of 0.5 is Catmull-Rom's.
# `owner` is the point each piece is nearer, whose residue it is drawn as.
trace_spline <- function(p, k, tension = 0.5) {
  n <- nrow(p)
  if (n < 2) return(list(points = p, owner = 1L))
  m <- (p[c(2:n, n), , drop = FALSE] - p[c(1, 1:(n - 1)), , drop = FALSE]) * rep_len(tension, n)
  i <- rep(seq_len(n - 1), each = k)
  u <- rep((seq_len(k) - 1) / k, n - 1)
  u2 <- u * u
  u3 <- u2 * u
  pts <- p[i, , drop = FALSE] * (2 * u3 - 3 * u2 + 1) + m[i, , drop = FALSE] * (u3 - 2 * u2 + u) +
    p[i + 1, , drop = FALSE] * (3 * u2 - 2 * u3) + m[i + 1, , drop = FALSE] * (u3 - u2)
  list(points = rbind(pts, p[n, ]), owner = c(ifelse(u < 0.5, i, i + 1L), n))
}

# A nucleotide's rung, as PyMOL's ladder draws it: from the backbone at its
# C4' out to the base's N1 (purine) or N3 (pyrimidine), which meets its
# partner's across a base pair; half as thick as the tube, and in three
# pieces, short enough to sort among the tube's
RUNG_PIECES <- 3
rung_pieces <- function(data, xyz, guide, use) {
  i <- which(use & is.finite(rowSums(guide)))
  if (!length(i)) return(NULL)
  keep <- setdiff(names(data), c("x", "y", "depth"))
  k <- rep(i, each = RUNG_PIECES)
  u <- rep(seq_len(RUNG_PIECES) - 1, length(i)) / RUNG_PIECES
  reach <- guide[k, , drop = FALSE] - xyz[k, , drop = FALSE]
  out <- data[k, keep, drop = FALSE]
  out[c("x", "y", "depth", "xend", "yend", "depthend")] <-
    cbind(xyz[k, , drop = FALSE] + reach * u, xyz[k, , drop = FALSE] + reach * (u + 1 / RUNG_PIECES))
  out[c("tx", "ty", "tz", "txend", "tyend", "tzend")] <- cbind(unit3(reach), unit3(reach))
  out[c("sx", "sy", "sz", "sxend", "syend", "szend", "ix", "iy", "iz")] <- NA_real_
  out$wa <- out$wb <- 0
  out$kind <- "C"
  # each rung a run of its own
  out$piece <- rep((seq_along(i) - 1) * 1000, each = RUNG_PIECES) + seq_len(RUNG_PIECES)
  out$rung <- TRUE
  out$ring <- vector("list", nrow(out))
  out
}

# A nucleotide's base as PyMOL draws it: a stick from the backbone at its C4' by
# the sugar's C1' to the base, and the base's rings a plate, a piece of `kind` "B"
# whose `ring` holds its corners
plate_pieces <- function(data, xyz, ring, use) {
  i <- which(use & lengths(ring) > 0)
  if (!length(i)) return(NULL)
  keep <- setdiff(names(data), c("x", "y", "depth", "ring"))
  corners <- lapply(ring[i], function(r) r[-nrow(r), , drop = FALSE])
  sugar <- do.call(rbind, lapply(ring[i], function(r) r[nrow(r), ]))
  # the base's atom the sugar holds, N9 or N1, or a pseudouridine's C5
  held <- do.call(rbind, Map(function(r, k) r[which.min(colSums((t(r) - sugar[k, ])^2)), ], corners, seq_along(i)))
  middle <- do.call(rbind, lapply(corners, colMeans))
  backbone <- xyz[i, , drop = FALSE]
  # the stick bends at the sugar, where its two halves meet square to one line
  bend <- unit3(unit3(sugar - backbone) + unit3(held - sugar))
  piece <- function(a, b, kind, at, from = unit3(b - a), to = unit3(b - a)) {
    out <- data[i, keep, drop = FALSE]
    out[c("x", "y", "depth", "xend", "yend", "depthend")] <- cbind(a, b)
    out[c("tx", "ty", "tz", "txend", "tyend", "tzend")] <- cbind(from, to)
    out[c("sx", "sy", "sz", "sxend", "syend", "szend", "ix", "iy", "iz")] <- NA_real_
    out$wa <- out$wb <- 0
    out$kind <- kind
    out$piece <- (seq_along(i) - 1) * 1000 + at
    out$rung <- TRUE
    out$ring <- if (kind == "B") corners else vector("list", length(i))
    out
  }
  rbind(piece(backbone, sugar, "C", 1, to = bend), piece(sugar, held, "C", 2, from = bend), piece(middle, middle, "B", 500))
}

backbone_runs <- function(data) {
  data <- data[order(data$chain, data$seq), ]
  step <- c(Inf, sqrt(diff(data$x)^2 + diff(data$y)^2 + diff(data$z3)^2))
  gap <- c(TRUE, diff(data$seq) != 1 | data$chain[-1] != data$chain[-nrow(data)])
  data$run <- cumsum(gap | step > MAX_STEP)
  data
}

#' @rdname geom_backbone
#' @format NULL
#' @usage NULL
#' @export
StatBackbone <- ggplot2::ggproto("StatBackbone", ggplot2::Stat,
  # seq is NA on a ligand, which the stat leaves out without a warning
  required_aes = c("x", "y", "depth", "chain"),
  optional_aes = c("seq", "ss", "guide_x", "guide_y", "guide_depth", "nucleotide", "page_x", "page_y", "ring"),
  dropped_aes = c("chain", "seq", "ss", "guide_x", "guide_y", "guide_depth", "nucleotide", "page_x", "page_y",
    "ring"),
  compute_panel = function(data, scales, smooth = 10, cartoon = TRUE, ribbon_width = 2.7,
                           strand_width = 2, rungs = TRUE, bases = TRUE) {
    if (is.null(data$seq)) stop("geom_backbone() needs the seq aesthetic, which ggprotein() maps", call. = FALSE)
    data <- data[!is.na(data$seq), , drop = FALSE]
    if (!nrow(data)) return(data.frame())
    data$z3 <- data$depth
    data <- backbone_runs(data)
    # a reversed scale has turned the residues over, and not the atoms that go
    # with them
    over <- function(at, page) !is.null(page) && isTRUE(all.equal(at, -page))
    turned <- c(x = over(data$x, data$page_x), y = over(data$y, data$page_y))
    for (axis in names(turned)[turned]) {
      along <- paste0("guide_", axis)
      if (!is.null(data[[along]])) data[[along]] <- -data[[along]]
      column <- match(axis, c("x", "y"))
      if (!is.null(data$ring)) data$ring <- lapply(data$ring, function(r) {
        if (!is.null(r)) r[, column] <- -r[, column]
        r
      })
    }
    ring <- if (is.null(data$ring) || !bases) vector("list", nrow(data)) else data$ring
    data$ring <- data$page_x <- data$page_y <- NULL
    xyz <- as.matrix(data[, c("x", "y", "depth")])
    guide <- if (!is.null(data$guide_x)) as.matrix(data[, c("guide_x", "guide_y", "guide_depth")])
    nucleotide <- if (is.null(data$nucleotide)) rep(FALSE, nrow(data)) else data$nucleotide %in% TRUE
    ss <- if (!cartoon) {
      rep("C", nrow(data))
    } else if (is.null(data$ss)) {
      trace_ss(xyz, data$run)
    } else {
      ifelse(data$ss %in% c("H", "E"), data$ss, "C")
    }
    pieces <- lapply(split(seq_len(nrow(data)), data$run), function(i) {
      if (length(i) < 2) return(NULL)
      out <- run_pieces(data[i, , drop = FALSE], xyz[i, , drop = FALSE], ss[i], smooth,
        guide = if (!is.null(guide)) guide[i, , drop = FALSE])
      out$rung <- FALSE
      out$ring <- vector("list", nrow(out))
      out
    })
    if (rungs && !is.null(guide)) {
      base <- nucleotide & ss == "C"
      pieces <- c(pieces, list(
        plate_pieces(data, xyz, ring, base), rung_pieces(data, xyz, guide, base & !lengths(ring))
      ))
    }
    # numbered along each run, with a gap between runs no join spans
    start <- 0
    for (k in seq_along(pieces)) {
      if (is.null(pieces[[k]])) next
      pieces[[k]]$piece <- pieces[[k]]$piece + start
      start <- max(pieces[[k]]$piece) + 1000
    }
    out <- do.call(rbind, pieces)
    if (is.null(out)) return(data.frame())
    # each piece is cued by its own depth, and by its two ends', on the line
    # the residues' cues lie on
    if (is.null(out$cue)) out$cue <- 1
    out$cuea <- out$cueb <- out$cue
    if (!is.null(data$cue) && diff(range(data$depth)) > 0) {
      cue_at <- depth_cue_line(data$depth, data$cue)
      out$cue <- cue_at((out$depth + out$depthend) / 2)
      out$cuea <- cue_at(out$depth)
      out$cueb <- cue_at(out$depthend)
    }
    # as far as a piece reaches on the page, for the panel to make room: a
    # ribbon's half-width either side of its curve
    reach <- pmax(out$wa, out$wb) * ifelse(out$kind == "E", strand_width, ribbon_width) / 2
    out$xmin <- pmin(out$x, out$xend) - reach
    out$xmax <- pmax(out$x, out$xend) + reach
    out$ymin <- pmin(out$y, out$yend) - reach
    out$ymax <- pmax(out$y, out$yend) + reach
    for (i in which(out$kind == "B")) {
      out[i, c("xmin", "ymin")] <- apply(out$ring[[i]][, 1:2], 2, min)
      out[i, c("xmax", "ymax")] <- apply(out$ring[[i]][, 1:2], 2, max)
    }
    # which tube is a nucleic acid's, for its radius
    out$nucleic <- if (is.null(out$nucleotide)) FALSE else out$nucleotide %in% TRUE
    out$z3 <- NULL
    out$run <- NULL
    out
  }
)

# The depth cue of any point of a plot's structures, by its depth, from their
# residues'
depth_cue_line <- function(depth, cue) {
  lo <- which.min(depth)
  hi <- which.max(depth)
  slope <- (cue[hi] - cue[lo]) / max(depth[hi] - depth[lo], 1e-9)
  function(at) pmin(pmax(cue[lo] + (at - depth[lo]) * slope, 0), 1)
}

# How far a piece fades into the background at depth cue `d`, 0 at the back
# to 1 at the front: not at all through the front 45% of the structure's
# depth, PyMOL's fog_start, then evenly to `fog` at the back
FOG_START <- 0.45
fog_at <- function(d, fog) fog * pmax(1 - d - FOG_START, 0) / (1 - FOG_START)

mix_colour <- function(col, toward, amount) {
  a <- grDevices::col2rgb(col, alpha = TRUE)
  b <- grDevices::col2rgb(toward)
  amount <- rep_len(pmin(pmax(amount, 0), 1), ncol(a))
  m <- a[1:3, , drop = FALSE] * rep(1 - amount, each = 3) + b[, rep(1, ncol(a))] * rep(amount, each = 3)
  grDevices::rgb(m[1, ], m[2, ], m[3, ], a[4, ], maxColorValue = 255)
}

# The tube's width in a legend key, mm, where no linewidth sets it, and a
# stick's
KEY_LINEWIDTH <- 1.6
STICK_KEY_LINEWIDTH <- 1.2

# A panel's cartoons, or a layer's sticks, and `spheres` with them. Their
# polygons are built when the plot is drawn, because an outline's width and the
# pixels that decide what shows are in mm of the page. Until then the grob holds
# the pieces, in angstroms, and where the panel puts an angstrom: its place for
# the origin and for an angstrom along x and along y, which a flipped coord puts
# up the page and across it.
scene_grob <- function(cartoons, panel_params, coord, spheres = NULL) {
  at <- coord$transform(data.frame(x = c(0, 1, 0), y = c(0, 0, 1)), panel_params)
  grid::gTree(
    cartoons = cartoons, spheres = spheres, origin = c(at$x[1], at$y[1]),
    along_x = c(at$x[2] - at$x[1], at$y[2] - at$y[1]),
    along_y = c(at$x[3] - at$x[1], at$y[3] - at$y[1]),
    cl = "backbone_cartoon"
  )
}

#' @rdname geom_backbone
#' @format NULL
#' @usage NULL
#' @export
GeomBackbone <- ggplot2::ggproto("GeomBackbone", ggplot2::Geom,
  required_aes = c("x", "y", "xend", "yend"),
  default_aes = ggplot2::aes(colour = "#7a8ba3", linewidth = NA, alpha = NA, depth = 0, cue = 1),
  draw_key = function(data, params, size) {
    width <- data$linewidth %||% NA
    lwd <- (if (is.na(width)) KEY_LINEWIDTH else width) * ggplot2::.pt
    # a layer with no data has no params
    look <- do.call(cartoon_look, as.list(params[intersect(names(params), LOOK)]))
    edge <- look$outline
    y <- grid::unit(0.5, "npc")
    x0 <- grid::unit(0.15, "npc")
    x1 <- grid::unit(0.85, "npc")
    # one grob, as ggplot2 before 4.0 needs a key to be
    grid::grobTree(
      if (!is.na(edge)) grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = edge, lwd = lwd + look$outline_width * 2 * ggplot2::.pt, lineend = "round")),
      grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = ggplot2::alpha(data$colour, data$alpha), lwd = lwd, lineend = "round"))
    )
  },
  parameters = function(self, extra = FALSE) c(LOOK, if (extra) "na.rm"),
  draw_layer = function(self, data, params, layout, coord) {
    share_scene(layout)
    ggplot2::ggproto_parent(ggplot2::Geom, self)$draw_layer(data, params, layout, coord)
  },
  draw_panel = function(data, panel_params, coord, ...) {
    if (!nrow(data)) return(grid::nullGrob())
    scene_grob(list(list(pieces = data, look = cartoon_look(...))), panel_params, coord)
  }
)

#' @exportS3Method grid::makeContent
makeContent.backbone_cartoon <- function(x) {
  page <- scene_page(x)
  if (is.null(page)) return(grid::setChildren(x, grid::gList()))
  mm <- page$mm
  p <- scene_polygons(x$cartoons, mm, x$spheres)
  if (!length(p$len)) return(grid::setChildren(x, grid::gList()))
  page_x <- page$x
  page_y <- page$y
  # a grob to each stretch of polygons, and those of each of spheres, in the
  # order they are painted
  stretch <- rle(!is.na(p$sphere))
  cut <- if (NROW(x$spheres)) cut_spheres(x$spheres, mm)
  last <- cumsum(stretch$lengths)
  start <- polygon_starts(p$len)
  grobs <- Map(function(from, to, ball) {
    if (ball) return(sphere_grobs(x$spheres, p$sphere[from:to], cut, page_x, page_y))
    v <- start[from]:(start[to] + p$len[to] - 1L)
    list(grid::polygonGrob(page_x(p$x[v], p$y[v]), page_y(p$x[v], p$y[v]), id.lengths = p$len[from:to],
      gp = grid::gpar(fill = p$fill[from:to], col = p$stroke[from:to], lwd = 0.5, linejoin = "round")))
  }, last - stretch$lengths + 1L, last, stretch$values)
  grid::setChildren(x, do.call(grid::gList, unlist(unname(grobs), recursive = FALSE)))
}

# geom_residue()'s spheres where no cartoon takes them into its scene, the
# farther painted first
#' @exportS3Method grid::makeContent
makeContent.residue_spheres <- function(x) {
  page <- scene_page(x)
  if (is.null(page)) return(grid::setChildren(x, grid::gList()))
  s <- x$spheres
  grobs <- sphere_grobs(s, order(s$depth), cut_spheres(s, page$mm), page$x, page$y)
  grid::setChildren(x, do.call(grid::gList, grobs))
}

# Where the page a scene_grob() is drawn on puts a point of its own, in
# angstroms, and `mm`, how large it draws an angstrom: the root of the area a
# square one covers. NULL for a page of no size
scene_page <- function(x) {
  panel <- c(
    grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE),
    grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  )
  ex <- x$along_x * panel
  ey <- x$along_y * panel
  mm <- sqrt(abs(ex[1] * ey[2] - ex[2] * ey[1]))
  if (!is.finite(mm) || mm <= 0) return(NULL)
  list(
    mm = mm,
    x = function(px, py) grid::unit(x$origin[1] + x$along_x[1] * px + x$along_y[1] * py, "npc"),
    y = function(px, py) grid::unit(x$origin[2] + x$along_x[2] * px + x$along_y[2] * py, "npc")
  )
}

# The widest an outline is drawn, as a share of the tube's width
OUTLINE_SHARE <- 0.4

# The image that decides which polygons show samples them at this many
# pixels at most: past that its pixels are wider than `sampling`
MAX_SAMPLES <- 4e6
# and pixels this many angstroms wide at most, whatever the page: a polygon
# that holds no pixel's centre takes a whole pixel, where it can hide its
# neighbours, and in a small panel's wider pixels that broke outlines up
MAX_PIXEL <- 0.08

#' The polygons a cartoon is painted as
#'
#' @param d The pieces `StatBackbone` makes.
#' @param mm Millimetres an angstrom is drawn as.
#' @param ... `LOOK`'s arguments, geom_backbone()'s defaults for the rest.
#' @return `len`, `x`, `y` of the polygons, in angstroms and in the order to
#'   paint them, and each one's `fill` and `stroke`.
#' @noRd
cartoon_polygons <- function(d, mm, ...) {
  scene_polygons(list(list(pieces = d, look = cartoon_look(...))), mm)
}

# How far each backbone layer is drawn in front of the one before, in
# angstroms: a layer that draws some residues again, in another color, lies on
# the first one's surface and shows over it, and one that draws other residues
# is sorted with them by depth
LAYER_ABOVE <- 0.5

#' The polygons a panel's cartoons and spheres are painted as
#'
#' @param cartoons A list of backbone layers, each its `pieces` and its `look`.
#' @param mm Millimetres an angstrom is drawn as.
#' @param spheres A data frame of spheres: `x`, `y` and `depth` in angstroms,
#'   the radius `r` in mm, and whether each is `opaque`.
#' @return As `cartoon_polygons()`, and `sphere`: the row of `spheres` to paint
#'   in a polygon's place, NA for a polygon.
#' @noRd
scene_polygons <- function(cartoons, mm, spheres = NULL) {
  p <- panel_scene(cartoons, mm, spheres)
  if (is.null(p)) {
    return(list(len = integer(), x = numeric(), y = numeric(), fill = character(), stroke = character(),
      sphere = integer()))
  }
  if (NROW(spheres)) p <- cut_at_spheres(p)
  own <- c("fill", "stroke", "sphere", "first", "then")
  # the image's pixels, in angstroms, wider for a scene of more than
  # MAX_SAMPLES
  pixel <- min(vapply(cartoons, function(l) l$look$sampling, 0) / mm, MAX_PIXEL)
  area <- sum(abs(polygon_area(p$len, p$x, p$y)))
  h <- max(pixel, sqrt(area / MAX_SAMPLES))
  shown <- visible_order(p[setdiff(names(p), own)], h, p$first, p$then,
    reach = 3 * max(vapply(cartoons, function(l) l$look$smooth, 0)))
  for (f in c("fill", "stroke", "sphere")) shown[[f]] <- p[[f]][shown$from]
  shown
}

# The cartoons and spheres of scene_polygons() as one scene, none of it cut or
# sorted, NULL where they draw nothing: the polygons and surfaces of each
# numbered after the last one's
panel_scene <- function(cartoons, mm, spheres = NULL) {
  # sticks and spheres lie on the last backbone
  backbone <- !vapply(cartoons, function(l) isTRUE(l$stick), NA)
  last <- max(sum(backbone) - 1, 0) * LAYER_ABOVE
  above <- ifelse(backbone, (cumsum(backbone) - 1) * LAYER_ABOVE, last)
  parts <- lapply(seq_along(cartoons), function(k) {
    cartoon_surfaces(cartoons[[k]]$pieces, mm, cartoons[[k]]$look, above[k])
  })
  if (NROW(spheres)) {
    parts <- c(parts, list(sphere_surfaces(spheres, mm, last)))
  }
  parts <- parts[lengths(lapply(parts, `[[`, "len")) > 0]
  if (!length(parts)) return(NULL)
  count <- cumsum(c(0, vapply(parts, function(p) length(p$len), 0L)))
  surfaces <- cumsum(c(0, vapply(parts, function(p) max(p$surface), 0)))
  for (k in seq_along(parts)) {
    parts[[k]]$surface <- parts[[k]]$surface + surfaces[k]
    parts[[k]]$first <- parts[[k]]$first + count[k]
    parts[[k]]$then <- parts[[k]]$then + count[k]
  }
  lapply(stats::setNames(nm = names(parts[[1]])), function(f) unlist(lapply(parts, `[[`, f), use.names = FALSE))
}

# One backbone layer's polygons as visible_order() takes them, `above` nearer
# the viewer, each with the `fill` and `stroke` it is painted in
cartoon_surfaces <- function(d, mm, look, above = 0) {
  shade <- look$shade
  outline <- look$outline
  pixel <- min(look$sampling / mm, MAX_PIXEL)
  d <- d[order(d$piece), , drop = FALSE]
  # a tube as wide as its linewidth says, in mm, or as its radius does, in
  # angstroms; thinner toward the back, and a rung half as thick
  radius <- function(cue) {
    ifelse(is.na(d$linewidth), ifelse(d$nucleic %||% FALSE, look$nucleic_radius, look$tube_radius),
      d$linewidth / 2 / mm) *
      (1 - look$taper * (1 - cue)) * ifelse(d$rung %in% TRUE, 0.5, 1)
  }
  d$ra <- radius(d$cuea %||% d$cue)
  d$rb <- radius(d$cueb %||% d$cue)
  lines <- !is.na(outline) && look$outline_width > 0
  # a tube's strips, each wide enough for the image to tell from the next
  wide <- stats::median(2 * d$ra[d$kind == "C"], na.rm = TRUE) * mm
  strips <- if (is.finite(wide)) max(2, min(6, floor(wide / (1.5 * pixel * mm)))) else 6
  # On a small page the tube is thinner than its outline is wide, and would
  # show as a dark line with no color; the lines thin with it
  thin <- if (is.finite(wide) && wide > 0) min(1, OUTLINE_SHARE * wide / look$outline_width) else 1
  # a piece drawn with an alpha below 1 shows what is behind it
  base <- ggplot2::alpha(d$colour, d$alpha)
  opacity <- grDevices::col2rgb(base, alpha = TRUE)[4, ] / 255
  d$clear <- opacity < 1
  scene <- cartoon_scene(d, look$ribbon_width / 2, look$ribbon_thickness / 2,
    outline = if (lines) thin * look$outline_width / mm else 0,
    crease = if (lines) thin * look$crease_width / mm else 0, strips = strips,
    strand_half_width = look$strand_width / 2)
  if (!length(scene$len)) return(list(len = integer()))
  run <- cumsum(c(TRUE, diff(d$piece) != 1))
  row <- scene$row
  # PyMOL's lighting, `shade` of the way from flat colour: a face darkens
  # as it turns from the light and whitens where it reflects it to the
  # viewer, and a helix's inner face is a little darker than its outer one
  fill <- base[row]
  fill <- mix_colour(fill, "black", shade * (1 - scene$bright) + shade * 0.25 * scene$inside)
  fill <- mix_colour(fill, "white", shade * scene$spec)
  if (lines) {
    # a crease is drawn in its own face's colour, darkened toward the outline's
    fill[scene$ink == 2] <- mix_colour(fill[scene$ink == 2], outline, 0.55)
    fill[scene$ink == 1] <- ggplot2::alpha(outline, opacity[row][scene$ink == 1])
  }
  fill <- mix_colour(fill, look$background %||% PAPER, fog_at(d$cue[row], look$fog))
  c(
    list(len = scene$len, x = scene$x, y = scene$y),
    polygon_planes(scene$len, scene$x, scene$y, scene$z + above),
    list(
      surface = run[row], along = d$piece[row], opaque = opacity[row] >= 1,
      ball = rep(NA_real_, length(row)), fill = fill,
      # An opaque polygon is stroked in its own color, which closes the
      # hairline an antialiased device leaves between two polygons. On one
      # that is not opaque the stroke would show as a line twice as dark
      # along every edge.
      stroke = ifelse(opacity[row] >= 1, fill, NA_character_),
      sphere = rep(NA_integer_, length(row)), first = scene$first, then = scene$then
    )
  )
}

# geom_backbone() and geom_residue() are layers of their own, which ggplot2
# draws one over the other, and a sphere is hidden by the part of the cartoon
# in front of it. Each layer's grob holds what it draws in angstroms, and once
# every layer of a plot has drawn, a panel's cartoons and spheres are made one
# grob, in the place of its first cartoon. `layout` is ggplot2's, made anew
# each time a plot is built, and its render() is handed every layer's grobs.
share_scene <- function(layout) {
  if (isTRUE(layout$shares_scene)) return(invisible())
  layout$shares_scene <- TRUE
  render <- layout$render
  layout$render <- function(panels, data, theme, ...) {
    render(join_scenes(on_paper(panels, theme_paper(theme))), data, theme, ...)
  }
}

# What fog fades toward where no theme says
PAPER <- "white"

# The color behind a plot's panels: the theme's panel's, or its plot's under one
# that has none
theme_paper <- function(theme) {
  for (element in c("panel.background", "plot.background")) {
    fill <- ggplot2::calc_element(element, theme)$fill
    if (length(fill) && !is.na(fill) && grDevices::col2rgb(fill, alpha = TRUE)[4, ] > 0) return(fill)
  }
  PAPER
}

# The grobs of each layer with `paper` as the background of those given none
on_paper <- function(layers, paper) {
  lay <- function(cartoon) {
    cartoon$look$background <- cartoon$look$background %||% paper
    cartoon
  }
  lapply(layers, lapply, function(g) {
    if (!inherits(g, "backbone_cartoon")) return(g)
    g$cartoons <- lapply(g$cartoons, lay)
    if (!is.null(g$sticks)) g$sticks <- lay(g$sticks)
    g
  })
}

# `layers` holds a list for each layer of its grob in each panel
join_scenes <- function(layers) {
  for (panel in seq_along(layers[[1]])) {
    grobs <- lapply(layers, `[[`, panel)
    of <- function(class) which(vapply(grobs, inherits, NA, class))
    scenes <- of("backbone_cartoon")
    if (!length(scenes)) next
    sticks <- scenes[!vapply(grobs[scenes], function(g) is.null(g$sticks), NA)]
    backbones <- unlist(lapply(grobs[setdiff(scenes, sticks)], `[[`, "cartoons"), recursive = FALSE)
    for (i in sticks) {
      settled <- settle_sticks(grobs[[i]]$sticks, backbones)
      grobs[[i]]$cartoons <- list(settled$cartoon)
      grobs[[i]]["spheres"] <- list(settled$spheres)
    }
    # those drawn on top stay the grobs of their own layers
    on_top <- vapply(grobs, function(g) isTRUE(g$on_top), NA)
    grobs[sticks[on_top[sticks]]] <- last_drawn(grobs[sticks[on_top[sticks]]])
    grobs[sticks[!on_top[sticks]]] <- last_drawn(grobs[sticks[!on_top[sticks]]])
    joined <- scenes[!on_top[scenes]]
    if (length(joined)) {
      spheres <- of("residue_spheres")
      parts <- c(joined, spheres[!on_top[spheres]])
      scene <- grobs[[joined[1]]]
      scene$cartoons <- unlist(lapply(grobs[joined], `[[`, "cartoons"), recursive = FALSE)
      scene["spheres"] <- list(do.call(rbind, lapply(grobs[parts], `[[`, "spheres")))
      grobs[parts] <- list(ggplot2::zeroGrob())
      # which one before the cartoon's would be under
      under <- which(on_top & seq_along(grobs) < joined[1])
      if (length(under)) {
        scene <- grid::gTree(children = do.call(grid::gList, c(list(scene), grobs[under])))
        grobs[under] <- list(ggplot2::zeroGrob())
      }
      grobs[[joined[1]]] <- scene
    }
    for (i in seq_along(layers)) layers[[i]][[panel]] <- grobs[[i]]
  }
  layers
}

# The grobs of a panel's stick layers, each without the bonds a later one draws
# again, which would lie in the same place
last_drawn <- function(grobs) {
  later <- character()
  for (i in rev(seq_along(grobs))) {
    p <- grobs[[i]]$cartoons[[1]]$pieces
    place <- paste(p$x, p$y, p$depth, p$xend, p$yend, p$depthend)
    grobs[[i]]$cartoons[[1]]$pieces <- p[!place %in% later, , drop = FALSE]
    later <- c(later, place)
  }
  grobs
}

#' Residues drawn as spheres or sticks
#'
#' Marks residues as shaded spheres, the nearer larger, or with
#' `mark = "stick"` as sticks, a tube to each bond. `data` picks which:
#' - a data frame of residues to mark, joined to the structure's residues by
#'   whichever of `chain`, `residue` (author number) and `protein_pos` it has;
#'   without `chain`, the mapped chain. In a plot of several structures it
#'   marks the first, or the one its `structure` column names. Its other
#'   columns can map aesthetics
#' - a function or formula of the residue table, such as
#'   `~ subset(.x, plddt < 50)`
#' - `NULL`, every residue
#'
#' A sphere's color is its `fill`, as a filled point's is, so residues take a
#' scale of their own beside the backbone's `colour`.
#'
#' A sphere is centered on its residue's CA, and the cartoon hides it where
#' the cartoon is nearer the viewer, as in PyMOL and Mol*: a sphere on a helix
#' stands out of its ribbon, and one at the back of the structure is hidden by
#' what is in front of it. `on_top = TRUE` draws every sphere whole over the
#' cartoon. The marks are drawn with the plot's first `geom_backbone()`, so a
#' layer of another kind added after that, such as a `geom_point()`, lies over
#' them wherever `geom_residue()` comes in the plot.
#'
#' `mark = "stick"` draws a residue's bonds, but for those of the backbone where
#' the plot's cartoon draws the residue: a side chain then starts at its CA, as
#' PyMOL draws one. A bond between two residues of the layer, such as a
#' disulfide, is drawn too. A side chain takes its `fill`
#' throughout, and of a ligand the carbons do, its other atoms their element's
#' color: nitrogen blue, oxygen red, phosphorus orange, sulfur yellow. `size` is
#' for a residue with no bonds to draw, an ion or a glycine, which is a sphere.
#' An ion's bonds to what holds it are not drawn.
#' Bonds are read off the distances between atoms, hydrogens left out.
#' A double bond is one stick, where [pymol_save()] draws two.
#'
#' In [protein3d()] each residue becomes the sphere or stick mark it is in the
#' plot, in its color, named in the view's key by its discrete
#' fill value. In a plot of several structures, a residue of a later one,
#' such as `~ subset(.x, structure == "GDP" & !polymer)`, is marked on that
#' structure in [protein3d()] and [pymol_save()], its ligand drawn too.
#'
#' @inheritParams ggplot2::geom_point
#' @param mark `"sphere"` or `"stick"`, here and in [protein3d()] and
#'   [pymol_save()].
#' @param shine Strength of the sphere's highlight, 0 for flat discs.
#' @param stick_radius Radius of a stick, in angstroms; by default PyMOL's.
#'   [pymol_save()] draws it too, and [protein3d()] its own.
#' @param on_top `TRUE` to draw the marks over the whole cartoon, so that none
#'   is hidden. [protein3d()] and [pymol_save()] hide them all the same.
#' @export
geom_residue <- function(mapping = NULL, data = NULL, ..., mark = c("sphere", "stick"),
                         shine = 0.6, stick_radius = 0.25, on_top = FALSE, na.rm = FALSE, show.legend = NA,
                         inherit.aes = TRUE) {
  mark <- match.arg(mark)
  ggplot2::layer(
    stat = "identity", geom = GeomResidue,
    data = if (mark == "stick") with_sticks(residue_join(data)) else residue_join(data),
    mapping = with_site(mapping, sticks = mark == "stick"), position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(mark = mark, shine = shine, stick_radius = stick_radius, on_top = on_top,
      na.rm = na.rm, ...)
  )
}

with_site <- function(mapping, sticks = FALSE) {
  site <- ggplot2::aes(site = .data$.site, label_default = .data$.label,
    structure_index = .data$.structure, x = .data$.px, y = .data$.py,
    depth = .data$.depth, cue = .data$.cue)
  # and which residue it is, as ggprotein() names the cartoon's, for a table with
  # a `structure` of its own or a layer that inherits nothing
  if (sticks) {
    site <- utils::modifyList(site,
      ggplot2::aes(sticks = .data$.sticks, chain = .data$.chain, seq = .data$label_seq_id))
  }
  if (is.null(mapping)) return(site)
  utils::modifyList(site, mapping)
}

# A layer data function that gives each residue `join` keeps its sticks
with_sticks <- function(join) {
  function(d) {
    meta <- attr(d, "protein3d")
    if (is.null(meta)) {
      stop("geom_residue(mark = \"stick\") needs the data of a ggprotein() plot, which subset() and the like ",
        "do not keep whole; to mark some residues, filter in the layer: data = ~ subset(.x, ...)", call. = FALSE)
    }
    cue_at <- depth_cue_line(d$depth, d$depth_cue)
    d$.key <- stick_key(d)
    out <- join(d)
    out$.sticks <- residue_sticks(out, meta, cue_at)
    out
  }
}

# Turns a table of residues into a layer data function joining it to the
# plot's residues
residue_join <- function(data) {
  if (is.null(data)) {
    return(function(d) add_site(d))
  }
  if (is.function(data) || rlang::is_formula(data)) {
    f <- if (rlang::is_formula(data)) rlang::as_function(data) else data
    return(function(d) f(add_site(d)))
  }
  data <- as.data.frame(data)
  if ("site" %in% names(data)) {
    parts <- parse_sites(data$site)
    data$chain <- parts$chain
    data$residue <- parts$residue
    data$ins_code <- parts$ins_code
  }
  keys <- intersect(c("chain", "residue", "protein_pos"), names(data))
  if (!length(keys)) {
    stop("residue data needs a chain, residue, protein_pos or site column", call. = FALSE)
  }
  # an author number names the residue without an insertion code, 100 and
  # not 100A, unless the data says otherwise
  if ("residue" %in% keys) {
    if (!"ins_code" %in% names(data)) data$ins_code <- rep("", nrow(data))
    data$ins_code[is.na(data$ins_code)] <- ""
    keys <- c(keys, "ins_code")
  }
  function(d) {
    meta <- attr(d, "protein3d")
    # the first structure's residues, or those of the ones the table names; a
    # `structure` that names none of the plot's is a column like any other
    named <- !is.null(meta$structures) && any(data[["structure"]] %in% meta$structures)
    if (named) {
      keys <- c("structure", keys)
      data$structure <- factor(data$structure, levels = levels(d$structure))
    }
    d <- add_site(if (named) d else reference_residues(d))
    if (!"chain" %in% keys) {
      mapped <- lapply(plot_mappings(meta), `[[`, "chain")
      chain <- vapply(mapped, function(ch) ch %||% NA_character_, "")[d$.structure]
      d <- d[is.na(chain) | d$chain == chain, , drop = FALSE]
    }
    if ("protein_pos" %in% keys && !"protein_pos" %in% names(d)) {
      stop("protein_pos needs a ggprotein() of a protein mapping", call. = FALSE)
    }
    extra <- setdiff(names(data), c(keys, "site"))
    clash <- intersect(extra, names(d))
    d <- d[, setdiff(names(d), clash), drop = FALSE]
    # a row whose key is missing, such as a variant outside the CDS, names
    # no residue; merge() would match it to every residue missing that key
    rows <- data[stats::complete.cases(data[keys]), , drop = FALSE]
    # in the table's own order, which merge() does not promise, so a vector
    # given for an aesthetic, one value a row, goes to the rows it was meant for
    rows$.table_order <- seq_len(nrow(rows))
    out <- merge(rows, d, by = keys, sort = FALSE)
    out <- out[order(out$.table_order), setdiff(names(out), ".table_order"), drop = FALSE]
    if (!nrow(out)) warning("no residue of the data is in the structure", call. = FALSE)
    out
  }
}

# A residue as a site names it, A:248 or A:100A, and back
residue_site <- function(d) paste0(d$chain, ":", d$residue, d$ins_code, recycle0 = TRUE)

parse_sites <- function(site) {
  # a blank chain, which a PDB file may have, is a space
  m <- regmatches(site, regexec("^([^:@[:space:]]+| ):(-?\\d+)([A-Za-z]?)$", site))
  ok <- lengths(m) == 4 | is.na(site)
  if (!all(ok)) {
    stop("a site is chain:residue, such as A:248 or A:100A; not ", site[!ok][1], call. = FALSE)
  }
  # a missing site names no residue, as a missing residue number does
  m[is.na(site)] <- list(rep(NA_character_, 4))
  data.frame(
    chain = vapply(m, `[`, "", 2), residue = as.integer(vapply(m, `[`, "", 3)),
    ins_code = vapply(m, `[`, "", 4)
  )
}

# A residue's site as the plugin's marks name it, a ligand's included: its
# chain and author number, which picks out that one copy, which of a plot's
# structures it is of, by number, and its place on the page. They are taken
# before a table is joined on, whose own columns, such as a variant's read
# `depth`, then stand in for none of them
add_site <- function(d) {
  d$.site <- residue_site(d)
  meta <- attr(d, "protein3d")
  d$.structure <- structure_number(d, meta)
  # as ggprotein() maps `chain`
  d$.chain <- do.call(paste, unname(as.list(d[meta$chain_by %||% "chain"])))
  d$.label <- ifelse(d$polymer, paste0(d$aa, d$residue, recycle0 = TRUE), d$residue_name)
  d$.px <- d$px
  d$.py <- d$py
  d$.depth <- d$depth
  d$.cue <- d$depth_cue
  d
}

# Spheres lit as PyMOL lights one (lighting()), each painted over the last:
# discs, each smaller and nearer the point that faces the light, shaded as the
# sphere is where the disc's edge crosses the line from that point away from
# the light, then the highlight there. `shine` scales the shading and
# highlight; 0 is a flat disc.
SPHERE_RINGS <- c(0.82, 0.64, 0.46, 0.28)
# Each disc's `centre` and `size`, in the sphere's radii from its middle, and its
# `fill` for each sphere
sphere_discs <- function(fill, shine) {
  if (shine <= 0) return(list(list(centre = c(0, 0), size = 1, fill = fill)))
  # where the sphere faces the light, and the way across it from there
  toward <- LIGHT[1:2]
  peak <- toward * 0.6
  away <- -toward / sqrt(sum(toward^2))
  normal <- function(at) c(at, sqrt(max(0, 1 - sum(at^2))))
  shaded <- function(light) {
    mix_colour(mix_colour(fill, "black", shine * (1 - light$bright)), "white", shine * light$spec)
  }
  # the disc under them all is the limb, turned farthest from the light
  limb <- lighting(normal(away * 0.97))
  limb$spec <- 0
  rings <- lapply(SPHERE_RINGS, function(f) {
    # the disc's centre slides toward the peak as it shrinks, and its far
    # edge lies f of the way out along `away`
    centre <- peak * (1 - f)
    at <- centre + away * f
    list(centre = centre, size = f, fill = shaded(lighting(normal(at * min(1, 0.97 / sqrt(sum(at^2)))))))
  })
  glint <- grDevices::adjustcolor("white", min(1, shine * (0.5 + lighting(normal(peak))$spec)))
  c(
    list(list(centre = c(0, 0), size = 1, fill = shaded(limb))), rings,
    list(list(centre = peak, size = 0.16, fill = rep(glint, length(fill))))
  )
}

sphere_grob <- function(x, y, r, fill, edge, shine) {
  if (!grid::is.unit(x)) x <- grid::unit(x, "native")
  if (!grid::is.unit(y)) y <- grid::unit(y, "native")
  discs <- sphere_discs(fill, shine)
  # one grob of every sphere's discs in turn, which draws far sooner than a
  # grob to each disc
  n <- length(x)
  y <- rep(y, length.out = n)
  k <- length(discs)
  each <- rep(seq_len(n), each = k)
  size <- rep(vapply(discs, `[[`, 0, "size"), n)
  dx <- rep(vapply(discs, function(d) d$centre[1], 0), n)
  dy <- rep(vapply(discs, function(d) d$centre[2], 0), n)
  col <- rep(NA_character_, n * k)
  col[(seq_len(n) - 1) * k + 1] <- edge
  r <- rep(r, length.out = n)[each]
  grid::circleGrob(x[each] + r * dx, y[each] + r * dy, r * size, gp = grid::gpar(
    fill = as.vector(do.call(rbind, lapply(discs, `[[`, "fill"))), col = col, lwd = 0.6
  ))
}

#' @rdname geom_residue
#' @format NULL
#' @usage NULL
#' @export
GeomResidue <- ggplot2::ggproto("GeomResidue", ggplot2::Geom,
  required_aes = c("x", "y"),
  optional_aes = c("site", "label_default", "structure_index", "sticks", "chain", "seq"),
  non_missing_aes = c("size", "fill"),
  default_aes = ggplot2::aes(fill = "#d1007a", size = 3, alpha = NA, depth = 0, cue = 1),
  # as far as a residue's sticks reach on the page, for the panel to make room
  setup_data = function(data, params) {
    if (is.null(data$sticks)) return(data)
    # a reversed scale has turned the residues over and not their atoms
    data$sticks[] <- Map(function(h, x, y) {
      if (is.null(h)) return(NULL)
      at <- attr(h, "at")
      if (isTRUE(x == -at[1])) h[, c("x", "mx")] <- -h[, c("x", "mx")]
      if (isTRUE(y == -at[2])) h[, c("y", "my")] <- -h[, c("y", "my")]
      h
    }, data$sticks, data$x, data$y)
    reach <- function(f, column, at) {
      vapply(seq_along(at), function(i) f(at[i], data$sticks[[i]][, column]), 0)
    }
    data$xmin <- reach(min, "x", data$x)
    data$xmax <- reach(max, "x", data$x)
    data$ymin <- reach(min, "y", data$y)
    data$ymax <- reach(max, "y", data$y)
    data
  },
  draw_key = function(data, params, size) {
    if (identical(params$mark, "stick")) return(GeomBackbone$draw_key(
      data.frame(colour = data$fill, alpha = data$alpha, linewidth = STICK_KEY_LINEWIDTH), list(), size))
    # the radius draw_panel() gives a residue half way back, so a size key
    # reads as the panel's spheres do
    r <- grid::unit((data$size %||% 3) * 0.45, "mm")
    sphere_grob(0.5, 0.5, r, ggplot2::alpha(data$fill, data$alpha),
      mix_colour(data$fill, "black", 0.55), params$shine %||% 0.6)
  },
  draw_layer = function(self, data, params, layout, coord) {
    share_scene(layout)
    ggplot2::ggproto_parent(ggplot2::Geom, self)$draw_layer(data, params, layout, coord)
  },
  draw_panel = function(data, panel_params, coord, mark = "sphere", shine = 0.6,
                        stick_radius = STICK_RADIUS, on_top = FALSE) {
    if (!nrow(data)) return(grid::nullGrob())
    sticks <- if (mark == "stick") stick_pieces(data)
    if (is.null(sticks)) data <- data[order(data$depth), ]
    s <- data.frame(
      x = data$x, y = data$y, depth = data$depth, r = data$size * (0.75 + 0.35 * data$cue) / 2,
      fill = ggplot2::alpha(data$fill, data$alpha), edge = mix_colour(data$fill, "black", 0.55),
      opaque = is.na(data$alpha) | data$alpha >= 1, shine = rep(shine, nrow(data))
    )
    if (!is.null(sticks)) {
      # a scene of its own, until join_scenes() finds it the cartoon's
      s$residue <- if (is.null(data$chain) || is.null(data$seq)) NA else panel_residue(data)
      own <- list(pieces = sticks, marks = s, look = cartoon_look(tube_radius = stick_radius), stick = TRUE)
      alone <- settle_sticks(own)
      scene <- scene_grob(list(alone$cartoon), panel_params, coord, alone$spheres)
      scene$sticks <- own
      scene$on_top <- on_top
      return(scene)
    }
    # drawn as it is where the panel has no cartoon, and else by the
    # cartoon's grob, which takes `spheres` (join_scenes())
    scene <- scene_grob(list(), panel_params, coord, s)
    scene$on_top <- on_top
    class(scene)[class(scene) == "backbone_cartoon"] <- "residue_spheres"
    scene
  }
)

#' Residue labels
#'
#' Writes a label beside each residue, on a white ground as [protein3d()]'s
#' text marks are, with a leader line back to the residue. `data` picks
#' residues as [geom_residue()]'s does, and `label` defaults to the residue as
#' cited, such as `R248`. Its text is 11 pt, the size of the theme's legend
#' text; [pymol_save()] writes it at that size too.
#'
#' @inheritParams ggplot2::geom_label
#' @inheritParams geom_residue
#' @param nudge_x,nudge_y How far to set the label from its residue, in
#'   angstroms on the page: one number, one for each label drawn, or an
#'   aesthetic mapped from the data, which a table with rows of no residue
#'   needs. [pymol_save()] sets its labels as far off.
#' @param leader Draw a line from the residue to its label.
#' @export
geom_residue_label <- function(mapping = NULL, data = NULL, ..., nudge_x = 0,
                               nudge_y = 3, leader = TRUE, na.rm = FALSE,
                               show.legend = FALSE, inherit.aes = TRUE) {
  # a value given for an aesthetic stands over its mapping, the plot's or the
  # layer's, so only what the caller gives is passed on; the defaults are the
  # geom's own
  nudge <- list(nudge_x = nudge_x, nudge_y = nudge_y)[c(!missing(nudge_x), !missing(nudge_y))]
  ggplot2::layer(
    stat = "identity", geom = GeomResidueLabel, data = residue_join(data),
    mapping = with_site(mapping), position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = c(nudge, list(leader = leader, na.rm = na.rm, ...))
  )
}

# the label text's size, mm: 11 pt, theme_grey()'s legend text
LABEL_SIZE <- 11 / ggplot2::.pt

#' @rdname geom_residue_label
#' @format NULL
#' @usage NULL
#' @export
GeomResidueLabel <- ggplot2::ggproto("GeomResidueLabel", ggplot2::GeomLabel,
  required_aes = c("x", "y"),
  optional_aes = c("site", "label_default", "structure_index", "depth", "cue"),
  # a label with no place to go is left out, with ggplot2's warning
  non_missing_aes = c(ggplot2::GeomLabel$non_missing_aes, "nudge_x", "nudge_y"),
  default_aes = utils::modifyList(
    ggplot2::GeomLabel$default_aes,
    ggplot2::aes(fill = "white", colour = "grey10", size = LABEL_SIZE, label = NA, alpha = NA,
      nudge_x = 0, nudge_y = 3)
  ),
  # draw_panel() hands the rest to GeomLabel's, so names its own on top
  parameters = function(self, extra = FALSE) {
    c(ggplot2::GeomLabel$parameters(extra), "leader")
  },
  draw_panel = function(self, data, panel_params, coord, leader = TRUE, ...) {
    if (!"label" %in% names(data) || all(is.na(data$label))) {
      data$label <- data$label_default
    } else {
      data$label[is.na(data$label)] <- data$label_default[is.na(data$label)]
    }
    at <- data
    data$x <- data$x + data$nudge_x
    data$y <- data$y + data$nudge_y
    label <- ggplot2::ggproto_parent(ggplot2::GeomLabel, self)$draw_panel(data, panel_params, coord, ...)
    off <- which(data$nudge_x != 0 | data$nudge_y != 0)
    if (!leader || !length(off)) return(label)
    # from just off the residue's sphere to the label's middle, under the
    # label's ground
    from <- coord$transform(at[off, ], panel_params)
    to <- coord$transform(data[off, ], panel_params)
    gap <- grid::unit(GeomResidue$default_aes$size * 0.6, "mm")
    # the page's angle, which the panel's own coordinates have only where it
    # is square; a flipped coord puts x up the page
    axes <- coord$transform(data.frame(x = c(0, 1, 0), y = c(0, 0, 1)), panel_params)
    across <- sign(axes$x[2:3] - axes$x[1])
    up <- sign(axes$y[2:3] - axes$y[1])
    nudge <- rbind(data$nudge_x[off], data$nudge_y[off])
    angle <- atan2(drop(up %*% nudge), drop(across %*% nudge))
    line <- grid::segmentsGrob(
      grid::unit(from$x, "native") + gap * cos(angle), grid::unit(from$y, "native") + gap * sin(angle),
      grid::unit(to$x, "native"), grid::unit(to$y, "native"),
      gp = grid::gpar(col = grDevices::adjustcolor(data$colour[off], 0.7), lwd = 0.8)
    )
    grid::grobTree(line, label)
  }
)

#' Distances between residues
#'
#' Draws a dashed line between two sites of the structure, labelled with
#' their distance in angstroms between the residues' points (CA atoms). In
#' [protein3d()] each becomes a distance measurement, which Mol* labels with
#' the distance between the residues' nearest atoms.
#'
#' @param a,b Sites, as `"A:248"` (chain and author residue number), one or
#'   several each, paired in order.
#' @param colour,linewidth,linetype The line's look.
#' @param label Whether to write the distance.
#' @param size Label text size.
#' @return A list of layers to add to a plot.
#' @export
geom_distance <- function(a, b, colour = "grey20", linewidth = 0.5,
                          linetype = "22", label = TRUE, size = 3) {
  if (length(a) != length(b)) {
    stop("geom_distance() pairs sites in order, and has ", length(a), " of `a` and ", length(b), " of `b`",
      call. = FALSE)
  }
  ends <- function(d) {
    d <- reference_residues(d)
    sites <- residue_site(d)
    ia <- match(residue_site(parse_sites(a)), sites)
    ib <- match(residue_site(parse_sites(b)), sites)
    if (anyNA(c(ia, ib))) {
      stop("a distance names a site the structure lacks: ",
        paste(c(a[is.na(ia)], b[is.na(ib)]), collapse = ", "), call. = FALSE)
    }
    dist <- sqrt((d$x[ia] - d$x[ib])^2 + (d$y[ia] - d$y[ib])^2 + (d$z[ia] - d$z[ib])^2)
    data.frame(
      px = d$px[ia], py = d$py[ia], pxend = d$px[ib], pyend = d$py[ib],
      site = paste(a, b, sep = "|"),
      label = sprintf("%.1f \u00c5", dist)
    )
  }
  layers <- list(ggplot2::layer(
    stat = "identity", geom = GeomDistance, data = ends,
    mapping = ggplot2::aes(x = .data$px, y = .data$py, xend = .data$pxend, yend = .data$pyend, site = .data$site),
    position = "identity", show.legend = FALSE, inherit.aes = FALSE,
    params = list(colour = colour, linewidth = linewidth, linetype = linetype, label = label)
  ))
  if (label) {
    layers[[2]] <- ggplot2::layer(
      stat = "identity", geom = ggplot2::GeomText,
      data = function(d) {
        e <- ends(d)
        transform(e, mx = (e$px + e$pxend) / 2, my = (e$py + e$pyend) / 2)
      },
      mapping = ggplot2::aes(x = .data$mx, y = .data$my, label = .data$label),
      position = "identity", show.legend = FALSE, inherit.aes = FALSE,
      params = list(colour = colour, size = size, vjust = -0.4)
    )
  }
  layers
}

#' @rdname geom_distance
#' @format NULL
#' @usage NULL
#' @export
GeomDistance <- ggplot2::ggproto("GeomDistance", ggplot2::GeomSegment,
  optional_aes = "site",
  # `label` is the layer's, for pymol_save(): the label is a layer of its own
  parameters = function(self, extra = FALSE) c(ggplot2::GeomSegment$parameters(extra), "label"),
  draw_panel = function(self, data, panel_params, coord, ..., label = TRUE) {
    ggplot2::ggproto_parent(ggplot2::GeomSegment, self)$draw_panel(data, panel_params, coord, ...)
  }
)
