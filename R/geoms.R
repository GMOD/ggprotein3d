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
#' Helices and strands are the residues' `ss` (see [structure_residues()]),
#' the file's own record of them, which [protein3d()] and [pymol_save()] draw
#' too; without the `ss` aesthetic they are read off the shape of the trace.
#' A nucleic acid draws as a tube, with a rung across each base.
#'
#' @inheritParams ggplot2::geom_path
#' @param cartoon `FALSE` to draw helices and strands as tube too.
#' @param ribbon_width Width of a helix's or strand's ribbon, in angstroms;
#'   a strand's arrowhead is half as wide again.
#' @param ribbon_thickness Thickness of a helix's or strand's ribbon, in
#'   angstroms, whose side shows where it turns edge-on; 0 for a flat ribbon.
#' @param tube_radius Radius of the tube, in angstroms, for a piece whose
#'   `linewidth` does not set its width in mm.
#' @param rungs Whether a nucleic acid draws a rung from its backbone across
#'   each base, as PyMOL's ladder does.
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
#' @param background The color fog fades toward.
#' @param taper How much thinner the tube's back is than its front, 0 to 1.
#' @param sampling Width, in mm, of the pixels of the image that decides
#'   which polygons show. A smaller width resolves finer overlaps and takes
#'   longer.
#' @section Aesthetics: `x`, `y`, `depth`, `chain`, `seq` and `ss`, which
#'   [ggprotein()] maps, and `colour`, `alpha`, and `linewidth`, the tube's
#'   width in mm, in place of `tube_radius`.
#' @export
geom_backbone <- function(mapping = NULL, data = NULL, ..., cartoon = TRUE,
                          ribbon_width = 2.8, ribbon_thickness = 0.5, tube_radius = 0.3,
                          rungs = TRUE, shade = 0.5, smooth = 10,
                          outline = "grey15", outline_width = 0.2, crease_width = 0.1,
                          fog = 0.55, background = "white", taper = 0, sampling = 0.1,
                          na.rm = FALSE, inherit.aes = TRUE) {
  ggplot2::layer(
    stat = StatBackbone, geom = GeomBackbone, data = data, mapping = mapping,
    position = "identity", show.legend = NA, inherit.aes = inherit.aes,
    params = list(
      cartoon = cartoon, ribbon_width = ribbon_width,
      ribbon_thickness = ribbon_thickness, tube_radius = tube_radius, rungs = rungs,
      shade = shade, smooth = smooth, outline = outline, outline_width = outline_width,
      crease_width = crease_width, fog = fog, background = background, taper = taper,
      sampling = sampling, na.rm = na.rm, ...
    )
  )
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
  out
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
  optional_aes = c("seq", "ss", "guide_x", "guide_y", "guide_depth", "nucleotide"),
  dropped_aes = c("chain", "seq", "ss", "guide_x", "guide_y", "guide_depth", "nucleotide"),
  compute_panel = function(data, scales, smooth = 10, cartoon = TRUE, ribbon_width = 2.8,
                           rungs = TRUE) {
    if (is.null(data$seq)) stop("geom_backbone() needs the seq aesthetic, which ggprotein() maps", call. = FALSE)
    data <- data[!is.na(data$seq), , drop = FALSE]
    if (!nrow(data)) return(data.frame())
    data$z3 <- data$depth
    data <- backbone_runs(data)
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
      out
    })
    if (rungs && !is.null(guide)) {
      pieces <- c(pieces, list(rung_pieces(data, xyz, guide, nucleotide & ss == "C")))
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
      lo <- which.min(data$depth)
      hi <- which.max(data$depth)
      slope <- (data$cue[hi] - data$cue[lo]) / (data$depth[hi] - data$depth[lo])
      cue_at <- function(depth) pmin(pmax(data$cue[lo] + (depth - data$depth[lo]) * slope, 0), 1)
      out$cue <- cue_at((out$depth + out$depthend) / 2)
      out$cuea <- cue_at(out$depth)
      out$cueb <- cue_at(out$depthend)
    }
    # as far as a piece reaches on the page, for the panel to make room: a
    # ribbon's half-width either side of its curve
    reach <- pmax(out$wa, out$wb) * ribbon_width / 2
    out$xmin <- pmin(out$x, out$xend) - reach
    out$xmax <- pmax(out$x, out$xend) + reach
    out$ymin <- pmin(out$y, out$yend) - reach
    out$ymax <- pmax(out$y, out$yend) + reach
    out$z3 <- NULL
    out$run <- NULL
    out
  }
)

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

# The tube's width in a legend key, mm, where no linewidth sets it
KEY_LINEWIDTH <- 1.6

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
    edge <- params$outline %||% "grey15"
    y <- grid::unit(0.5, "npc")
    x0 <- grid::unit(0.15, "npc")
    x1 <- grid::unit(0.85, "npc")
    grid::gList(
      if (!is.na(edge)) grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = edge, lwd = lwd + (params$outline_width %||% 0.2) * 2 * ggplot2::.pt, lineend = "round")),
      grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = ggplot2::alpha(data$colour, data$alpha), lwd = lwd, lineend = "round"))
    )
  },
  draw_panel = function(data, panel_params, coord, outline = "grey15",
                        outline_width = 0.2, crease_width = 0.1, fog = 0.55,
                        background = "white", taper = 0, smooth = 10,
                        ribbon_width = 2.8, ribbon_thickness = 0.5, tube_radius = 0.3,
                        shade = 0.5, sampling = 0.1) {
    if (!nrow(data)) return(grid::nullGrob())
    # The cartoon's polygons are built when the plot is drawn, because the
    # outline's width and the pixels that decide what shows are in mm of the
    # page. Until then the grob holds the pieces, in angstroms, and where the
    # panel puts an angstrom.
    # The panel's place for the origin and for an angstrom along x and along
    # y, which a flipped coord puts up the page and across it.
    at <- coord$transform(data.frame(x = c(0, 1, 0), y = c(0, 0, 1)), panel_params)
    grid::gTree(
      pieces = data, origin = c(at$x[1], at$y[1]),
      along_x = c(at$x[2] - at$x[1], at$y[2] - at$y[1]),
      along_y = c(at$x[3] - at$x[1], at$y[3] - at$y[1]),
      look = list(
        outline = outline, outline_width = outline_width, crease_width = crease_width,
        fog = fog, background = background, taper = taper, smooth = smooth,
        ribbon_width = ribbon_width, ribbon_thickness = ribbon_thickness,
        tube_radius = tube_radius, shade = shade, sampling = sampling
      ),
      cl = "backbone_cartoon"
    )
  }
)

#' @exportS3Method grid::makeContent
makeContent.backbone_cartoon <- function(x) {
  panel <- c(
    grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE),
    grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  )
  # mm to the angstrom: the root of the area a square angstrom covers
  ex <- x$along_x * panel
  ey <- x$along_y * panel
  mm <- sqrt(abs(ex[1] * ey[2] - ex[2] * ey[1]))
  if (!is.finite(mm) || mm <= 0) return(grid::setChildren(x, grid::gList()))
  p <- do.call(cartoon_polygons, c(list(x$pieces, mm), x$look))
  if (!length(p$len)) return(grid::setChildren(x, grid::gList()))
  grid::setChildren(x, grid::gList(grid::polygonGrob(
    x$origin[1] + x$along_x[1] * p$x + x$along_y[1] * p$y,
    x$origin[2] + x$along_x[2] * p$x + x$along_y[2] * p$y,
    id.lengths = p$len, default.units = "npc",
    gp = grid::gpar(fill = p$fill, col = p$stroke, lwd = 0.5, linejoin = "round")
  )))
}

# The widest an outline is drawn, as a share of the tube's width
OUTLINE_SHARE <- 0.4

# The image that decides which polygons show samples them at this many
# pixels at most: past that its pixels are wider than `sampling`
MAX_SAMPLES <- 4e6

#' The polygons a cartoon is painted as
#'
#' @param d The pieces `StatBackbone` makes.
#' @param mm Millimetres an angstrom is drawn as.
#' @return `len`, `x`, `y` of the polygons, in angstroms and in the order to
#'   paint them, and each one's `fill` and `stroke`.
#' @noRd
cartoon_polygons <- function(d, mm, outline = "grey15", outline_width = 0.2,
                             crease_width = 0.1, fog = 0.55, background = "white",
                             taper = 0, smooth = 10, ribbon_width = 2.8,
                             ribbon_thickness = 0.5, tube_radius = 0.3, shade = 0.5,
                             sampling = 0.1) {
  d <- d[order(d$piece), , drop = FALSE]
  # a tube as wide as its linewidth says, in mm, or as its radius does, in
  # angstroms; thinner toward the back, and a rung half as thick
  radius <- function(cue) {
    ifelse(is.na(d$linewidth), tube_radius, d$linewidth / 2 / mm) *
      (1 - taper * (1 - cue)) * ifelse(d$rung %in% TRUE, 0.5, 1)
  }
  d$ra <- radius(d$cuea %||% d$cue)
  d$rb <- radius(d$cueb %||% d$cue)
  lines <- !is.na(outline) && outline_width > 0
  # a tube's strips, each wide enough for the image to tell from the next
  wide <- stats::median(2 * d$ra[d$kind == "C"], na.rm = TRUE) * mm
  strips <- if (is.finite(wide)) max(2, min(6, floor(wide / (1.5 * sampling)))) else 6
  # On a small page the tube is thinner than its outline is wide, and would
  # show as a dark line with no color; the lines thin with it
  thin <- if (is.finite(wide)) min(1, OUTLINE_SHARE * wide / outline_width) else 1
  scene <- cartoon_scene(d, ribbon_width / 2, ribbon_thickness / 2,
    outline = if (lines) thin * outline_width / mm else 0,
    crease = if (lines) thin * crease_width / mm else 0, strips = strips)
  if (!length(scene$len)) {
    return(list(len = integer(), x = numeric(), y = numeric(), fill = character(), stroke = character()))
  }
  plane <- polygon_planes(scene$len, scene$x, scene$y, scene$z)
  run <- cumsum(c(TRUE, diff(d$piece) != 1))
  # a piece drawn with an alpha below 1 shows what is behind it
  base <- ggplot2::alpha(d$colour, d$alpha)
  opacity <- grDevices::col2rgb(base, alpha = TRUE)[4, ] / 255
  p <- c(list(len = scene$len, x = scene$x, y = scene$y), plane,
    list(surface = run[scene$row], along = d$piece[scene$row], opaque = opacity[scene$row] >= 1))
  # pixels `sampling` mm wide, or wider for a scene of more than MAX_SAMPLES
  area <- sum(abs(polygon_area(p$len, p$x, p$y)))
  h <- max(sampling / mm, sqrt(area / MAX_SAMPLES))
  shown <- visible_order(p, h, scene$first, scene$then, reach = 3 * smooth)
  from <- shown$from
  row <- scene$row[from]
  # PyMOL's lighting, `shade` of the way from flat colour: a face darkens
  # as it turns from the light and whitens where it reflects it to the
  # viewer, and a helix's inner face is a little darker than its outer one
  fill <- base[row]
  fill <- mix_colour(fill, "black", shade * (1 - scene$bright[from]) + shade * 0.25 * scene$inside[from])
  fill <- mix_colour(fill, "white", shade * scene$spec[from])
  ink <- scene$ink[from]
  if (lines) {
    # a crease is drawn in its own face's colour, darkened toward the outline's
    fill[ink == 2] <- mix_colour(fill[ink == 2], outline, 0.55)
    fill[ink == 1] <- ggplot2::alpha(outline, opacity[row][ink == 1])
  }
  shown$fill <- mix_colour(fill, background, fog_at(d$cue[row], fog))
  # An opaque polygon is stroked in its own color, which closes the hairline
  # an antialiased device leaves between two polygons. On one that is not
  # opaque the stroke would show as a line twice as dark along every edge.
  shown$stroke <- ifelse(opacity[row] >= 1, shown$fill, NA)
  shown
}

#' Residues drawn as spheres
#'
#' Marks residues as shaded spheres, the nearer larger. `data` picks which:
#' - a data frame of residues to mark, joined to the structure's residues by
#'   whichever of `chain`, `residue` (author number) and `protein_pos` it has;
#'   without `chain`, the mapped chain. Its other columns can map aesthetics
#' - a function or formula of the residue table, such as
#'   `~ subset(.x, plddt < 50)`
#' - `NULL`, every residue
#'
#' A sphere's color is its `fill`, as a filled point's is, so residues take a
#' scale of their own beside the backbone's `colour`.
#'
#' In [protein3d()] each residue becomes a sphere mark (or a stick mark with
#' `mark = "stick"`) in its color, named in the view's key by its discrete
#' fill value. In a plot of several structures, a residue of a later one,
#' such as `~ subset(.x, structure == "GDP" & !polymer)`, is marked on that
#' structure in [protein3d()] and [pymol_save()], its ligand drawn too.
#'
#' @inheritParams ggplot2::geom_point
#' @param mark The mark [protein3d()] draws: `"sphere"` or `"stick"`.
#' @param shine Strength of the sphere's highlight, 0 for flat discs.
#' @export
geom_residue <- function(mapping = NULL, data = NULL, ..., mark = c("sphere", "stick"),
                         shine = 0.6, na.rm = FALSE, show.legend = NA,
                         inherit.aes = TRUE) {
  mark <- match.arg(mark)
  ggplot2::layer(
    stat = "identity", geom = GeomResidue, data = residue_join(data),
    mapping = with_site(mapping), position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(mark = mark, shine = shine, na.rm = na.rm, ...)
  )
}

with_site <- function(mapping) {
  site <- ggplot2::aes(site = .data$.site, label_default = .data$.label,
    structure_index = .data$.structure)
  if (is.null(mapping)) return(site)
  utils::modifyList(site, mapping)
}

# Turns a table of residues into a layer data function joining it to the
# plot's residues
residue_join <- function(data) {
  if (is.null(data)) {
    return(function(d) add_site(d))
  }
  if (is.function(data) || rlang::is_formula(data)) {
    f <- if (rlang::is_formula(data)) rlang::as_function(data) else data
    return(function(d) add_site(f(d)))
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
    if (!"ins_code" %in% names(data)) data$ins_code <- ""
    data$ins_code[is.na(data$ins_code)] <- ""
    keys <- c(keys, "ins_code")
  }
  function(d) {
    meta <- attr(d, "protein3d")
    d <- reference_residues(d)
    if (!"chain" %in% keys) {
      main <- meta$mapping$chain
      if ("protein_pos" %in% keys || !is.null(main)) {
        d <- d[d$chain %in% (main %||% d$chain), , drop = FALSE]
      }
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
    out <- merge(rows, d, by = keys, sort = FALSE)
    if (!nrow(out)) warning("no residue of the data is in the structure", call. = FALSE)
    add_site(out)
  }
}

parse_sites <- function(site) {
  # a blank chain, which a PDB file may have, is a space
  m <- regmatches(site, regexec("^([^:@[:space:]]+| ):(-?\\d+)([A-Za-z]?)$", site))
  ok <- lengths(m) == 4
  if (!all(ok)) {
    stop("a site is chain:residue, such as A:248 or A:100A; not ", site[!ok][1], call. = FALSE)
  }
  data.frame(
    chain = vapply(m, `[`, "", 2), residue = as.integer(vapply(m, `[`, "", 3)),
    ins_code = vapply(m, `[`, "", 4)
  )
}

# A residue's site as the plugin's marks name it, a ligand's included: its
# chain and author number, which picks out that one copy, and which of a
# plot's structures it is of, by number
add_site <- function(d) {
  if (!nrow(d)) {
    d$.site <- character()
    d$.label <- character()
    d$.structure <- integer()
    return(d)
  }
  d$.site <- paste0(d$chain, ":", d$residue, d$ins_code)
  d$.structure <- if (is.factor(d$structure)) as.integer(d$structure) else 1L
  d$.label <- ifelse(d$polymer, paste0(d$aa, d$residue), d$residue_name)
  d
}

# A sphere lit as PyMOL lights one (lighting()): discs, each smaller and
# nearer the point that faces the light, shaded as the sphere is where the
# disc's edge crosses the line from that point away from the light, then the
# highlight there. `shine` scales the shading and highlight; 0 is a flat disc.
SPHERE_RINGS <- c(1, 0.82, 0.64, 0.46, 0.28)
sphere_grob <- function(x, y, r, fill, edge, shine) {
  if (!grid::is.unit(x)) x <- grid::unit(x, "native")
  if (!grid::is.unit(y)) y <- grid::unit(y, "native")
  base <- grid::circleGrob(x, y, r, gp = grid::gpar(fill = fill, col = edge, lwd = 0.6))
  if (shine <= 0) return(base)
  # where the sphere faces the light, and the way across it from there
  toward <- LIGHT[1:2]
  peak <- toward * 0.6
  away <- -toward / sqrt(sum(toward^2))
  rings <- lapply(SPHERE_RINGS[-1], function(f) {
    # the disc's centre slides toward the peak as it shrinks, and its far
    # edge lies f of the way out along `away`
    centre <- peak * (1 - f)
    at <- centre + away * f
    at <- at * min(1, 0.97 / sqrt(sum(at^2)))
    n <- c(at, sqrt(max(0, 1 - sum(at^2))))
    light <- lighting(n)
    shaded <- mix_colour(fill, "black", shine * (1 - light$bright))
    shaded <- mix_colour(shaded, "white", shine * light$spec)
    grid::circleGrob(x + r * centre[1], y + r * centre[2], r * f,
      gp = grid::gpar(fill = shaded, col = NA))
  })
  # the disc under them all is the limb, turned farthest from the light
  limb <- lighting(c(away * 0.97, sqrt(1 - 0.97^2)))
  base$gp$fill <- mix_colour(fill, "black", shine * (1 - limb$bright))
  spot <- lighting(c(peak, sqrt(1 - sum(peak^2))))
  hi <- grid::circleGrob(x + r * peak[1], y + r * peak[2], r * 0.16,
    gp = grid::gpar(fill = grDevices::adjustcolor("white", min(1, shine * (0.5 + spot$spec))), col = NA))
  do.call(grid::gList, c(list(base), rings, list(hi)))
}

#' @rdname geom_residue
#' @format NULL
#' @usage NULL
#' @export
GeomResidue <- ggplot2::ggproto("GeomResidue", ggplot2::Geom,
  required_aes = c("x", "y"),
  optional_aes = c("site", "label_default", "structure_index"),
  non_missing_aes = c("size", "fill"),
  default_aes = ggplot2::aes(fill = "#d1007a", size = 3, alpha = NA, depth = 0, cue = 1),
  draw_key = function(data, params, size) {
    # the radius draw_panel() gives a residue half way back, so a size key
    # reads as the panel's spheres do
    r <- grid::unit((data$size %||% 3) * 0.45, "mm")
    sphere_grob(0.5, 0.5, r, ggplot2::alpha(data$fill, data$alpha),
      mix_colour(data$fill, "black", 0.55), params$shine %||% 0.6)
  },
  draw_panel = function(data, panel_params, coord, mark = "sphere", shine = 0.6) {
    if (!nrow(data)) return(grid::nullGrob())
    data <- coord$transform(data, panel_params)
    data <- data[order(data$depth), ]
    r <- grid::unit(data$size * (0.75 + 0.35 * data$cue) / 2, "mm")
    fill <- ggplot2::alpha(data$fill, data$alpha)
    edge <- mix_colour(data$fill, "black", 0.55)
    grobs <- lapply(seq_len(nrow(data)), function(i) {
      sphere_grob(data$x[i], data$y[i], r[i], fill[i], edge[i], shine)
    })
    do.call(grid::grobTree, unlist(grobs, recursive = FALSE))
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
#'   angstroms on the page. [pymol_save()] sets its labels as far off.
#' @param leader Draw a line from the residue to its label.
#' @export
geom_residue_label <- function(mapping = NULL, data = NULL, ..., nudge_x = 0,
                               nudge_y = 3, leader = TRUE, na.rm = FALSE,
                               show.legend = FALSE, inherit.aes = TRUE) {
  ggplot2::layer(
    stat = "identity", geom = GeomResidueLabel, data = residue_join(data),
    mapping = with_site(mapping), position = "identity",
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(nudge_x = nudge_x, nudge_y = nudge_y, leader = leader, na.rm = na.rm, ...)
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
  optional_aes = c("site", "label_default", "structure_index"),
  default_aes = utils::modifyList(
    ggplot2::GeomLabel$default_aes,
    ggplot2::aes(fill = "white", colour = "grey10", size = LABEL_SIZE, label = NA, alpha = NA)
  ),
  # draw_panel() hands the rest to GeomLabel's, so names its own on top
  parameters = function(self, extra = FALSE) {
    c(ggplot2::GeomLabel$parameters(extra), "nudge_x", "nudge_y", "leader")
  },
  draw_panel = function(self, data, panel_params, coord, nudge_x = 0, nudge_y = 3,
                        leader = TRUE, ...) {
    if (!"label" %in% names(data) || all(is.na(data$label))) {
      data$label <- data$label_default
    } else {
      data$label[is.na(data$label)] <- data$label_default[is.na(data$label)]
    }
    at <- data
    data$x <- data$x + nudge_x
    data$y <- data$y + nudge_y
    label <- ggplot2::ggproto_parent(ggplot2::GeomLabel, self)$draw_panel(data, panel_params, coord, ...)
    if (!leader || !nrow(data) || (nudge_x == 0 && nudge_y == 0)) return(label)
    # from just off the residue's sphere to the label's middle, under the
    # label's ground
    from <- coord$transform(at, panel_params)
    to <- coord$transform(data, panel_params)
    gap <- grid::unit(GeomResidue$default_aes$size * 0.6, "mm")
    angle <- atan2(to$y - from$y, to$x - from$x)
    line <- grid::segmentsGrob(
      grid::unit(from$x, "native") + gap * cos(angle), grid::unit(from$y, "native") + gap * sin(angle),
      grid::unit(to$x, "native"), grid::unit(to$y, "native"),
      gp = grid::gpar(col = grDevices::adjustcolor(data$colour, 0.7), lwd = 0.8)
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
  stopifnot(length(a) == length(b))
  ends <- function(d) {
    d <- reference_residues(d)
    pa <- parse_sites(a)
    pb <- parse_sites(b)
    key <- paste(d$chain, d$residue, d$ins_code)
    ia <- match(paste(pa$chain, pa$residue, pa$ins_code), key)
    ib <- match(paste(pb$chain, pb$residue, pb$ins_code), key)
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
