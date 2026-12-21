#' A structure's backbone as a cartoon
#'
#' Draws each polymer chain as a cartoon through its residues' points: a
#' helix as a coiled ribbon, a strand as a flat arrow and the rest as a
#' smooth tube, outlined, farther parts fogged and nearer parts drawn over
#' them. Each stretch takes the aesthetics of its residue, so `colour` maps
#' any residue column: `plddt`, `chain`, or a column joined on. A chain
#' breaks where residues are missing from the model.
#'
#' A ribbon is a flat band with a thickness, lit by PyMOL's default
#' lighting. A strand's lies in its residues' peptide planes, where PyMOL
#' lays it and Mol* very nearly, and a helix's on the cylinder its residues
#' coil round, as PyMOL's round helices do. The curve is Mol*'s: a spline through the
#' residues' points, tighter through a helix, which keeps its coil round.
#' Each residue is drawn from half way to the one before it to half way to
#' the next, so a helix or strand takes its shape where it takes its color.
#'
#' Where two chains pass through each other, as a [superpose()]d model does
#' its crystal, the one in front over each few residues is drawn over the
#' other.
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
#' @param rungs Whether a nucleic acid draws a rung from its backbone across
#'   each base, as PyMOL's ladder does.
#' @param shade How far a ribbon and tube are lit as PyMOL lights them, 0 to
#'   1: a ribbon's face turned from the light darkens and one turned to it
#'   catches a highlight, and a tube darkens toward its rim; 0 for flat color.
#' @param smooth Pieces each residue's stretch is drawn in.
#' @param outline Color of the tube's outline; `NA` for none.
#' @param outline_width Width the outline adds to the tube, in mm.
#' @param fog How far the back of the structure fades toward `background`,
#'   0 to 1. The front 45% of its depth keeps its color, as under PyMOL's
#'   fog.
#' @param background The color fog fades toward.
#' @param taper How much thinner the tube's back is than its front, 0 to 1.
#' @param slices Depth slices the tube is drawn in, back to front; within one,
#'   every outline is drawn under every fill, so more slices outline crossings
#'   more finely and fewer join a stretch's pieces more smoothly.
#' @section Aesthetics: `x`, `y`, `depth`, `chain`, `seq` and `ss`, which
#'   [ggprotein()] maps, and `colour`, `alpha`, and `linewidth`, the tube's
#'   width in mm.
#' @export
geom_backbone <- function(mapping = NULL, data = NULL, ..., cartoon = TRUE,
                          ribbon_width = 2.8, ribbon_thickness = 0.5, rungs = TRUE,
                          shade = 0.5, smooth = 10,
                          outline = "grey15", outline_width = 0.5, fog = 0.55,
                          background = "white", taper = 0.45, slices = 40,
                          na.rm = FALSE, inherit.aes = TRUE) {
  ggplot2::layer(
    stat = StatBackbone, geom = GeomBackbone, data = data, mapping = mapping,
    position = "identity", show.legend = NA, inherit.aes = inherit.aes,
    params = list(
      cartoon = cartoon, ribbon_width = ribbon_width,
      ribbon_thickness = ribbon_thickness, rungs = rungs, shade = shade,
      smooth = smooth, outline = outline, outline_width = outline_width,
      fog = fog, background = background, taper = taper, slices = slices,
      na.rm = na.rm, ...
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
# pieces, so that it passes in front of and behind the tube in depth order
RUNG_PIECES <- 3
rung_pieces <- function(data, xyz, guide, use, offset) {
  i <- which(use & is.finite(rowSums(guide)))
  if (!length(i)) return(list())
  keep <- setdiff(names(data), c("x", "y", "depth"))
  lapply(i, function(k) {
    u <- (seq_len(RUNG_PIECES + 1) - 1) / RUNG_PIECES
    pts <- outer(1 - u, xyz[k, ]) + outer(u, guide[k, ])
    m <- RUNG_PIECES
    out <- data[rep(k, m), keep, drop = FALSE]
    out$x <- pts[-(m + 1), 1]
    out$y <- pts[-(m + 1), 2]
    out$xend <- pts[-1, 1]
    out$yend <- pts[-1, 2]
    out$depth <- (pts[-(m + 1), 3] + pts[-1, 3]) / 2 + COINCIDENT_OFFSET * sign(offset[k])
    out$xmin <- out$ymin <- out$xmax <- out$ymax <- NA_real_
    out$bx <- out$by <- out$bxend <- out$byend <- NA_real_
    out$piece <- seq_len(m)
    out$ribbon <- FALSE
    out$rung <- TRUE
    out$light <- 1
    out$side_light <- out$spec <- out$side_spec <- 0
    out$inside <- out$cap <- FALSE
    out
  })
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
                           ribbon_thickness = 0.5, rungs = TRUE) {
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
    centre <- xyz
    for (i in split(seq_len(nrow(data)), data$run)) {
      centre[i, ] <- trace_centre(xyz[i, , drop = FALSE], drawn_ss(ss[i]))
    }
    offset <- coincident_offset(centre, data$run)
    pieces <- lapply(split(seq_len(nrow(data)), data$run), function(i) {
      if (length(i) < 2) return(NULL)
      run_pieces(data[i, , drop = FALSE], xyz[i, , drop = FALSE], ss[i], smooth, ribbon_width,
        guide = if (!is.null(guide)) guide[i, , drop = FALSE], thickness = ribbon_thickness,
        offset = offset[i])
    })
    if (rungs && !is.null(guide)) {
      pieces <- c(pieces, rung_pieces(data, xyz, guide, nucleotide & ss == "C", offset))
    }
    # numbered along each run, with a gap between runs no join spans
    start <- 0
    for (k in seq_along(pieces)) {
      if (is.null(pieces[[k]])) next
      pieces[[k]]$piece <- pieces[[k]]$piece + start
      start <- max(pieces[[k]]$piece) + 1000
    }
    for (k in seq_along(pieces)) {
      if (!is.null(pieces[[k]]) && is.null(pieces[[k]]$rung)) pieces[[k]]$rung <- FALSE
    }
    out <- do.call(rbind, pieces)
    if (is.null(out)) return(data.frame())
    # each piece is cued by its own depth, on the line the residues' cues
    # lie on
    if (!is.null(data$cue) && diff(range(data$depth)) > 0) {
      lo <- which.min(data$depth)
      hi <- which.max(data$depth)
      slope <- (data$cue[hi] - data$cue[lo]) / (data$depth[hi] - data$depth[lo])
      out$cue <- pmin(pmax(data$cue[lo] + (out$depth - data$depth[lo]) * slope, 0), 1)
    }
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

# A tube's shading: its rim is as bright as the point TUBE_RIM of the way
# from its middle to its edge, on the side turned from the light, and its lit
# core covers TUBE_CORE of its width
TUBE_RIM <- 0.8
TUBE_CORE <- 0.72

mix_colour <- function(col, toward, amount) {
  a <- grDevices::col2rgb(col, alpha = TRUE)
  b <- grDevices::col2rgb(toward)
  amount <- rep_len(pmin(pmax(amount, 0), 1), ncol(a))
  m <- a[1:3, , drop = FALSE] * rep(1 - amount, each = 3) + b[, rep(1, ncol(a))] * rep(amount, each = 3)
  grDevices::rgb(m[1, ], m[2, ], m[3, ], a[4, ], maxColorValue = 255)
}

#' @rdname geom_backbone
#' @format NULL
#' @usage NULL
#' @export
GeomBackbone <- ggplot2::ggproto("GeomBackbone", ggplot2::Geom,
  required_aes = c("x", "y", "xend", "yend"),
  default_aes = ggplot2::aes(colour = "#7a8ba3", linewidth = 1.6, alpha = NA, depth = 0, cue = 1),
  draw_key = function(data, params, size) {
    lwd <- (data$linewidth %||% 1.6) * ggplot2::.pt
    edge <- params$outline %||% "grey15"
    y <- grid::unit(0.5, "npc")
    x0 <- grid::unit(0.15, "npc")
    x1 <- grid::unit(0.85, "npc")
    grid::gList(
      if (!is.na(edge)) grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = edge, lwd = lwd + (params$outline_width %||% 0.5) * 2 * ggplot2::.pt, lineend = "round")),
      grid::segmentsGrob(x0, y, x1, y, gp = grid::gpar(col = ggplot2::alpha(data$colour, data$alpha), lwd = lwd, lineend = "round"))
    )
  },
  draw_panel = function(data, panel_params, coord, outline = "grey15",
                        outline_width = 0.5, fog = 0.55, background = "white",
                        taper = 0.45, smooth = 10, slices = 40, cartoon = TRUE,
                        ribbon_width = 2.8, shade = 0.5) {
    if (!nrow(data)) return(grid::nullGrob())
    # the side of a tube the light falls on, across it on the page, before
    # the page's units are stretched to the panel's
    along <- cbind(data$xend - data$x, data$yend - data$y)
    across <- cbind(-along[, 2], along[, 1]) / pmax(sqrt(rowSums(along^2)), 1e-9)
    across <- across * ifelse(drop(across %*% LIGHT[1:2]) < 0, -1, 1)
    # the side's far edge is no position column the coord knows to transform
    if (!is.null(data$bx)) {
      far <- coord$transform(data.frame(x = data$bx, y = data$by, xend = data$bxend, yend = data$byend), panel_params)
      data$bx <- far$x
      data$by <- far$y
      data$bxend <- far$xend
      data$byend <- far$yend
    }
    data <- coord$transform(data, panel_params)
    order_ <- order(data$depth)
    data <- data[order_, ]
    across <- across[order_, , drop = FALSE]
    d <- data$cue
    n <- nrow(data)
    ribbon <- if (is.null(data$ribbon)) rep(FALSE, n) else data$ribbon
    rung <- if (is.null(data$rung)) rep(FALSE, n) else data$rung %in% TRUE
    width <- data$linewidth * (1 - taper * (1 - d)) * ggplot2::.pt * ifelse(rung, 0.5, 1)
    col <- ggplot2::alpha(data$colour, data$alpha)
    # PyMOL's lighting, `shade` of the way from flat colour: a face darkens
    # as it turns from the light and whitens where it reflects it to the
    # viewer, and a helix's inner face is a little darker than its outer one
    lit <- function(col, bright, spec, inside = 0) {
      col <- mix_colour(col, "black", shade * (1 - bright) + shade * 0.25 * inside)
      mix_colour(col, "white", shade * spec)
    }
    # a ribbon's outline runs down its face's free edge and its side's far
    # edge, which on a flat ribbon is the face's other edge
    thick <- ribbon & is.finite(data$bx %||% rep(NA_real_, n))
    for (v in c("x", "y", "xend", "yend")) {
      b <- paste0("b", v)
      face_edge <- c(x = "xmin", y = "ymin", xend = "xmax", yend = "ymax")[[v]]
      if (is.null(data[[b]])) data[[b]] <- NA_real_
      flat <- ribbon & !is.finite(data[[b]])
      data[[b]][flat] <- data[[face_edge]][flat]
    }
    side <- col
    side[ribbon] <- lit(col[ribbon], data$side_light[ribbon], data$side_spec[ribbon])
    col[ribbon] <- lit(col[ribbon], data$light[ribbon], data$spec[ribbon], data$inside[ribbon])
    fogged <- fog_at(d, fog)
    side <- mix_colour(side, background, fogged)
    # a tube is lit as a cylinder lying on the page: dark at the rim turned
    # from the light, and catching the light along the side turned to it
    rim <- col
    rim[!ribbon] <- lit(col[!ribbon], lighting(cbind(across[!ribbon, , drop = FALSE] * -TUBE_RIM, sqrt(1 - TUBE_RIM^2)))$bright, 0)
    rim <- mix_colour(rim, background, fogged)
    gloss <- mix_colour(mix_colour(col, "white", shade * 0.55), background, fogged)
    col <- mix_colour(col, background, fogged)
    edge <- if (is.na(outline)) NULL else mix_colour(rep(outline, n), background, fogged)
    edge_lwd <- outline_width * 2 * ggplot2::.pt
    segments <- function(i, x, y, xend, yend, col, lwd) {
      grid::segmentsGrob(
        data[[x]][i], data[[y]][i], data[[xend]][i], data[[yend]][i], default.units = "native",
        gp = grid::gpar(col = col, lwd = lwd, lineend = "round")
      )
    }
    # a stripe along a tube, `off` of its width off its middle toward the
    # light and `lwd` of its width wide
    stripe <- function(tube, off, lwd, col) {
      if (!length(tube) || shade <= 0) return(NULL)
      off <- across[tube, , drop = FALSE] * (off * width[tube] / 96)
      ox <- grid::unit(off[, 1], "inches")
      oy <- grid::unit(off[, 2], "inches")
      grid::segmentsGrob(
        grid::unit(data$x[tube], "native") + ox, grid::unit(data$y[tube], "native") + oy,
        grid::unit(data$xend[tube], "native") + ox, grid::unit(data$yend[tube], "native") + oy,
        gp = grid::gpar(col = col[tube], lwd = width[tube] * lwd, lineend = "round")
      )
    }
    # a tube's lit core, which reaches its rim on the side of the light, and
    # the highlight on it
    cores <- function(tube) stripe(tube, (1 - TUBE_CORE) / 2, TUBE_CORE, col)
    glosses <- function(tube) stripe(tube, 0.2, 0.3, gloss)
    # each stroked in its own color, which closes the hairline an
    # antialiased device leaves between two pieces
    quads <- function(i, corners, fill) {
      grid::polygonGrob(
        c(rbind(data[[corners[1]]][i], data[[corners[3]]][i], data[[corners[5]]][i], data[[corners[7]]][i])),
        c(rbind(data[[corners[2]]][i], data[[corners[4]]][i], data[[corners[6]]][i], data[[corners[8]]][i])),
        id.lengths = rep(4, length(i)), default.units = "native",
        gp = grid::gpar(fill = fill[i], col = fill[i], lwd = 0.5, linejoin = "round")
      )
    }
    fills <- function(i) {
      tube <- i[!ribbon[i]]
      rib <- i[ribbon[i]]
      sides <- rib[thick[rib]]
      list(
        if (length(tube)) segments(tube, "x", "y", "xend", "yend", rim[tube], width[tube]),
        cores(tube),
        glosses(tube),
        # the ribbon's side, then the face over it
        if (length(sides)) quads(sides, c("xmin", "ymin", "xmax", "ymax", "bxend", "byend", "bx", "by"), side),
        if (length(rib)) quads(rib, c("x", "y", "xend", "yend", "xmax", "ymax", "xmin", "ymin"), col)
      )
    }
    # far to near in thin slices of depth, each slice's outlines under its
    # fills: a near stretch covers the outline of what passes behind it, and
    # the pieces of one stretch, which share a slice, draw as one tube or
    # ribbon rather than ringed at every piece. Where a stretch crosses into
    # the next slice, the piece behind the crossing is filled again over the
    # nearer piece's outline, which would ring it there; its core and gloss
    # are drawn again over the nearer piece's round end, and then the nearer
    # piece's gloss over that core's
    slice <- pmin(floor(d * slices), slices - 1)
    # a round end reaches past the next piece or two, so half a residue's,
    # and the gloss of two pieces more, which the refilled pieces' own round
    # ends reach
    reach <- max(1, ceiling(smooth / 2)) + 2
    steps <- c(-seq_len(reach), seq_len(reach))
    behind <- vapply(steps, function(k) match(data$piece + k, data$piece), integer(n))
    dim(behind) <- c(n, length(steps))
    behind[!is.na(behind) & slice[behind] >= slice] <- NA
    refilled <- abs(steps) <= reach - 2
    grobs <- lapply(split(seq_len(n), slice), function(i) {
      tube <- i[!ribbon[i]]
      rib <- i[ribbon[i]]
      cap <- rib[data$cap[rib]]
      joined <- sort(unique(stats::na.omit(c(behind[i, refilled]))))
      glossed <- sort(unique(stats::na.omit(c(behind[i, ]))))
      glossed <- glossed[!ribbon[glossed]]
      crossing <- tube[rowSums(!is.na(behind[tube, , drop = FALSE])) > 0]
      c(list(
        if (!is.null(edge) && length(tube)) segments(tube, "x", "y", "xend", "yend", edge[tube], width[tube] + edge_lwd),
        if (!is.null(edge) && length(rib)) segments(rib, "x", "y", "xend", "yend", edge[rib], edge_lwd),
        if (!is.null(edge) && length(rib)) segments(rib, "bx", "by", "bxend", "byend", edge[rib], edge_lwd),
        if (!is.null(edge) && length(cap)) segments(cap, "xmin", "ymin", "x", "y", edge[cap], edge_lwd),
        if (!is.null(edge) && length(cap)) segments(cap, "xmin", "ymin", "bx", "by", edge[cap], edge_lwd)
      ), if (!is.null(edge)) fills(joined), fills(i), list(cores(glossed), glosses(c(glossed, crossing))))
    })
    grobs <- Filter(Negate(is.null), unlist(grobs, recursive = FALSE))
    do.call(grid::grobTree, grobs)
  }
)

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
