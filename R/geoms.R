#' A structure's backbone as a cartoon
#'
#' Draws each polymer chain as a cartoon through its residues' points: a
#' helix as a coiled ribbon, a strand as a flat arrow and the rest as a
#' smooth tube, outlined, farther parts fogged and nearer parts drawn over
#' them. Each stretch takes the aesthetics of its residue, so `colour` maps
#' any residue column: `plddt`, `chain`, or a column joined on. A chain
#' breaks where residues are missing from the model.
#'
#' Helices and strands are the residues' `ss` (see [structure_residues()]),
#' the file's own record of them, which [protein3d()] and [pymol_save()] draw
#' too; without the `ss` aesthetic they are read off the shape of the trace.
#' A nucleic acid draws as a tube.
#'
#' @inheritParams ggplot2::geom_path
#' @param cartoon `FALSE` to draw helices and strands as tube too.
#' @param ribbon_width Width of a helix's or strand's ribbon, in angstroms;
#'   a strand's arrowhead is half as wide again.
#' @param shade How much a ribbon darkens as it turns from the light, 0 to
#'   1; 0 for flat color.
#' @param smooth Pieces each residue's stretch is drawn in.
#' @param outline Color of the tube's outline; `NA` for none.
#' @param outline_width Width the outline adds to the tube, in mm.
#' @param fog How far the back of the structure fades toward `background`,
#'   0 to 1.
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
                          ribbon_width = 2.8, shade = 0.5, smooth = 10,
                          outline = "grey15", outline_width = 0.5, fog = 0.55,
                          background = "white", taper = 0.45, slices = 40,
                          na.rm = FALSE, inherit.aes = TRUE) {
  ggplot2::layer(
    stat = StatBackbone, geom = GeomBackbone, data = data, mapping = mapping,
    position = "identity", show.legend = NA, inherit.aes = inherit.aes,
    params = list(
      cartoon = cartoon, ribbon_width = ribbon_width, shade = shade,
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

catmull_rom <- function(p, k) {
  n <- nrow(p)
  if (n < 2) return(list(points = p, owner = 1L))
  idx <- function(i) pmin(pmax(i, 1), n)
  t <- seq(0, 1, length.out = k + 1)[-(k + 1)]
  out <- vector("list", n - 1)
  own <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    p0 <- p[idx(i - 1), ]
    p1 <- p[i, ]
    p2 <- p[i + 1, ]
    p3 <- p[idx(i + 2), ]
    out[[i]] <- t(vapply(t, function(u) {
      0.5 * ((2 * p1) + (-p0 + p2) * u + (2 * p0 - 5 * p1 + 4 * p2 - p3) * u^2 +
        (-p0 + 3 * p1 - 3 * p2 + p3) * u^3)
    }, numeric(ncol(p))))
    own[[i]] <- ifelse(t < 0.5, i, i + 1L)
  }
  list(points = rbind(do.call(rbind, out), p[n, ]), owner = c(unlist(own), n))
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
  optional_aes = c("seq", "ss"),
  dropped_aes = c("chain", "seq", "ss"),
  compute_panel = function(data, scales, smooth = 10, cartoon = TRUE, ribbon_width = 2.8) {
    if (is.null(data$seq)) stop("geom_backbone() needs the seq aesthetic, which ggprotein() maps", call. = FALSE)
    data <- data[!is.na(data$seq), , drop = FALSE]
    if (!nrow(data)) return(data.frame())
    data$z3 <- data$depth
    data <- backbone_runs(data)
    xyz <- as.matrix(data[, c("x", "y", "depth")])
    ss <- if (!cartoon) {
      rep("C", nrow(data))
    } else if (is.null(data$ss)) {
      trace_ss(xyz, data$run)
    } else {
      ifelse(data$ss %in% c("H", "E"), data$ss, "C")
    }
    pieces <- lapply(split(seq_len(nrow(data)), data$run), function(i) {
      if (length(i) < 2) return(NULL)
      run_pieces(data[i, , drop = FALSE], xyz[i, , drop = FALSE], ss[i], smooth, ribbon_width)
    })
    # numbered along each run, with a gap between runs no join spans
    start <- 0
    for (k in seq_along(pieces)) {
      if (is.null(pieces[[k]])) next
      pieces[[k]]$piece <- pieces[[k]]$piece + start
      start <- max(pieces[[k]]$piece) + 1000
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
    data <- coord$transform(data, panel_params)
    data <- data[order(data$depth), ]
    d <- data$cue
    n <- nrow(data)
    ribbon <- if (is.null(data$ribbon)) rep(FALSE, n) else data$ribbon
    width <- data$linewidth * (1 - taper * (1 - d)) * ggplot2::.pt
    col <- ggplot2::alpha(data$colour, data$alpha)
    # a ribbon darkens as it turns from the light, and a helix's inner face
    # is darker than its outer one
    dark <- shade * (1 - data$light[ribbon]) * 0.7 + shade * 0.4 * data$inside[ribbon]
    col[ribbon] <- mix_colour(col[ribbon], "black", dark)
    col[ribbon] <- mix_colour(col[ribbon], "white", shade * 0.5 * data$light[ribbon]^8)
    # a tube catches the light along its middle
    gloss <- mix_colour(mix_colour(col, "white", shade * 0.55), background, fog * (1 - d))
    col <- mix_colour(col, background, fog * (1 - d))
    edge <- if (is.na(outline)) NULL else mix_colour(rep(outline, n), background, fog * (1 - d))
    edge_lwd <- outline_width * 2 * ggplot2::.pt
    segments <- function(i, x, y, xend, yend, col, lwd) {
      grid::segmentsGrob(
        data[[x]][i], data[[y]][i], data[[xend]][i], data[[yend]][i], default.units = "native",
        gp = grid::gpar(col = col, lwd = lwd, lineend = "round")
      )
    }
    glosses <- function(tube) {
      if (length(tube) && shade > 0) segments(tube, "x", "y", "xend", "yend", gloss[tube], width[tube] * 0.3)
    }
    fills <- function(i) {
      tube <- i[!ribbon[i]]
      rib <- i[ribbon[i]]
      list(
        if (length(tube)) segments(tube, "x", "y", "xend", "yend", col[tube], width[tube]),
        glosses(tube),
        # stroked in its own color, which closes the hairline an antialiased
        # device leaves between two pieces
        if (length(rib)) grid::polygonGrob(
          c(rbind(data$x[rib], data$xend[rib], data$xmax[rib], data$xmin[rib])),
          c(rbind(data$y[rib], data$yend[rib], data$ymax[rib], data$ymin[rib])),
          id.lengths = rep(4, length(rib)), default.units = "native",
          gp = grid::gpar(fill = col[rib], col = col[rib], lwd = 0.5, linejoin = "round")
        )
      )
    }
    # far to near in thin slices of depth, each slice's outlines under its
    # fills: a near stretch covers the outline of what passes behind it, and
    # the pieces of one stretch, which share a slice, draw as one tube or
    # ribbon rather than ringed at every piece. Where a stretch crosses into
    # the next slice, the piece behind the crossing is filled again over the
    # nearer piece's outline, which would ring it there, and its gloss drawn
    # again over the nearer piece's round end
    slice <- pmin(floor(d * slices), slices - 1)
    # a round end reaches past the next piece or two, so half a residue's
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
      c(list(
        if (!is.null(edge) && length(tube)) segments(tube, "x", "y", "xend", "yend", edge[tube], width[tube] + edge_lwd),
        if (!is.null(edge) && length(rib)) segments(rib, "x", "y", "xend", "yend", edge[rib], edge_lwd),
        if (!is.null(edge) && length(rib)) segments(rib, "xmin", "ymin", "xmax", "ymax", edge[rib], edge_lwd),
        if (!is.null(edge) && length(cap)) segments(cap, "xmin", "ymin", "x", "y", edge[cap], edge_lwd)
      ), if (!is.null(edge)) fills(joined), fills(i), list(glosses(glossed[!ribbon[glossed]])))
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

sphere_grob <- function(x, y, r, fill, edge, shine) {
  if (!grid::is.unit(x)) x <- grid::unit(x, "native")
  if (!grid::is.unit(y)) y <- grid::unit(y, "native")
  base <- grid::circleGrob(x, y, r, gp = grid::gpar(fill = fill, col = edge, lwd = 0.6))
  if (shine <= 0) return(base)
  hi <- grid::circleGrob(
    x - r * 0.3, y + r * 0.3, r * 0.35,
    gp = grid::gpar(fill = grDevices::adjustcolor("white", shine), col = NA)
  )
  grid::gList(base, hi)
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
    sphere_grob(0.5, 0.5, grid::unit(0.3, "npc"), ggplot2::alpha(data$fill, data$alpha),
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
#' text marks are. `data` picks residues as [geom_residue()]'s does, and
#' `label` defaults to the residue as cited, such as `R248`.
#'
#' @inheritParams ggplot2::geom_label
#' @inheritParams geom_residue
#' @param nudge_x,nudge_y How far to set the label from its residue, in
#'   angstroms on the page.
#' @export
geom_residue_label <- function(mapping = NULL, data = NULL, ..., nudge_x = 0,
                               nudge_y = 2.5, na.rm = FALSE,
                               show.legend = FALSE, inherit.aes = TRUE) {
  ggplot2::layer(
    stat = "identity", geom = GeomResidueLabel, data = residue_join(data),
    mapping = with_site(mapping),
    position = ggplot2::position_nudge(nudge_x, nudge_y),
    show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, ...)
  )
}

#' @rdname geom_residue_label
#' @format NULL
#' @usage NULL
#' @export
GeomResidueLabel <- ggplot2::ggproto("GeomResidueLabel", ggplot2::GeomLabel,
  required_aes = c("x", "y"),
  optional_aes = c("site", "label_default", "structure_index"),
  default_aes = utils::modifyList(
    ggplot2::GeomLabel$default_aes,
    ggplot2::aes(fill = "white", colour = "grey10", size = 3.2, label = NA, alpha = 0.85)
  ),
  draw_panel = function(self, data, panel_params, coord, ...) {
    if (!"label" %in% names(data) || all(is.na(data$label))) {
      data$label <- data$label_default
    } else {
      data$label[is.na(data$label)] <- data$label_default[is.na(data$label)]
    }
    ggplot2::ggproto_parent(ggplot2::GeomLabel, self)$draw_panel(data, panel_params, coord, ...)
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
    params = list(colour = colour, linewidth = linewidth, linetype = linetype)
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
  optional_aes = "site"
)
