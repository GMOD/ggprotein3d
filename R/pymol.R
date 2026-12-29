#' Render a ggprotein plot with PyMOL
#'
#' Compiles a [ggprotein()] plot into a PyMOL script and ray-traces it: the
#' structure as a cartoon in the plot's own colors, residue by residue, each
#' `geom_residue()` as a sphere on the residue's CA (a ligand's atoms all
#' drawn as spheres) or as sticks, each `geom_residue_label()` as a
#' label, each `geom_distance()` as a dashed distance, seen from the plot's
#' [protein_view()]. Ligands show as sticks and ions as spheres, as PyMOL
#' shows them. The `alpha` of a backbone or residue layer is drawn. A plot's
#' facets become one image, of every panel's marks, with a warning where the
#' panels differ.
#'
#' `pymol_save()` needs PyMOL, open-source or incentive: `pip install
#' pymol-open-source` puts a `pymol` on the path, and `pymol =` names one
#' elsewhere. PyMOL renders headless, with no display or GPU.
#'
#' @param plot A [ggprotein()] plot.
#' @param file The PNG to write.
#' @param width,height Image size, px.
#' @param dpi Resolution written into the PNG, and the page the plot's
#'   sizes in mm are read on: a sphere or label is as large a share of the
#'   image as it is of a `width / dpi` inch wide ggplot.
#' @param outline Black outlines, as PyMOL's `ray_trace_mode 1` draws them;
#'   `FALSE` for its plain shaded look.
#' @param shadows Cast shadows.
#' @param fog How far the back of the structure fades into the background, 0
#'   to 1, as [geom_backbone()]'s `fog`; by default the plot's own.
#' @param surface A translucent surface over the residues drawn: `FALSE`, or
#'   its transparency, 0 to 1.
#' @param transparent A transparent background.
#' @param background The background color; by default the plot's own, the one
#'   [geom_backbone()]'s `background` fades toward.
#' @param pymol The PyMOL executable.
#' @return `pymol_script()`: the script's lines. `pymol_save()`: `file`,
#'   invisibly.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz", package = "ggprotein3d"))
#' p <- ggprotein(s) + geom_backbone(ggplot2::aes(colour = plddt)) +
#'   ggplot2::scale_colour_viridis_c()
#' head(pymol_script(p, structure_file = "AF-P04637-F1.cif"), 12)
#' \dontrun{
#' pymol_save(p, "p53.png", width = 2400, height = 1800)
#' }
pymol_save <- function(plot, file, width = 2000, height = 1500, dpi = 300,
                       outline = TRUE, shadows = FALSE, fog = NULL,
                       surface = FALSE, transparent = FALSE,
                       background = NULL, pymol = pymol_executable()) {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("pymol_save() takes a ggprotein() plot", call. = FALSE)
  if (!nzchar(pymol)) {
    stop("pymol_save() needs PyMOL: `pip install pymol-open-source`, ",
      "or name its executable with pymol =", call. = FALSE)
  }
  dir <- tempfile("ggprotein3d-pymol")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  structures <- plot_structures(meta)
  structure_file <- vapply(seq_along(structures), function(i) {
    ext <- if (structures[[i]]$format == "pdb") "pdb" else "cif"
    path <- file.path(dir, sprintf("structure%d.%s", i, ext))
    writeLines(structures[[i]]$text, path, useBytes = TRUE)
    path
  }, "")
  # drawn beside the script and moved into place, so an image already at
  # `file` is never taken for this one
  out <- file.path(dir, "figure.png")
  script <- pymol_script(plot,
    structure_file = structure_file, width = width, height = height, dpi = dpi,
    outline = outline, shadows = shadows, fog = fog, surface = surface,
    transparent = transparent, background = background
  )
  script <- c(script, sprintf("/cmd.png(%s, width=%d, height=%d, dpi=%d, ray=1)",
    py_string(out), as.integer(width), as.integer(height), as.integer(dpi)))
  pml <- file.path(dir, "figure.pml")
  writeLines(script, pml, useBytes = TRUE)
  log <- suppressWarnings(system2(pymol, c("-cq", shQuote(pml)), stdout = TRUE, stderr = TRUE))
  if (!file.exists(out)) {
    stop("PyMOL wrote no image:\n", paste(utils::tail(log, 15), collapse = "\n"), call. = FALSE)
  }
  if (!file.copy(out, file, overwrite = TRUE)) stop("cannot write ", file, call. = FALSE)
  invisible(file)
}

#' @rdname pymol_save
#' @param structure_file The structure file the script loads; one for each
#'   structure of a plot of several, in their order.
#' @export
pymol_script <- function(plot, structure_file, width = 2000, height = 1500,
                         dpi = 300, outline = TRUE, shadows = FALSE, fog = NULL,
                         surface = FALSE, transparent = FALSE,
                         background = NULL) {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("pymol_script() takes a ggprotein() plot", call. = FALSE)
  built <- ggplot2::ggplot_build(plot)
  spec <- plot_view(plot, built, encode = FALSE)
  palette <- new_palette()
  structures <- plot_structures(meta)
  if (length(structure_file) != length(structures)) {
    stop("the plot draws ", length(structures), " structures: name a structure_file for each", call. = FALSE)
  }
  # the first structure is the object s, which sites name; the rest s2, s3
  objects <- c("s", sprintf("s%d", seq_along(structures)[-1]))
  every <- if (length(objects) > 1) sprintf("(%s)", paste(objects, collapse = " or ")) else "s"
  # of several structures, or of one whose backbones leave chains out, only
  # what the plot's backbones draw: a model's disordered tail or a second
  # copy in the asymmetric unit left out of the plot stays out of the
  # render. Ligands are the first structure's, of the chains drawn, since
  # superposed copies of one ligand would pile up; a mark on another
  # structure's ligand shows that one
  residues <- backbone_residues(plot, built)
  drawn <- drawn_alone(residues, meta)
  ligands <- every
  if (!is.null(drawn)) {
    chains <- vapply(unique(drawn$chain[drawn$structure == 1]), pml_chain, "")
    ligands <- if (length(chains)) sprintf("(s and chain %s)", paste(chains, collapse = "+")) else "none"
  }
  lines <- c(
    "# written by ggprotein3d::pymol_script()",
    sprintf("/cmd.load(%s, '%s')", vapply(normalizePath(structure_file, mustWork = FALSE), py_string, ""), objects),
    # a structure superpose() moved, moved as it was
    unlist(Map(pml_transform, structures, objects)),
    "remove solvent",
    "hide everything",
    sprintf("show cartoon, %s and polymer", every),
    "set cartoon_fancy_helices, 1",
    "set cartoon_side_chain_helper, 1",
    "set cartoon_ring_mode, 3",
    sprintf("show sticks, %s and organic", ligands),
    sprintf("show spheres, %s and inorganic", ligands),
    sprintf("set sphere_scale, 0.6, %s and inorganic", ligands),
    sprintf("util.cbag %s and organic", ligands),
    sprintf("color grey50, %s and inorganic", ligands)
  )
  residues_of <- function(rows, object) {
    unlist(lapply(unique(rows$chain), function(ch) {
      ids <- residue_ids(rows[rows$chain == ch, ])
      vapply(split(ids, ceiling(seq_along(ids) / 200)), function(chunk) {
        sprintf("%s and chain %s and resi %s and polymer", object, pml_chain(ch), paste(chunk, collapse = "+"))
      }, "")
    }))
  }
  # the cartoon, residue by residue, in the plot's colors
  each_object <- function(rows, format) {
    unlist(lapply(unique(rows$structure), function(k) {
      sprintf(format, residues_of(rows[rows$structure == k, ], objects[k]))
    }))
  }
  if (!is.null(drawn)) {
    lines <- c(lines, sprintf("hide cartoon, %s", every), each_object(drawn, "show cartoon, %s"))
  }
  if (is.null(residues)) {
    lines <- c(lines, sprintf("color %s, %s and polymer", palette$name("#7A8BA3"), every))
  } else {
    lines <- c(lines, sprintf("color grey80, %s and polymer", every))
    for (col in unique(residues$colour)) {
      lines <- c(lines, each_object(residues[residues$colour == col, ], paste0("color ", palette$name(col), ", %s")))
    }
    for (a in setdiff(unique(residues$alpha), 1)) {
      lines <- c(lines, each_object(residues[residues$alpha == a, ],
        paste0("set cartoon_transparency, ", format(1 - a, digits = 3), ", %s")))
    }
  }
  if (!isFALSE(surface)) {
    lines <- c(lines,
      if (is.null(drawn)) {
        sprintf("show surface, %s and polymer", every)
      } else {
        # closed where the drawn residues touch ones left out
        c(sprintf("flag ignore, %s, set", every), each_object(drawn, "flag ignore, %s, clear"),
          each_object(drawn, "show surface, %s"))
      },
      sprintf("set transparency, %g", if (is.numeric(surface)) surface else 0.6))
  }
  # a length on the plot's page, mm, in angstroms of this render, on a page
  # width / dpi inches wide
  fit <- view_fit(meta, drawn)
  page_to_model <- function(v) as.vector(v %*% meta$view$rotation)
  angstrom_per_px <- 2 * pymol_half(fit, width / height) / height
  mm_to_angstrom <- function(mm) mm / 25.4 * dpi * angstrom_per_px
  # A mark's color, on the mark alone: `color` on a residue's CA would color
  # its cartoon too. A ligand has no cartoon, and `ligand` of its atoms take
  # the color. A stick is set over the whole residue, since a bond takes
  # stick_color only where both its atoms have it
  paint <- function(mark, sel, col, ligand = sel) {
    c(sprintf("set %s_color, %s, %s and polymer", mark, col, sel),
      sprintf("color %s, %s and not polymer", col, ligand))
  }
  # A residue of a chain that has no CA or C4' for its point, such as GFP's
  # chromophore, is a ligand to PyMOL. The plot puts it at its atoms' middle, and
  # so does an atom made there, `points`, named by the site and the structure
  points <- character()
  point_of <- function(site, k = 1L) {
    key <- paste(k, site)
    if (key %in% names(points)) return(points[[key]])
    r <- structures[[k]]$residues
    r <- r[r$polymer & residue_site(r) == site, ]
    if (!nrow(r)) return(NULL)
    a <- structure_atoms(structures[[k]])$atoms
    here <- a$row == match(residue_key(r[1, ]), residue_key(structures[[k]]$residues))
    if (any(a$atom[here] %in% c("CA", "C4'"))) return(NULL)
    points[[key]] <<- sprintf("point%d", length(points) + 1L)
    lines <<- c(lines,
      sprintf("pseudoatom %s, pos=[%s], vdw=%g", points[[key]],
        paste(sprintf("%.3f", unlist(r[1, c("x", "y", "z")])), collapse = ", "), CARBON_VDW),
      sprintf("hide everything, %s", points[[key]]))
    points[[key]]
  }
  # marks: spheres, sticks and labels on their sites
  for (i in seq_along(spec$marks)) {
    m <- spec$marks[[i]]
    sel <- pml_site(m$site, objects[(m$structure %||% 0L) + 1L])
    point <- if (!identical(m$mark, "stick")) point_of(m$site, (m$structure %||% 0L) + 1L)
    col <- palette$name(m$encoding$color$value)
    if (identical(m$mark, "text")) {
      atom <- point %||% sprintf("first (%s and (name CA or name C4' or not polymer))", sel)
      offset <- m$.offset %||% c(0, 3)
      lines <- c(lines,
        sprintf("label %s, %s", atom, pml_string(m$encoding$text$value)),
        sprintf("set label_color, %s, %s", col, atom),
        # PyMOL takes the offset in the model's axes: the page's, and toward
        # the viewer to the front of the structure, inside the near clip, so
        # no part of it hides the label
        sprintf("set label_placement_offset, [%s], %s", paste(sprintf("%.2f", page_to_model(c(
          offset, max(0, 1.05 * fit$radius - (m$.depth %||% 0))
        ))), collapse = ", "), atom)
      )
    } else if (identical(m$mark, "stick")) {
      radius <- m$.radius %||% STICK_RADIUS
      lines <- c(lines, sprintf("show sticks, %s", sel),
        if (radius != STICK_RADIUS) sprintf("set_bond stick_radius, %g, %s", radius, sel),
        if (!is.null(m$.alpha)) sprintf("set_bond stick_transparency, %g, %s", 1 - m$.alpha, sel),
        paint("stick", sel, col, ligand = sprintf("%s and elem C", sel)),
        # a bond to another residue, such as a disulfide, takes the color of its
        # atoms and not stick_color; none of these is one the cartoon reads
        sprintf("color %s, %s and sidechain and neighbor (polymer and not %s)", col, sel, sel))
    } else {
      # a residue as one sphere on its CA, as large on the image as the
      # plot draws it on its page; a ligand whole
      anchor <- sprintf("(%s and (name CA or name C4' or not polymer))", sel)
      size <- m$encoding$size$value %||% 1
      radius <- mm_to_angstrom(size * GeomResidue$default_aes$size * 0.55)
      if (!is.null(point)) {
        lines <- c(lines,
          sprintf("show spheres, %s", point), sprintf("color %s, %s", col, point),
          if (!is.null(m$.alpha)) sprintf("set sphere_transparency, %g, %s", 1 - m$.alpha, point),
          sprintf("set sphere_scale, %.3g, %s", radius / CARBON_VDW, point))
        next
      }
      lines <- c(lines,
        sprintf("show spheres, %s", anchor), paint("sphere", anchor, col),
        if (!is.null(m$.alpha)) sprintf("set sphere_transparency, %g, %s", 1 - m$.alpha, anchor),
        sprintf("set sphere_scale, %.3g, %s and polymer", radius / CARBON_VDW, anchor),
        sprintf("set sphere_scale, %g, %s and not polymer", 0.45 * size, anchor)
      )
    }
  }
  # labels as the plot writes them: 11 pt on a white ground with a line back
  # to the residue
  lines <- c(lines,
    sprintf("set label_size, %.1f", LABEL_SIZE / 25.4 * dpi),
    "set label_font_id, 5",
    "set label_bg_color, white",
    "set label_bg_transparency, 0",
    "set label_bg_outline, 1",
    "set label_padding, (0.35, 0.15, 0)",
    "set label_connector, 1",
    "set label_connector_color, grey40",
    sprintf("set label_connector_width, %.1f", max(1, dpi / 150)),
    "set float_labels, 1"
  )
  for (i in seq_along(spec$distances)) {
    d <- spec$distances[[i]]
    ends <- vapply(c(d$a, d$b), function(site) {
      point_of(site) %||% sprintf("%s and (name CA or name C4')", pml_site(site))
    }, "")
    lines <- c(lines,
      sprintf("distance d%d, %s, %s", i, ends[1], ends[2]),
      sprintf("color %s, d%d", palette$name(d$encoding$color$value), i),
      if (isFALSE(d$.label)) sprintf("hide labels, d%d", i)
    )
  }
  if (length(spec$distances)) {
    lines <- c(lines, "set dash_gap, 0.4", "set dash_radius, 0.08", "set label_distance_digits, 1")
  }
  depth <- pymol_depth(plot, fit, fog %||% plot_look(plot, "fog"))
  bg <- grDevices::col2rgb(background %||% plot_look(plot, "background") %||% theme_paper(plot_theme(plot))) / 255
  lines <- c(palette$definitions(), lines,
    sprintf("set_color ggp_bg, [%s]", paste(format(bg[, 1], digits = 4), collapse = ", ")),
    "bg_color ggp_bg",
    sprintf("set ray_opaque_background, %d", if (transparent) 0 else 1),
    sprintf("set ray_trace_mode, %d", if (outline) 1 else 0),
    "set ray_trace_gain, 0.08",
    sprintf("set ray_shadows, %d", if (shadows) 1 else 0),
    "set antialias, 2",
    "set specular, 0.2",
    "set ambient, 0.35",
    "set depth_cue, 1",
    sprintf("set fog, %.4g", depth$fog),
    sprintf("set fog_start, %.4g", depth$fog_start),
    "set orthoscopic, 1",
    sprintf("viewport %d, %d", as.integer(width), as.integer(height)),
    pymol_view(meta, width / height, fit, depth)
  )
  lines
}

#' @rdname pymol_save
#' @export
pymol_executable <- function() {
  getOption("ggprotein3d.pymol", unname(Sys.which("pymol")))
}

# The colour a backbone layer paints each row of its data, as ggplot2 would:
# `colour`; `scaled`, whether a scale gives it, residue by residue, and not a
# constant or the data; `level`, the discrete value or constant it is, and
# `label`, what a key calls that; `value`, what a continuous scale read it from;
# and `outside`, whether it is outside the scale's limits, where `level` and
# `value` are NA
layer_colours <- function(plot, layer, built, data) {
  n <- nrow(data)
  m <- layer_aes(plot, layer, "colour")
  scale <- built$plot$scales$get_scales("colour")
  values <- if (is.null(m)) {
    I(layer$aes_params$colour %||% GeomBackbone$default_aes$colour)
  } else if (rlang::is_quosure(m)) {
    rlang::eval_tidy(m, data)
  } else {
    m
  }
  literal <- inherits(values, "AsIs") || is.null(scale)
  identity <- inherits(scale, c("ScaleDiscreteIdentity", "ScaleContinuousIdentity"))
  scaled <- !literal && !identity && length(values) > 1
  values <- rep_len(values, n)
  label <- rep(NA_character_, n)
  value <- rep(NA_real_, n)
  outside <- rep(FALSE, n)
  if (literal) {
    colour <- as.character(values)
    level <- label <- colour
  } else if (inherits(scale, "ScaleDiscrete")) {
    colour <- scale$map(values)
    if (identity) {
      level <- label <- as.character(colour)
    } else {
      limits <- scale$get_limits()
      at <- match(as.character(values), as.character(limits), incomparables = NA)
      level <- as.character(limits)[at]
      label <- as.character(scale$get_labels(limits))[at]
      outside <- is.na(at) & !is.na(values)
    }
  } else {
    along <- suppressWarnings(scale$get_transformation()$transform(values))
    colour <- scale$map(along)
    level <- label
    value <- as.numeric(values)
    # which JSON cannot carry
    value[is.infinite(value)] <- NA
    # a value the transformation has none for, a negative's log, is outside too
    outside <- censored_values(scale, values) | is.na(along) & !is.na(values)
    value[outside] <- NA
  }
  data.frame(colour = hex(colour), scaled = rep(scaled, n), level = level, label = label, value = value, outside = outside)
}

# The alpha a backbone layer draws each row of its data with, to a twentieth,
# since the script sets each value's residues apart
layer_alpha <- function(plot, layer, built, data) {
  m <- layer_aes(plot, layer, "alpha")
  scale <- built$plot$scales$get_scales("alpha")
  values <- if (is.null(m)) layer$aes_params$alpha else if (rlang::is_quosure(m)) rlang::eval_tidy(m, data) else m
  if (!is.null(m) && !is.null(scale) && !inherits(values, "AsIs")) {
    if (inherits(scale, "ScaleContinuous")) values <- scale$get_transformation()$transform(values)
    values <- scale$map(values)
  }
  values <- rep_len(as.numeric(values %||% 1), nrow(data))
  ifelse(is.na(values), 1, round(values * 20) / 20)
}

# Each polymer residue the plot's backbones draw, once, as the last layer that
# draws it does: its place, which of the plot's structures it is of, by
# number, and its layer_colours() and alpha; NULL for a plot with no backbone
backbone_residues <- function(plot, built = ggplot2::ggplot_build(plot)) {
  meta <- attr(plot$data, "protein3d")
  out <- lapply(plot$layers, function(layer) {
    if (!inherits(layer$geom, "GeomBackbone")) return(NULL)
    data <- layer$layer_data(plot$data)
    data$.alpha <- layer_alpha(plot, layer, built, data)
    colours <- layer_colours(plot, layer, built, data)
    keep <- which(data$polymer & !is.na(colours$colour))
    cbind(
      structure = structure_number(data, meta)[keep],
      data[keep, c("chain", "residue", "ins_code", "x", "y", "z")],
      protein_pos = (data$protein_pos %||% rep(NA_integer_, nrow(data)))[keep],
      alpha = data$.alpha[keep],
      colours[keep, ]
    )
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  if (!nrow(out)) {
    stop("the plot's geom_backbone() draws no residues: its data is empty, or no residue has a colour",
      call. = FALSE)
  }
  out[!duplicated(residue_key(out), fromLast = TRUE), ]
}

residue_key <- function(d) paste(d$structure %||% 1L, d$chain, d$residue, d$ins_code)

# The residues the 3D renders draw and frame alone, of backbone_residues():
# those of a plot of several structures always, and of one structure where its
# backbones leave polymer residues out, such as an asymmetric unit's second
# copy or a model's disordered tail. NULL where the render draws the whole
# structure
drawn_alone <- function(residues, meta) {
  if (is.null(residues) || length(meta$others)) return(residues)
  r <- meta$structure$residues
  if (all(residue_key(r[r$polymer, ]) %in% residue_key(residues))) NULL else residues
}

# The move superpose() made, as PyMOL applies one: a homogeneous matrix,
# row by row
pml_transform <- function(structure, object) {
  t <- structure$transform
  if (is.null(t)) return(NULL)
  m <- rbind(cbind(t$rotation, t$translation), c(0, 0, 0, 1))
  sprintf("/cmd.transform_selection('%s', [%s], homogenous=1)", object,
    paste(format(as.vector(t(m)), digits = 10), collapse = ", "))
}

residue_ids <- function(rows) {
  ids <- paste0(rows$residue, rows$ins_code)
  gsub("-", "\\\\-", ids)
}

new_palette <- function() {
  seen <- character()
  list(
    name = function(col) {
      col <- toupper(hex(col))
      k <- match(col, seen)
      if (is.na(k)) {
        seen <<- c(seen, col)
        k <- length(seen)
      }
      sprintf("ggp%d", k)
    },
    definitions = function() {
      if (!length(seen)) return(character())
      rgb <- grDevices::col2rgb(seen) / 255
      sprintf("set_color ggp%d, [%.4f, %.4f, %.4f]", seq_along(seen), rgb[1, ], rgb[2, ], rgb[3, ])
    }
  )
}

pml_string <- function(x) paste0('"', gsub('"', "'", x, fixed = TRUE), '"')

# A Python string literal, for a path in a `/cmd.` line
py_string <- function(x) as.character(jsonlite::toJSON(x, auto_unbox = TRUE))

# a blank chain id, which a PDB file may have, is PyMOL's ""
pml_chain <- function(chain) if (nzchar(trimws(chain))) chain else '""'

# a site of the object s, the plot's first structure, or of the object named
pml_site <- function(site, object = "s") {
  p <- parse_sites(site)
  sprintf("(%s and chain %s and resi %s)", object, vapply(p$chain, pml_chain, ""),
    gsub("-", "\\\\-", paste0(p$residue, p$ins_code)))
}

# PyMOL's view: the model-to-camera rotation in column-major order, the
# camera's place relative to the origin of rotation, that origin, the clip
# planes and the projection
pymol_view <- function(meta, aspect, f, depth) {
  v <- meta$view
  half <- pymol_half(f, aspect)
  fov <- 20 * pi / 180
  dist <- half / tan(fov / 2)
  view <- c(
    as.vector(v$rotation),
    0, 0, -dist,
    f$target,
    dist - depth$front, dist + depth$back,
    1
  )
  sprintf("set_view (%s)", paste(format(view, digits = 8), collapse = ", "))
}

# The clip planes, in angstroms before and behind the target, and the fog
# that fades the structure between them as geom_backbone() does: PyMOL's fog
# runs from `fog_start` of the way between the planes to its full strength at
# the back one, and the plot's from FOG_START of the structure's own depth to
# `fog` at its back
pymol_depth <- function(plot, fit, fog) {
  z <- range(plot$data$depth)
  front <- max(1.2 * fit$radius, z[2] + 5)
  back <- 5 - z[1]
  fades <- max((1 - FOG_START) * diff(z), 1e-6)
  list(
    front = front, back = back,
    fog = fog * (fades + 5) / fades,
    fog_start = (front - z[2] + FOG_START * diff(z)) / (front + back)
  )
}

# An argument of geom_backbone(), as the plot's first backbone draws it
plot_look <- function(plot, name) {
  backbones <- Filter(function(layer) inherits(layer$geom, "GeomBackbone"), plot$layers)
  (if (length(backbones)) backbones[[1]]$geom_params[[name]]) %||% cartoon_look()[[name]]
}

# The theme a plot is drawn under, its own over the session's
plot_theme <- function(plot) ggplot2::theme_get() + plot$theme

# Half the render's height, in angstroms: the fit's, with a margin
pymol_half <- function(fit, aspect) max(fit$half[2], fit$half[1] / aspect) * 1.08

# PyMOL's van der Waals radius for carbon, which a CA's sphere scales
CARBON_VDW <- 1.7
