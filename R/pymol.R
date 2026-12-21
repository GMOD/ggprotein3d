#' Render a ggprotein plot with PyMOL
#'
#' Compiles a [ggprotein()] plot into a PyMOL script and ray-traces it: the
#' structure as a cartoon in the plot's own colors, residue by residue, each
#' `geom_residue()` as a sphere on the residue's CA (a ligand's atoms all
#' drawn as spheres) or as sticks, each `geom_residue_label()` as a
#' label, each `geom_distance()` as a dashed distance, seen from the plot's
#' [protein_view()]. Ligands show as sticks and ions as spheres, as PyMOL
#' shows them.
#'
#' `pymol_save()` needs PyMOL, open-source or incentive: `pip install
#' pymol-open-source` puts a `pymol` on the path, and `pymol =` names one
#' elsewhere. PyMOL renders headless, with no display or GPU.
#'
#' @param plot A [ggprotein()] plot.
#' @param file The PNG to write.
#' @param width,height Image size, px.
#' @param dpi Resolution written into the PNG.
#' @param outline Black outlines, as PyMOL's `ray_trace_mode 1` draws them;
#'   `FALSE` for its plain shaded look.
#' @param shadows Cast shadows.
#' @param fog How far the back of the structure fades into the background, 0
#'   to 1, as [geom_backbone()]'s `fog`.
#' @param surface A translucent surface over the polymer: `FALSE`, or its
#'   transparency, 0 to 1.
#' @param transparent A transparent background.
#' @param background The background color.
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
                       outline = TRUE, shadows = FALSE, fog = 0.35,
                       surface = FALSE, transparent = FALSE,
                       background = "white", pymol = pymol_executable()) {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("pymol_save() takes a ggprotein() plot", call. = FALSE)
  if (!nzchar(pymol)) {
    stop("pymol_save() needs PyMOL: `pip install pymol-open-source`, ",
      "or name its executable with pymol =", call. = FALSE)
  }
  dir <- tempfile("ggprotein3d-pymol")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ext <- if (meta$structure$format == "pdb") "pdb" else "cif"
  structure_file <- file.path(dir, paste0("structure.", ext))
  writeLines(meta$structure$text, structure_file, useBytes = TRUE)
  out <- normalizePath(file, mustWork = FALSE)
  script <- pymol_script(plot,
    structure_file = structure_file, width = width, height = height,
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
  invisible(file)
}

#' @rdname pymol_save
#' @param structure_file The structure file the script loads.
#' @export
pymol_script <- function(plot, structure_file, width = 2000, height = 1500,
                         outline = TRUE, shadows = FALSE, fog = 0.35,
                         surface = FALSE, transparent = FALSE,
                         background = "white") {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("pymol_script() takes a ggprotein() plot", call. = FALSE)
  spec <- protein3d_spec(plot)
  colours <- residue_colours(plot)
  palette <- new_palette()
  lines <- c(
    "# written by ggprotein3d::pymol_script()",
    sprintf("/cmd.load(%s, 's')", py_string(normalizePath(structure_file, mustWork = FALSE))),
    "remove solvent",
    "hide everything",
    "show cartoon, s and polymer",
    "set cartoon_fancy_helices, 1",
    "set cartoon_side_chain_helper, 1",
    "set cartoon_ring_mode, 3",
    "show sticks, s and organic",
    "show spheres, s and inorganic",
    "set sphere_scale, 0.6, s and inorganic",
    "util.cbag s and organic",
    "color grey50, s and inorganic"
  )
  # the cartoon, residue by residue, in the plot's colors
  if (!is.null(colours)) {
    lines <- c(lines, "color grey80, s and polymer")
    for (col in unique(colours$colour)) {
      rows <- colours[colours$colour == col, ]
      name <- palette$name(col)
      for (ch in unique(rows$chain)) {
        ids <- residue_ids(rows[rows$chain == ch, ])
        for (chunk in split(ids, ceiling(seq_along(ids) / 200))) {
          lines <- c(lines, sprintf("color %s, s and chain %s and resi %s and polymer",
            name, pml_chain(ch), paste(chunk, collapse = "+")))
        }
      }
    }
  } else {
    value <- spec$encoding$color$value %||% "#7A8BA3"
    lines <- c(lines, sprintf("color %s, s and polymer", palette$name(value)))
  }
  if (!isFALSE(surface)) {
    lines <- c(lines, "show surface, s and polymer",
      sprintf("set transparency, %g", if (is.numeric(surface)) surface else 0.6))
  }
  # marks: spheres, sticks and labels on their sites
  for (i in seq_along(spec$marks)) {
    m <- spec$marks[[i]]
    sel <- pml_site(m$site)
    col <- palette$name(m$encoding$color$value)
    if (identical(m$mark, "text")) {
      lines <- c(lines, sprintf("label first (%s and (name CA or name C4' or not polymer)), %s",
        sel, pml_string(m$encoding$text$value)))
    } else if (identical(m$mark, "stick")) {
      lines <- c(lines, sprintf("show sticks, %s", sel), sprintf("color %s, %s and elem C", col, sel))
    } else {
      # a residue as one sphere on its CA, as the plot draws it; a ligand
      # whole
      anchor <- sprintf("(%s and (name CA or name C4' or not polymer))", sel)
      size <- m$encoding$size$value %||% 1
      lines <- c(lines,
        sprintf("show spheres, %s", anchor), sprintf("color %s, %s", col, anchor),
        sprintf("set sphere_scale, %g, %s and polymer", 1.1 * size, anchor),
        sprintf("set sphere_scale, %g, %s and not polymer", 0.45 * size, anchor)
      )
    }
  }
  lines <- c(lines,
    "set label_size, -2.2",
    "set label_color, black",
    "set label_font_id, 7",
    "set label_outline_color, white",
    "set label_position, (0, 3, 8)",
    "set float_labels, 1"
  )
  for (i in seq_along(spec$distances)) {
    d <- spec$distances[[i]]
    lines <- c(lines,
      sprintf("distance d%d, %s and (name CA or name C4'), %s and (name CA or name C4')",
        i, pml_site(d$a), pml_site(d$b)),
      sprintf("color %s, d%d", palette$name(d$encoding$color$value), i)
    )
  }
  if (length(spec$distances)) {
    lines <- c(lines, "set dash_gap, 0.4", "set dash_radius, 0.08", "set label_distance_digits, 1")
  }
  bg <- grDevices::col2rgb(background) / 255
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
    sprintf("set fog_start, %g", 1 - fog),
    "set orthoscopic, 1",
    sprintf("viewport %d, %d", as.integer(width), as.integer(height)),
    pymol_view(meta, width / height)
  )
  lines
}

#' @rdname pymol_save
#' @export
pymol_executable <- function() {
  getOption("ggprotein3d.pymol", unname(Sys.which("pymol")))
}

# Each polymer residue's color in the plot's backbone layer, or NULL when
# the backbone takes one constant color
residue_colours <- function(plot) {
  for (layer in plot$layers) {
    if (!inherits(layer$geom, "GeomBackbone")) next
    m <- layer_aes(plot, layer, "colour")
    if (is.null(m)) return(NULL)
    built <- ggplot2::ggplot_build(plot)
    scale <- built$plot$scales$get_scales("colour")
    data <- layer$layer_data(plot$data)
    values <- rlang::eval_tidy(m, data)
    mapped <- if (inherits(scale, "ScaleDiscrete")) {
      scale$map(values)
    } else {
      scale$map(scale$get_transformation()$transform(values))
    }
    keep <- data$polymer
    return(data.frame(
      chain = data$chain[keep], residue = data$residue[keep],
      ins_code = data$ins_code[keep], colour = hex(mapped[keep])
    ))
  }
  NULL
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

pml_chain <- function(chain) if (nzchar(chain)) chain else '""'

pml_site <- function(site) {
  p <- parse_sites(site)
  sprintf("(s and chain %s and resi %s)", pml_chain(p$chain),
    gsub("-", "\\\\-", paste0(p$residue, p$ins_code)))
}

# PyMOL's view: the model-to-camera rotation in column-major order, the
# camera's place relative to the origin of rotation, that origin, the clip
# planes and the projection
pymol_view <- function(meta, aspect) {
  v <- meta$view
  r <- meta$structure$residues
  xyz <- as.matrix(r[r$polymer, c("x", "y", "z")])
  radius <- sqrt(max(rowSums(sweep(xyz, 2, v$center)^2)))
  # fit the structure's extent on the page, as the ggplot's panel does
  proj <- sweep(xyz, 2, v$center) %*% t(v$rotation)
  half_w <- max(abs(proj[, 1])) * 1.08
  half_h <- max(abs(proj[, 2])) * 1.08
  half <- max(half_h, half_w / aspect)
  fov <- 20 * pi / 180
  dist <- half / tan(fov / 2)
  view <- c(
    as.vector(v$rotation),
    0, 0, -dist,
    v$center,
    dist - radius * 1.2, dist + radius * 1.2,
    1
  )
  sprintf("set_view (%s)", paste(format(view, digits = 8), collapse = ", "))
}
