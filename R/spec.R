#' Open a ggprotein plot in the protein3d plugin's Mol* view
#'
#' Compiles a [ggprotein()] plot into a JBrowse session spec for the protein3d
#' plugin's ProteinView, and opens it in JBrowse Web: the same figure in 3D,
#' with Mol*'s cartoon, rotation and hover, and the alignment of the
#' structure to the protein under it.
#'
#' What carries over:
#' - `geom_backbone()`'s colour becomes the view's `encoding.color`: a
#'   continuous scale a `linear` (or `log`) ramp sampled from the scale's own
#'   colors between its limits, a binned scale a `threshold` scale at its
#'   breaks, a discrete scale an `ordinal` scale of its levels, colors and
#'   labels, and the scale's name the legend title. A column the plugin does
#'   not compute itself goes over as a `transform` lookup keyed by protein
#'   position, so only the mapped protein's residues take it; `chain`,
#'   `plddt`, `b_factor` and `residue_name` are read by the plugin on every
#'   chain. A constant colour is a constant color. Several backbone layers
#'   become one coloring, each residue in the last layer's color that draws
#'   it, by chain where each chain has one color and else by protein position.
#' - each `geom_residue()` row becomes the sphere or stick mark it is in the
#'   plot, in its resolved color and relative size, named in the key by its
#'   discrete fill's label
#' - each `geom_residue_label()` row becomes a text mark
#' - each `geom_distance()` becomes a distance measurement
#' - the [protein_view()] becomes the camera, so the 3D view opens at the
#'   plot's angle
#'
#' Other layers draw only in the 2D plot, and so does a backbone's `alpha`,
#' which the plugin's cartoon has no setting for; [pymol_save()] draws it.
#'
#' @param plot A [ggprotein()] plot.
#' @param config The JBrowse config to open the view in. The default, UCSC's
#'   hg38 on jbrowse.org, loads the protein3d plugin; the structure itself
#'   does not need its assembly.
#' @param host The JBrowse Web to open.
#' @param surface Draw a translucent molecular surface, colored as the
#'   cartoon is: `FALSE`, `TRUE`, or an opacity from 0 to 1.
#' @param silhouettes,occlusion Mol*'s outline and ambient occlusion.
#' @param show_alignment Show the alignment panel under the structure.
#' @param height Height of the view, px.
#' @param ... `protein3d_url()`: the arguments of `protein3d_spec()`.
#' @return `protein3d_spec()`: the ProteinView entry, a list.
#'   `protein3d_url()`: the JBrowse Web link, its parameters in the URL
#'   fragment, which no server reads, so a long spec or a structure carried
#'   inline cannot exceed a server's URL limit. `protein3d()`: an htmlwidget
#'   showing that link, for the RStudio viewer, R Markdown, Quarto and Shiny;
#'   `utils::browseURL(protein3d_url(p))` opens it in a browser instead.
#' @export
#' @examples
#' s <- read_structure(system.file("extdata", "AF-P04637-F1.cif.gz", package = "ggprotein3d"))
#' p <- ggprotein(s) +
#'   geom_backbone(ggplot2::aes(colour = plddt)) +
#'   ggplot2::scale_colour_viridis_c(name = "pLDDT") +
#'   geom_residue(data = data.frame(residue = c(175, 248, 273)))
#' str(protein3d_spec(p), max.level = 1)
#' \dontrun{
#' protein3d(p)
#' }
protein3d <- function(plot, config = "/ucsc/hg38/config.json",
                      host = "https://jbrowse.org/code/jb2/main/",
                      surface = FALSE, silhouettes = TRUE, occlusion = FALSE,
                      show_alignment = TRUE, height = 650) {
  url <- protein3d_url(plot, config = config, host = host, surface = surface,
    silhouettes = silhouettes, occlusion = occlusion,
    show_alignment = show_alignment, height = height)
  htmlwidgets::createWidget(
    "protein3d", list(url = url),
    sizingPolicy = htmlwidgets::sizingPolicy(
      defaultWidth = "100%", defaultHeight = height + 150,
      viewer.fill = TRUE, browser.fill = TRUE, padding = 0
    ),
    package = "ggprotein3d"
  )
}

#' @rdname protein3d
#' @export
protein3d_url <- function(plot, config = "/ucsc/hg38/config.json",
                          host = "https://jbrowse.org/code/jb2/main/", ...) {
  view_url(protein3d_spec(plot, ...), config, host)
}

view_url <- function(view, config, host) {
  spec <- jsonlite::toJSON(list(views = list(view)), auto_unbox = TRUE,
    null = "null", digits = NA)
  paste0(
    host, "#config=", utils::URLencode(config, reserved = TRUE),
    "&session=spec-", utils::URLencode(as.character(spec), reserved = TRUE)
  )
}

#' @rdname protein3d
#' @export
protein3d_spec <- function(plot, surface = FALSE, silhouettes = TRUE,
                           occlusion = FALSE, show_alignment = TRUE,
                           height = 650) {
  drop_private(plot_view(plot, surface = surface, silhouettes = silhouettes,
    occlusion = occlusion, show_alignment = show_alignment, height = height))
}

# protein3d_spec()'s view of a plot and its `built` form, with what PyMOL draws and the plugin's schema has
# no field for: a label's offset (.offset), a stick's radius (.radius) and its residue's depth toward the
# viewer (.depth), and whether a distance is written (.label), and the
# drawing's `alpha` (.alpha). pymol_script() reads them; protein3d_spec() drops
# them. pymol_script() colours residue by residue, and leaves out the view's
# color channel with `encode`
plot_view <- function(plot, built = ggplot2::ggplot_build(plot), surface = FALSE, silhouettes = TRUE,
                      occlusion = FALSE, show_alignment = TRUE, height = 650,
                      encode = TRUE) {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("protein3d() takes a ggprotein() plot", call. = FALSE)
  residues <- backbone_residues(plot, built)
  view <- list(
    type = "ProteinView",
    height = height,
    showAlignment = show_alignment,
    structures = c(list(structure_entry(meta)), unname(lapply(meta$others, structure_entry, protein = meta$mapping$protein)))
  )
  backbones <- Filter(function(layer) inherits(layer$geom, "GeomBackbone"), plot$layers)
  if (encode && length(backbones)) {
    enc <- if (length(backbones) == 1 && has_scale(plot, backbones[[1]], built)) {
      backbone_color(plot, backbones[[1]], built, meta)
    } else {
      layered_color(built, meta, residues)
    }
    view$encoding <- list(color = enc$color)
    if (!is.null(enc$transform)) view$transform <- list(enc$transform)
  }
  marks <- list()
  distances <- list()
  cartoon <- unlist(lapply(built$data[vapply(plot$layers, function(l) inherits(l$geom, "GeomBackbone"), NA)], panel_residue))
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    geom <- layer$geom
    # a layer without the facets' column is in every panel, and here once
    data <- built$data[[i]]
    data <- data[!duplicated(data[setdiff(names(data), c("PANEL", "group"))]), , drop = FALSE]
    if (inherits(geom, "GeomResidue")) {
      marks <- c(marks, residue_marks(data, layer, built, cartoon))
    } else if (inherits(geom, "GeomResidueLabel")) {
      marks <- c(marks, label_marks(data, layer))
    } else if (inherits(geom, "GeomDistance")) {
      written <- !isFALSE(layer$geom_params$label)
      distances <- c(distances, lapply(strsplit(data$site, "|", fixed = TRUE), function(ab) {
        list(a = ab[1], b = ab[2], encoding = list(color = list(value = hex(data$colour[1]))),
          .label = written)
      }))
    }
  }
  unnamed <- function(site) grepl("^\\s*:", site)
  dropped <- vapply(marks, function(m) unnamed(m$site), NA)
  dropped_d <- vapply(distances, function(d) unnamed(d$a) || unnamed(d$b), NA)
  if (any(dropped) || any(dropped_d)) {
    warning("the 3D view cannot name a residue of a chain without an id, so ",
      sum(dropped) + sum(dropped_d), " mark(s) and distance(s) are left out of it", call. = FALSE)
    marks <- marks[!dropped]
    distances <- distances[!dropped_d]
  }
  if (length(marks)) view$marks <- marks
  if (length(distances)) view$distances <- distances
  if (!isFALSE(surface)) {
    view$surface <- list(show = TRUE)
    if (is.numeric(surface)) view$surface$encoding <- list(opacity = list(value = surface))
  }
  view$silhouettes <- list(show = isTRUE(silhouettes))
  view$occlusion <- list(show = isTRUE(occlusion))
  drawn <- drawn_alone(residues, meta)
  if (!is.null(drawn)) {
    # each structure draws the chains the plot's backbones do
    parts <- c(list(meta$structure), lapply(meta$others, `[[`, "structure"))
    for (k in seq_along(parts)) {
      chains <- unique(drawn$chain[drawn$structure == k])
      r <- parts[[k]]$residues
      if (length(chains) && !all(unique(r$chain[r$polymer]) %in% chains)) {
        view$structures[[k]]$chains <- as.list(chains)
      }
      view$structures[[k]]$filter <- residue_filter(
        drawn[drawn$structure == k, ], r[r$polymer & r$chain %in% chains, ]
      )
    }
  }
  view$camera <- view_camera(meta, drawn)
  view$.alpha <- unique(residues$alpha)
  view
}

drop_private <- function(view) {
  if (any(view$.alpha < 1)) {
    warning("the 3D view draws the backbone opaque: its cartoon takes no alpha", call. = FALSE)
  }
  strip <- function(x) x[!startsWith(names(x), ".")]
  view <- strip(view)
  if (!is.null(view$marks)) view$marks <- lapply(view$marks, strip)
  if (!is.null(view$distances)) view$distances <- lapply(view$distances, strip)
  view
}

# The structure filter that keeps the residues a plot draws of the chains it
# draws, where they are a stretch or a set of author numbers every chain
# shares; NULL where every residue draws, or no one filter says which
residue_filter <- function(drawn, polymer) {
  if (!nrow(drawn) || nrow(drawn) >= nrow(polymer)) return(NULL)
  per_chain <- split(drawn$residue, drawn$chain)
  numbers <- sort(unique(drawn$residue))
  if (!all(vapply(per_chain, function(n) setequal(n, numbers), NA))) return(NULL)
  inside <- polymer$residue >= min(numbers) & polymer$residue <= max(numbers)
  if (all(polymer$residue[inside] %in% numbers)) {
    return(list(list(field = "residue", gte = min(numbers), lte = max(numbers))))
  }
  list(list(field = "residue", oneOf = as.list(numbers)))
}

# `protein` is the first structure's protein, which the view superposes
# every structure through
structure_entry <- function(meta, protein = NULL) {
  s <- meta$structure
  m <- meta$mapping
  entry <- if (s$remote) {
    list(url = s$source)
  } else {
    list(data = s$text, fileName = basename(s$source))
  }
  if (!is.null(m)) {
    entry$userProvidedTranscriptSequence <- protein %||% m$protein
    if (s$format == "mmcif") entry$mappedEntityId <- m$entity
  }
  entry
}

# The plugin's own residue fields, read on every chain with no lookup
PLUGIN_FIELDS <- c(
  chain = "chain", plddt = "plddt", b_factor = "bFactor",
  residue_name = "residueName"
)

hex <- function(col) {
  rgb <- grDevices::col2rgb(col, alpha = TRUE)
  out <- grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ], maxColorValue = 255)
  out[is.na(col)] <- NA
  out
}

layer_aes <- function(plot, layer, name) {
  m <- layer$mapping[[name]]
  if (is.null(m) && isTRUE(layer$inherit.aes)) m <- plot$mapping[[name]]
  m
}

# Whether a scale colours a layer residue by residue, and not a constant or
# colours the data names
has_scale <- function(plot, layer, built) {
  m <- layer_aes(plot, layer, "colour")
  scale <- built$plot$scales$get_scales("colour")
  if (!rlang::is_quosure(m) || is.null(scale)) return(FALSE)
  if (inherits(scale, c("ScaleDiscreteIdentity", "ScaleContinuousIdentity"))) return(FALSE)
  values <- rlang::eval_tidy(m, layer$layer_data(plot$data))
  length(values) > 1 && !inherits(values, "AsIs")
}

colour_title <- function(built) {
  scale <- built$plot$scales$get_scales("colour")
  title <- scale$name
  if (is.null(title) || inherits(title, "waiver")) title <- built$plot$labels$colour
  if (is.function(title) || inherits(title, "waiver")) NULL else title
}

# The coloring of backbones no one scale colours, from the colour each residue
# is drawn in (backbone_residues()): the view has one color channel. One
# colour is a constant, and one to a chain a scale of the chains. Any other
# goes over by protein position, as backbone_color()'s lookups do: a
# continuous scale's residues by their values and the rest as its missing
# ones, or each colour a category.
layered_color <- function(built, meta, residues) {
  if (!nrow(residues)) return(list(color = list(value = "#7A8BA3")))
  one <- function(x) length(unique(x)) == 1
  if (one(residues$colour)) return(list(color = list(value = residues$colour[1])))
  first <- residues[!duplicated(residues$chain), ]
  if (!length(meta$others) && all(tapply(residues$colour, residues$chain, one))) {
    return(list(color = list(field = "chain", scale = list(
      type = "ordinal", domain = as.list(first$chain), range = as.list(first$colour)
    ))))
  }
  if (is.null(meta$mapping)) {
    stop("backbones in colours other than one to a chain reach the 3D view by ",
      "protein position, and this plot has no protein mapping", call. = FALSE)
  }
  here <- residues$structure == 1 & residues$chain == meta$mapping$chain & !is.na(residues$protein_pos)
  at <- residues[here, ]
  scaled <- !is.na(at$value)
  if (any(scaled)) {
    color <- c(
      scale_spec(built$plot$scales$get_scales("colour")),
      list(legend = drop_null(list(title = colour_title(built))))
    )
    values <- at$value
  } else {
    kinds <- at[!duplicated(at$colour), ]
    color <- list(scale = list(
      type = "ordinal", domain = as.list(kinds$colour), range = as.list(kinds$colour),
      names = as.list(ifelse(is.na(kinds$label), kinds$colour, kinds$label))
    ))
    values <- at$colour
    scaled[] <- TRUE
  }
  # every residue the lookup gives no value takes one colour
  copy <- match(residues$protein_pos, at$protein_pos, incomparables = NA)
  missed <- residues$colour[ifelse(is.na(copy), TRUE, !scaled[copy])]
  if (length(missed)) color$scale$invalid <- names(which.max(table(missed)))
  if (length(unique(missed)) > 1 || any(residues$colour != at$colour[copy], na.rm = TRUE)) {
    warning("the 3D view colours a residue by its protein position, so some that the plot's ",
      "backbones colour apart from their copies, or off the mapped protein, take another colour there",
      call. = FALSE)
  }
  list(
    color = c(list(field = "backbone"), color),
    transform = list(type = "lookup", as = "backbone",
      from = list(values = as.list(stats::setNames(values[scaled], at$protein_pos[scaled]))))
  )
}

# The coloring of the plot's one backbone layer by its scale
backbone_color <- function(plot, layer, built, meta) {
  m <- layer_aes(plot, layer, "colour")
  scale <- built$plot$scales$get_scales("colour")
  title <- colour_title(built)
  expr <- rlang::quo_get_expr(m)
  column <- if (rlang::is_symbol(expr)) {
    rlang::as_string(expr)
  } else if (rlang::is_call(expr, "$") && identical(expr[[2]], quote(.data))) {
    rlang::as_string(expr[[3]])
  }
  color <- c(scale_spec(scale), list(legend = drop_null(list(title = title))))
  # the view keys each structure by an id it deals in the order the spec
  # lists them, so a scale with no domain takes the plot's colors and labels
  # in the plot's order of structures
  if (identical(column, "structure") && length(meta$structures) > 1) {
    if (inherits(scale, "ScaleDiscrete")) {
      ids <- meta$structures
      return(list(color = list(field = "structure", scale = list(
        type = "ordinal",
        range = as.list(hex(scale$map(ids))),
        names = as.list(as.character(scale$get_labels(ids)))
      ), legend = color$legend)))
    }
    return(list(color = list(field = "structure", legend = color$legend)))
  }
  # a value by protein position is the first structure's, which the view
  # paints on every structure of that protein
  data <- reference_residues(layer$layer_data(plot$data))
  values <- rlang::eval_tidy(m, data)
  # ggplot2 paints a value outside a continuous scale's limits na.value,
  # where the plugin's ramp clamps it to an end; such a column goes over by
  # lookup, its censored values missing, which the plugin paints invalid
  censored <- censored_values(scale, values)
  if (!is.null(column) && column %in% names(PLUGIN_FIELDS) &&
    !(column == "plddt" && !meta$structure$plddt) &&
    (!any(censored) || is.null(meta$mapping))) {
    if (any(censored)) {
      warning("values outside the colour limits take the ramp's end colours in 3D, ",
        "and na.value in the plot", call. = FALSE)
    }
    return(list(color = c(list(field = unname(PLUGIN_FIELDS[column])), color)))
  }
  if (is.null(meta$mapping)) {
    stop("a backbone colour other than chain, plddt, b_factor or residue_name ",
      "reaches the 3D view by protein position, and this plot has no protein mapping",
      call. = FALSE)
  }
  values[censored] <- NA
  keep <- !is.na(data$protein_pos) & data$chain == meta$mapping$chain & !is.na(values)
  vals <- values[keep]
  if (!is.numeric(vals)) vals <- as.character(vals)
  field <- column %||% "value"
  lookup <- list(
    type = "lookup",
    from = list(values = as.list(stats::setNames(vals, data$protein_pos[keep]))),
    as = field
  )
  list(color = c(list(field = field), color), transform = lookup)
}

censored_values <- function(scale, values) {
  out <- rep(FALSE, length(values))
  if (!inherits(scale, "ScaleContinuous") || !is.numeric(values)) return(out)
  lim <- scale$get_limits()
  probe <- lim[2] + abs(diff(lim)) + 1
  if (!is.na(scale$oob(probe, range = lim))) return(out)
  t <- scale$get_transformation()$transform(values)
  !is.na(t) & (t < min(lim) | t > max(lim))
}

drop_null <- function(x) x[!vapply(x, is.null, NA)]

# The plugin's log ramp is log10's, which spaces colours as any log does
LOG_TRANSFORMS <- c("log-10", "log-2", "log-2.718282", "log-e", "log")

# A ggplot2 colour scale as the plugin's Vega-Lite scale
scale_spec <- function(scale) {
  if (is.null(scale)) return(list())
  na <- scale$na.value
  invalid <- if (!is.null(na) && !is.na(na)) hex(na)
  trans <- if (inherits(scale, "ScaleContinuous") || inherits(scale, "ScaleBinned")) {
    scale$get_transformation()
  }
  if (inherits(scale, "ScaleBinned")) {
    lim <- scale$get_limits()
    breaks <- scale$get_breaks()
    breaks <- sort(breaks[!is.na(breaks) & breaks > min(lim) & breaks < max(lim)])
    edges <- c(min(lim), breaks, max(lim))
    mids <- (edges[-1] + edges[-length(edges)]) / 2
    cuts <- trans$inverse(breaks)
    cols <- hex(scale$map(mids))
    if (!length(breaks)) {
      return(list(scale = drop_null(list(
        type = "linear", domainMin = trans$inverse(lim[1]), domainMax = trans$inverse(lim[2]),
        range = as.list(rep(cols, 2)), invalid = invalid
      ))))
    }
    labels <- as.character(scale$get_labels(breaks))
    if (length(cuts) > 1 && cuts[1] > cuts[2]) {
      stop("protein3d() cannot carry a reversed binned scale to the 3D view", call. = FALSE)
    }
    # ggplot2's bins close on the right, (50, 70], and the plugin's
    # thresholds on the left, [50, 70); a cut a hair above each break puts a
    # value on the break in the bin below, as the plot does
    nudged <- cuts + pmax(abs(cuts), 1) * 1e-9
    names <- c(
      paste("\u2264", labels[1]),
      if (length(labels) > 1) paste(labels[-length(labels)], "\u2013", labels[-1]),
      paste(">", labels[length(labels)])
    )
    return(list(scale = drop_null(list(
      type = "threshold", domain = as.list(nudged), range = as.list(cols),
      names = as.list(names), invalid = invalid
    ))))
  }
  if (inherits(scale, "ScaleContinuous")) {
    ends <- sort(trans$inverse(scale$get_limits()))
    if (trans$name %in% LOG_TRANSFORMS) {
      type <- "log"
      at <- trans$inverse(seq(trans$transform(ends[1]), trans$transform(ends[2]), length.out = 9))
    } else {
      # the plugin's linear ramp spaces its colours evenly in the data, so a
      # transformed scale's are sampled finely enough to follow its curve
      type <- "linear"
      at <- seq(ends[1], ends[2], length.out = if (trans$name == "identity") 9 else 33)
    }
    return(list(scale = drop_null(list(
      type = type, domainMin = ends[1], domainMax = ends[2],
      range = as.list(hex(scale$map(trans$transform(at)))), invalid = invalid
    ))))
  }
  lim <- scale$get_limits()
  lim <- lim[!is.na(lim)]
  labels <- scale$get_labels(lim)
  list(scale = drop_null(list(
    type = "ordinal", domain = as.list(as.character(lim)),
    range = as.list(hex(scale$map(lim))),
    names = if (!identical(as.character(labels), as.character(lim))) as.list(as.character(labels)),
    invalid = invalid
  )))
}


# A discrete fill scale's label for each resolved color, for a mark's
# entry in the view's key
colour_names <- function(built, colours, aesthetic = "fill") {
  scale <- built$plot$scales$get_scales(aesthetic)
  if (is.null(scale) || !inherits(scale, "ScaleDiscrete")) return(rep(NA_character_, length(colours)))
  lim <- scale$get_limits()
  lim <- lim[!is.na(lim)]
  labels <- as.character(scale$get_labels(lim))
  labels[match(hex(colours), hex(scale$map(lim)))]
}

# `cartoon` is the residues the plot's backbones draw (panel_residue())
residue_marks <- function(data, layer, built, cartoon) {
  if (!nrow(data)) return(list())
  mark <- rep(layer$geom_params$mark %||% "sphere", nrow(data))
  if (!is.null(data$sticks)) {
    # one with no bonds but those the cartoon stands for is a sphere, as
    # settle_sticks() makes it
    bare <- vapply(data$sticks, function(h) all(h[, "trace"] == 1), NA)
    mark[lengths(data$sticks) == 0 | bare & panel_residue(data) %in% cartoon] <- "sphere"
  }
  names <- if (!is.null(layer$mapping$fill)) colour_names(built, data$fill) else NA
  names <- rep_len(names, nrow(data))
  # the plugin's size is a multiple of its sphere's own, read as px past 3
  size <- pmin(data$size / GeomResidue$default_aes$size, MAX_MARK_SIZE)
  lapply(seq_len(nrow(data)), function(i) {
    color <- drop_null(list(value = hex(data$fill[i]), name = if (!is.na(names[i])) names[i]))
    enc <- list(color = color)
    if (!isTRUE(all.equal(size[i], 1))) enc$size <- list(value = size[i])
    on_structure(drop_null(list(site = data$site[i], mark = mark[i], encoding = enc,
      .radius = if (mark[i] == "stick") layer$geom_params$stick_radius)), data$structure_index[i])
  })
}

MAX_MARK_SIZE <- 3

label_marks <- function(data, layer) {
  # the plot leaves out a label whose nudge is missing
  data <- data[!is.na(data$nudge_x) & !is.na(data$nudge_y), , drop = FALSE]
  if (!nrow(data)) return(list())
  text <- if (!is.null(data$label) && !all(is.na(data$label))) {
    ifelse(is.na(data$label), data$label_default, as.character(data$label))
  } else {
    data$label_default
  }
  lapply(seq_len(nrow(data)), function(i) {
    on_structure(list(
      site = data$site[i], mark = "text",
      encoding = list(text = list(value = text[i]), color = list(value = hex(data$colour[i]))),
      .offset = c(data$nudge_x[i], data$nudge_y[i]),
      .depth = data$depth[i] %||% 0
    ), data$structure_index[i])
  })
}

# A mark on a plot's second or later structure names it by its 0-based
# index in the view's structures; a mark on the first names none
on_structure <- function(mark, k) {
  if (!is.null(k) && !is.na(k) && k > 1) mark$structure <- k - 1L
  mark
}

# The camera that sees the structure as the plot draws it: the eye on the
# plot's toward-the-viewer axis, its up the plot's vertical, as far back as
# Mol*'s 45 degree field of view needs to fit the structure's widest extent
view_camera <- function(meta, drawn = NULL) {
  v <- meta$view
  f <- view_fit(meta, drawn)
  dist <- max(f$half) * 1.05 / tan(22.5 * pi / 180)
  # The view loads the first structure where its file has it and superposes
  # the rest on that, so a first structure superpose() moved is seen by a
  # camera moved back with it
  back <- meta$structure$transform %||% list(rotation = diag(3), translation = c(0, 0, 0))
  in_file <- function(p) as.list(unname(drop((p - back$translation) %*% back$rotation)))
  list(
    position = in_file(f$target + v$rotation[3, ] * dist),
    target = in_file(f$target),
    up = as.list(unname(drop(v$rotation[2, ] %*% back$rotation))),
    mode = "orthographic"
  )
}

# `drawn` is the residues the plot's backbones draw (drawn_alone()),
# which the camera then frames in the polymer's place.
# What a camera aims at to frame the polymer as the plot frames it: the
# middle of its extent on the page, which is not the centering point when
# protein_view() centered on some chains, and the half width and height of
# that extent
view_fit <- function(meta, drawn = NULL) {
  v <- meta$view
  r <- meta$structure$residues
  xyz <- as.matrix((if (is.null(drawn)) r[r$polymer, ] else drawn)[, c("x", "y", "z")])
  proj <- sweep(xyz, 2, v$center) %*% t(v$rotation)
  lo <- apply(proj[, 1:2, drop = FALSE], 2, min)
  hi <- apply(proj[, 1:2, drop = FALSE], 2, max)
  mid <- (lo + hi) / 2
  list(
    target = v$center + mid[1] * v$rotation[1, ] + mid[2] * v$rotation[2, ],
    half = (hi - lo) / 2,
    radius = sqrt(max(rowSums(proj^2)))
  )
}
