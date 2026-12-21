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
#'   chain. A constant colour is a constant color.
#' - each `geom_residue()` row becomes a sphere (or stick) mark in its
#'   resolved color and relative size, named in the key by its discrete
#'   fill's label
#' - each `geom_residue_label()` row becomes a text mark
#' - each `geom_distance()` becomes a distance measurement
#' - the [protein_view()] becomes the camera, so the 3D view opens at the
#'   plot's angle
#'
#' Other layers draw only in the 2D plot.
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
  view <- protein3d_spec(plot, ...)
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
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("protein3d() takes a ggprotein() plot", call. = FALSE)
  built <- ggplot2::ggplot_build(plot)
  view <- list(
    type = "ProteinView",
    height = height,
    showAlignment = show_alignment,
    structures = list(structure_entry(meta))
  )
  transform <- list()
  marks <- list()
  distances <- list()
  for (i in seq_along(plot$layers)) {
    layer <- plot$layers[[i]]
    geom <- layer$geom
    data <- built$data[[i]]
    if (inherits(geom, "GeomBackbone")) {
      enc <- backbone_color(plot, layer, built, meta)
      if (!is.null(enc$transform)) transform <- c(transform, list(enc$transform))
      view$encoding <- list(color = enc$color)
    } else if (inherits(geom, "GeomResidue")) {
      marks <- c(marks, residue_marks(data, layer, built))
    } else if (inherits(geom, "GeomResidueLabel")) {
      marks <- c(marks, label_marks(data))
    } else if (inherits(geom, "GeomDistance")) {
      distances <- c(distances, lapply(strsplit(data$site, "|", fixed = TRUE), function(ab) {
        list(a = ab[1], b = ab[2], encoding = list(color = list(value = hex(data$colour[1]))))
      }))
    }
  }
  if (length(transform)) view$transform <- transform
  if (length(marks)) view$marks <- marks
  if (length(distances)) view$distances <- distances
  if (!isFALSE(surface)) {
    view$surface <- list(show = TRUE)
    if (is.numeric(surface)) view$surface$encoding <- list(opacity = list(value = surface))
  }
  view$silhouettes <- list(show = isTRUE(silhouettes))
  view$occlusion <- list(show = isTRUE(occlusion))
  view$camera <- view_camera(meta)
  view
}

structure_entry <- function(meta) {
  s <- meta$structure
  m <- meta$mapping
  entry <- if (s$remote) {
    list(url = s$source)
  } else {
    list(data = s$text, fileName = basename(s$source))
  }
  if (!is.null(m)) {
    entry$userProvidedTranscriptSequence <- m$protein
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

backbone_color <- function(plot, layer, built, meta) {
  constant <- layer$aes_params$colour
  m <- layer_aes(plot, layer, "colour")
  if (is.null(m)) {
    return(list(color = list(value = hex(constant %||% GeomBackbone$default_aes$colour))))
  }
  scale <- built$plot$scales$get_scales("colour")
  title <- scale$name
  if (is.null(title) || inherits(title, "waiver")) title <- built$plot$labels$colour
  if (is.function(title) || inherits(title, "waiver")) title <- NULL
  expr <- rlang::quo_get_expr(m)
  column <- if (rlang::is_symbol(expr)) {
    rlang::as_string(expr)
  } else if (rlang::is_call(expr, "$") && identical(expr[[2]], quote(.data))) {
    rlang::as_string(expr[[3]])
  }
  color <- c(scale_spec(scale), list(legend = drop_null(list(title = title))))
  if (!is.null(column) && column %in% names(PLUGIN_FIELDS) &&
    !(column == "plddt" && !meta$structure$plddt)) {
    return(list(color = c(list(field = unname(PLUGIN_FIELDS[column])), color)))
  }
  if (is.null(meta$mapping)) {
    stop("a backbone colour other than chain, plddt, b_factor or residue_name ",
      "reaches the 3D view by protein position, and this plot has no protein mapping",
      call. = FALSE)
  }
  data <- layer$layer_data(plot$data)
  values <- rlang::eval_tidy(m, data)
  keep <- !is.na(data$protein_pos) & data$chain == meta$mapping$chain & !is.na(values)
  vals <- values[keep]
  if (is.factor(vals)) vals <- as.character(vals)
  field <- column %||% "value"
  lookup <- list(
    type = "lookup",
    from = list(values = as.list(stats::setNames(vals, data$protein_pos[keep]))),
    as = field
  )
  list(color = c(list(field = field), color), transform = lookup)
}

drop_null <- function(x) x[!vapply(x, is.null, NA)]

# A ggplot2 colour scale as the plugin's Vega-Lite scale
scale_spec <- function(scale) {
  if (is.null(scale)) return(list())
  na <- scale$na.value
  invalid <- if (!is.null(na) && !is.na(na)) hex(na)
  if (inherits(scale, "ScaleBinned")) {
    breaks <- scale$get_breaks()
    breaks <- breaks[!is.na(breaks)]
    lim <- scale$get_limits()
    mids <- (c(lim[1], breaks) + c(breaks, lim[2])) / 2
    return(drop_null(list(scale = drop_null(list(
      type = "threshold", domain = as.list(inverse(scale, breaks)),
      range = as.list(hex(scale$map(mids))), invalid = invalid
    )))))
  }
  if (inherits(scale, "ScaleContinuous")) {
    lim <- scale$get_limits()
    at <- seq(lim[1], lim[2], length.out = 9)
    trans <- scale$get_transformation()$name
    type <- if (grepl("^log", trans)) "log" else "linear"
    return(list(scale = drop_null(list(
      type = type, domainMin = inverse(scale, lim[1]),
      domainMax = inverse(scale, lim[2]),
      range = as.list(hex(scale$map(at))), invalid = invalid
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

inverse <- function(scale, x) scale$get_transformation()$inverse(x)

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

residue_marks <- function(data, layer, built) {
  if (!nrow(data)) return(list())
  mark <- layer$geom_params$mark %||% "sphere"
  names <- if (!is.null(layer$mapping$fill)) colour_names(built, data$fill) else NA
  names <- rep_len(names, nrow(data))
  size <- data$size / GeomResidue$default_aes$size
  lapply(seq_len(nrow(data)), function(i) {
    color <- drop_null(list(value = hex(data$fill[i]), name = if (!is.na(names[i])) names[i]))
    enc <- list(color = color)
    if (!isTRUE(all.equal(size[i], 1))) enc$size <- list(value = size[i])
    list(site = data$site[i], mark = mark, encoding = enc)
  })
}

label_marks <- function(data) {
  if (!nrow(data)) return(list())
  text <- if (!is.null(data$label) && !all(is.na(data$label))) {
    ifelse(is.na(data$label), data$label_default, as.character(data$label))
  } else {
    data$label_default
  }
  lapply(seq_len(nrow(data)), function(i) {
    list(
      site = data$site[i], mark = "text",
      encoding = list(text = list(value = text[i]), color = list(value = hex(data$colour[i])))
    )
  })
}

# The camera that sees the structure as the plot draws it: the eye on the
# plot's toward-the-viewer axis, its up the plot's vertical
view_camera <- function(meta) {
  v <- meta$view
  r <- meta$structure$residues
  xyz <- as.matrix(r[r$polymer, c("x", "y", "z")])
  radius <- sqrt(max(rowSums(sweep(xyz, 2, v$center)^2)))
  list(
    position = as.list(unname(v$center + v$rotation[3, ] * radius * 3)),
    target = as.list(unname(v$center)),
    up = as.list(unname(v$rotation[2, ])),
    mode = "orthographic"
  )
}
