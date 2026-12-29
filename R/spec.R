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
#'   labels, and the scale's name the legend title. `chain`, `plddt`,
#'   `b_factor`, `residue` and `residue_name` are read by the plugin on every
#'   chain, and a colouring of one color to a chain, or to each of several
#'   structures, goes over as that. Any other goes over as a `transform`
#'   lookup: by protein position where copies of the protein are coloured
#'   alike and other chains not at all, else by site, `A:248`. Where the view
#'   cannot give a residue the plot's colour, a warning says how many. Several
#'   backbone layers become one coloring, each residue in the last layer's
#'   color that draws it.
#' - each `geom_residue()` row becomes the sphere or stick mark it is in the
#'   plot, in its resolved color and relative size, named in the key by its
#'   discrete fill's label
#' - each `geom_residue_label()` row becomes a text mark
#' - each `geom_distance()` becomes a distance measurement, in its color
#' - the [protein_view()] becomes the camera, so the 3D view opens at the
#'   plot's angle
#'
#' The view draws every chain the file holds, as the plot does, where the
#' plugin's own default is the entry's first biological assembly. Of a file of
#' several models, such as an NMR ensemble, it draws every one, and the plot the
#' first.
#'
#' Other layers draw only in the 2D plot, and so does the `alpha` of a backbone
#' or mark, which the plugin has no setting for; [pymol_save()] draws it. A mark
#' is drawn at most three times the default's size. Facets become one view,
#' of every panel's marks. A warning says where any of these changes the plot.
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

# protein3d_spec()'s view of a plot and its `built` form, with what PyMOL draws
# and the plugin's schema has no field for: a label's offset (.offset), a stick's
# radius (.radius) and its residue's depth toward the viewer (.depth), a mark's
# alpha (.alpha) and whether a distance is written (.label). pymol_script()
# reads them; protein3d_spec() drops them, and warns of each of `.notes`, what
# the 3D view draws otherwise than the plot. pymol_script() colours residue by
# residue, and leaves out the view's color channel with `encode`
plot_view <- function(plot, built = ggplot2::ggplot_build(plot), surface = FALSE, silhouettes = TRUE,
                      occlusion = FALSE, show_alignment = TRUE, height = 650,
                      encode = TRUE) {
  meta <- attr(plot$data, "protein3d")
  if (is.null(meta)) stop("protein3d() takes a ggprotein() plot", call. = FALSE)
  if (panels_differ(plot, built)) {
    warning("the plot's panels differ, and a 3D render is one picture: it draws every panel's marks, ",
      "and a residue the panels colour apart in the last one's colour", call. = FALSE)
  }
  residues <- backbone_residues(plot, built)
  notes <- unlist(lapply(plot_structures(meta), function(s) {
    if (isTRUE(s$models > 1)) {
      paste0("it draws all ", s$models, " models of ", if (nzchar(s$id)) s$id else basename(s$source),
        " over one another, and the plot the first")
    }
  }))
  if (any(residues$alpha < 1)) notes <- c(notes, "the backbone is opaque there: the plugin's cartoon takes no alpha")
  view <- list(
    type = "ProteinView",
    height = height,
    showAlignment = show_alignment,
    structures = Map(structure_entry, plot_structures(meta), plot_mappings(meta),
      MoreArgs = list(protein = meta$mapping$protein))
  )
  # smith_waterman is the view's own
  if (identical(meta$mapping$algorithm, "needleman_wunsch")) view$alignmentAlgorithm <- "needleman_wunsch"
  if (encode && !is.null(residues)) {
    way <- view_color(plot, built, meta, residues)
    view$encoding <- list(color = way$color)
    if (!is.null(way$transform)) view$transform <- list(way$transform)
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
      marks <- c(marks, residue_marks(data, plot, layer, built, cartoon))
    } else if (inherits(geom, "GeomResidueLabel")) {
      marks <- c(marks, label_marks(data, layer))
    } else if (inherits(geom, "GeomDistance")) {
      written <- !isFALSE(layer$geom_params$label)
      distances <- c(distances, Map(function(ab, colour) {
        list(a = ab[1], b = ab[2], encoding = list(color = list(value = hex(colour))), .label = written)
      }, strsplit(data$site, "|", fixed = TRUE), data$colour))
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
  if (length(marks)) view$marks <- one_name_each(marks)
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
    parts <- plot_structures(meta)
    by_site <- NULL
    for (k in seq_along(parts)) {
      own <- drawn[drawn$structure == k, ]
      chains <- unique(own$chain)
      if (!length(chains)) {
        # hidden, unless a mark or distance is on it, which would hide with it
        on <- vapply(c(marks, distances), function(m) (m$structure %||% 0) == k - 1, NA)
        if (any(on)) {
          notes <- c(notes, paste0(meta$structures[k], " is drawn whole there, for the marks on it to show"))
        } else {
          view$structures[[k]]$show <- FALSE
        }
        next
      }
      r <- parts[[k]]$residues
      if (!all(unique(r$chain[r$polymer]) %in% chains)) view$structures[[k]]$chains <- as.list(chains)
      polymer <- r[r$polymer & r$chain %in% chains, ]
      view$structures[[k]]$filter <- residue_filter(own, polymer)
      if (nrow(own) < nrow(polymer) && is.null(view$structures[[k]]$filter)) {
        # no stretch or set of numbers says which on every chain, so a column
        # names them
        if (anyNA(site_key(own))) {
          notes <- c(notes, paste0("chain ", paste(chains, collapse = ", "), " is drawn whole there: ",
            "the view cannot name the residues of a chain without an id"))
        } else {
          view$structures[[k]]$filter <- list(list(field = "drawn", valid = TRUE))
          by_site <- rbind(by_site, own)
        }
      }
    }
    if (!is.null(by_site)) {
      view$transform <- c(view$transform, list(site_lookup("drawn", by_site, rep(1, nrow(by_site)))))
    }
  }
  view$camera <- view_camera(meta, drawn)
  view$.notes <- notes
  view
}

# Whether a facetted plot draws other backbones, marks or distances in one
# panel than in another
panels_differ <- function(plot, built) {
  if (nrow(built$layout$layout) < 2) return(FALSE)
  ours <- vapply(plot$layers, function(l) {
    inherits(l$geom, c("GeomBackbone", "GeomResidue", "GeomResidueLabel", "GeomDistance"))
  }, NA)
  any(vapply(built$data[ours], function(d) {
    rows <- do.call(paste, d[setdiff(names(d), c("PANEL", "group"))])
    length(unique(unname(split(rows, factor(d$PANEL, built$layout$layout$PANEL))))) > 1
  }, NA))
}

drop_private <- function(view) {
  notes <- view$.notes
  strip <- function(x) x[!startsWith(names(x), ".")]
  size <- vapply(view$marks, function(m) m$encoding$size$value %||% 1, 0)
  if (any(size > MAX_MARK_SIZE)) {
    notes <- c(notes, paste0(sum(size > MAX_MARK_SIZE), " mark(s) are smaller there: the view draws a mark at most ",
      MAX_MARK_SIZE, " times its own size, ", MAX_MARK_SIZE * GeomResidue$default_aes$size, " mm in the plot"))
    for (i in which(size > MAX_MARK_SIZE)) view$marks[[i]]$encoding$size$value <- MAX_MARK_SIZE
  }
  if (any(vapply(view$marks, function(m) !is.null(m$.alpha), NA))) {
    notes <- c(notes, "the marks are opaque there: the plugin's take no alpha")
  }
  for (note in notes) warning("the 3D view differs from the plot: ", note, call. = FALSE)
  view <- strip(view)
  if (!is.null(view$marks)) view$marks <- lapply(view$marks, strip)
  if (!is.null(view$distances)) view$distances <- lapply(view$distances, strip)
  view
}

# The structure filter that keeps the residues a plot draws of the chains it
# draws, where a stretch or a set of author numbers says which on every chain;
# NULL where every residue draws, or neither does
residue_filter <- function(drawn, polymer) {
  if (nrow(drawn) >= nrow(polymer)) return(NULL)
  numbers <- sort(unique(drawn$residue))
  # what a filter passes holds the residues drawn, so it is them if as many
  if (sum(polymer$residue >= min(numbers) & polymer$residue <= max(numbers)) == nrow(drawn)) {
    return(list(list(field = "residue", gte = min(numbers), lte = max(numbers))))
  }
  if (sum(polymer$residue %in% numbers) == nrow(drawn)) list(list(field = "residue", oneOf = as.list(numbers)))
}

# `protein` is the first structure's protein, which the view superposes
# every structure through
structure_entry <- function(s, m, protein) {
  entry <- if (s$remote) {
    list(url = s$source)
  } else {
    list(data = s$text, fileName = basename(s$source))
  }
  # every chain the file holds, as the plot has, where the view would build the
  # first biological assembly
  entry$assembly <- "deposited"
  if (!is.null(m)) {
    entry$userProvidedTranscriptSequence <- protein %||% m$protein
    if (s$format == "mmcif") entry$mappedEntityId <- m$entity
  }
  entry
}

# The plugin's own residue fields, read on every chain with no lookup
PLUGIN_FIELDS <- c(
  chain = "chain", plddt = "plddt", b_factor = "bFactor",
  residue_name = "residueName", residue = "residue"
)

# What the plugin paints a residue its color says nothing about, such as a DNA
# chain's under a lookup by protein position
NO_VALUE <- "#CCCCCC"

hex <- function(col) {
  rgb <- grDevices::col2rgb(col, alpha = TRUE)
  out <- grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ], maxColorValue = 255)
  out[is.na(col)] <- NA
  out
}

# What a layer maps an aesthetic to; NULL where it sets a constant, which
# stands over the plot's mapping
layer_aes <- function(plot, layer, name) {
  if (name %in% names(layer$aes_params)) return(NULL)
  m <- layer$mapping[[name]]
  if (is.null(m) && isTRUE(layer$inherit.aes)) m <- plot$mapping[[name]]
  m
}

colour_title <- function(built) {
  scale <- built$plot$scales$get_scales("colour")
  title <- scale$name
  if (is.null(title) || inherits(title, "waiver")) title <- built$plot$labels$colour
  if (is.function(title) || inherits(title, "waiver")) return(NULL)
  # plotmath as it is written
  if (is.language(title)) title <- vapply(as.list(as.expression(title)), deparse1, "")
  title
}

# The view's coloring: of the ways the plugin can say one, the closest to the
# colours the plot draws its residues in (backbone_residues()), with a warning
# of how many differ where that is not none. The closest leaves out the fewest
# of the plot's colours, so that a highlighted stretch is not given up for its
# few residues, and then paints the fewest residues another colour. Each way is
# its `color`, the `transform` that reads, the colour each residue is `painted`,
# NA for another than the plot's, and `why` any differ
view_color <- function(plot, built, meta, residues) {
  groups <- if (length(meta$others)) c("structure", "chain") else "chain"
  groups <- lapply(groups, function(by) group_color(built, meta, residues, by))
  constant <- list(constant_color(residues))
  # one colour a scale gives keeps its key, by chain
  ways <- drop_null(c(
    list(field_color(plot, built, meta, residues)),
    if (any(residues$scaled)) c(groups, constant) else c(constant, groups),
    list(lookup_color(built, meta, residues, "position"), lookup_color(built, meta, residues, "site"))
  ))
  off <- lapply(ways, function(way) apart(residues, way$painted))
  # the colour of values outside a scale's limits is no loss
  colours <- residues$colour[!residues$outside]
  lost <- vapply(off, function(o) length(setdiff(colours, residues$colour[!o])), 0L)
  off <- vapply(off, sum, 0L)
  best <- order(lost, off)[1]
  if (off[best] > 0) {
    warning("the 3D view gives ", off[best], " of ", nrow(residues), " residues another colour than the plot: ",
      ways[[best]]$why, ". pymol_save() draws each in its own", call. = FALSE)
  }
  ways[[best]]
}

# Whether each residue is `painted` another colour than the plot's. A residue
# with no value, in a grey in both, is the same to a reader, whichever grey
apart <- function(residues, painted) {
  grey <- function(colour) {
    rgb <- grDevices::col2rgb(colour)
    rgb[1, ] == rgb[2, ] & rgb[2, ] == rgb[3, ] & rgb[1, ] > 0 & rgb[1, ] < 255
  }
  missing <- residues$scaled & is.na(residues$level) & is.na(residues$value)
  is.na(painted) | painted != residues$colour & !(missing & grey(painted) & grey(residues$colour))
}

# One layer's colour by a field the plugin reads itself
field_color <- function(plot, built, meta, residues) {
  layer <- Filter(function(l) inherits(l$geom, "GeomBackbone"), plot$layers)
  if (length(layer) != 1 || !all(residues$scaled)) return(NULL)
  expr <- rlang::quo_get_expr(layer_aes(plot, layer[[1]], "colour"))
  column <- if (rlang::is_symbol(expr)) {
    rlang::as_string(expr)
  } else if (rlang::is_call(expr, c("$", "[[")) && identical(expr[[2]], quote(.data))) {
    rlang::as_string(expr[[3]])
  }
  if (is.null(column) || !column %in% names(PLUGIN_FIELDS)) return(NULL)
  # the file's own values, and not a column of the user's by the same name
  parts <- plot_structures(meta)
  file <- do.call(rbind, Map(function(s, k) {
    data.frame(key = residue_key(cbind(structure = k, s$residues)), value = s$residues[[column]])
  }, parts, seq_along(parts)))
  data <- layer[[1]]$layer_data(plot$data)
  data$structure <- structure_number(data, meta)
  data <- data[data$polymer, ]
  if (!isTRUE(all.equal(as.vector(data[[column]]), file$value[match(residue_key(data), file$key)]))) return(NULL)
  scale <- built$plot$scales$get_scales("colour")
  # ggplot2 paints a value outside a scale's limits na.value, where the
  # plugin's ramp clamps it to an end
  outside <- residues$outside
  color <- scale_spec(scale, residues)
  painted <- ramp_follows(color$scale, residues)
  bent <- is.na(painted)
  if (!inherits(scale, "ScaleDiscrete")) {
    painted[outside] <- NA
  } else if (any(outside)) {
    color$scale$unknown <- residues$colour[outside][1]
  }
  if (column == "plddt") painted[!vapply(parts, `[[`, NA, "plddt")[residues$structure]] <- NO_VALUE
  list(
    color = c(list(field = unname(PLUGIN_FIELDS[column])), color, list(legend = drop_null(list(title = colour_title(built))))),
    painted = painted,
    why = if (any(bent)) {
      RAMP_BENDS
    } else if (anyNA(painted)) {
      "its ramp paints a value outside the scale's limits as the nearest end"
    } else {
      "it paints a structure with no pLDDT grey"
    }
  )
}

commonest <- function(x) names(which.max(table(factor(x, unique(x)))))

constant_color <- function(residues) {
  colour <- commonest(residues$colour)
  list(color = list(value = colour), painted = rep(colour, nrow(residues)), why = "it paints them all in one")
}

# One colour to each chain, or `by` structure, its residues' commonest. Colours
# of a ramp are no chain's, so those go over only where each chain has one. The
# view keys a structure by an id it deals in the order the spec lists them, so
# that scale takes the plot's colours in that order
group_color <- function(built, meta, residues, by) {
  group <- as.character(residues[[by]])
  common <- vapply(split(residues$colour, factor(group, unique(group))), commonest, "")
  painted <- unname(common[group])
  if (any(!is.na(residues$value)) && any(apart(residues, painted))) return(NULL)
  # a residue of each group in its colour
  each <- residues[match(paste(names(common), common), paste(group, residues$colour)), ]
  scale <- built$plot$scales$get_scales("colour")
  if (by == "structure") {
    each <- each[match(seq_along(meta$structures), names(common)), ]
    ids <- meta$structures
  } else {
    # in the order of the plot's key
    each <- each[order(if (inherits(scale, "ScaleDiscrete")) match(each$level, scale$get_limits()) else each$value), ]
    ids <- each$chain
  }
  names <- ifelse(each$scaled %in% TRUE & nzchar(trimws(ifelse(is.na(each$label), "", each$label))), each$label, ids)
  number <- !is.na(each$value)
  names[number] <- sprintf("%s (%s)", ids[number], format(each$value[number], digits = 3, trim = TRUE))
  colour <- ifelse(is.na(each$colour), NO_VALUE, each$colour)
  list(
    color = drop_null(list(
      field = by,
      scale = drop_null(list(
        type = "ordinal", domain = if (by == "chain") as.list(ids), range = as.list(colour),
        names = if (by == "structure" || !identical(names, ids)) as.list(names)
      )),
      legend = if (any(residues$scaled)) drop_null(list(title = colour_title(built)))
    )),
    painted = painted, why = paste0("it paints each ", by, " in one")
  )
}

# Any other coloring, as a lookup: a continuous scale's residues by their
# values, else each colour a category, and the rest as missing ones. Keyed `by`
# "position", the protein's, it reads as its author would write it, but the view
# paints a position alike on every copy of the protein, so where copies differ
# the mapped chain's colour stands. Keyed by "site" it names each residue of
# each chain
lookup_color <- function(built, meta, residues, by) {
  # the plugin takes no blank name
  blank <- "(blank)"
  if (by == "position") {
    if (is.null(meta$mapping)) return(NULL)
    mappings <- plot_mappings(meta)
    if (!all(vapply(mappings, view_finds, NA))) return(NULL)
    mapped <- lapply(mappings, `[[`, "chains")
    # the residues the lookup speaks for, and what names each
    on <- mapply(function(chain, k) chain %in% mapped[[k]], residues$chain, residues$structure)
    residues$key <- ifelse(on, residues$protein_pos, NA)
    at <- residues[order(residues$structure, residues$chain != meta$mapping$chain), ]
  } else {
    on <- rep(TRUE, nrow(residues))
    residues$key <- site_key(residues)
    at <- residues
  }
  at <- at[!is.na(at$key) & !duplicated(at$key), ]
  scale <- built$plot$scales$get_scales("colour")
  ramp <- any(!is.na(residues$value))
  at <- at[!is.na(if (ramp) at$value else at$level), ]
  if (!nrow(at)) return(NULL)
  color <- if (ramp) scale_spec(scale, at) else list(scale = list(type = "ordinal"))
  drawn <- at$colour
  if (ramp) {
    values <- at$value
    drawn <- ramp_follows(color$scale, at)
  } else {
    # two layers may give one name two colours
    kind <- paste(at$level, at$colour)
    kinds <- at[!duplicated(kind), ]
    in_order <- order(match(kinds$level, if (inherits(scale, "ScaleDiscrete")) scale$get_limits()))
    kinds <- kinds[in_order, ]
    kinds$level[!nzchar(trimws(kinds$level))] <- blank
    kinds$label[!nzchar(trimws(kinds$label))] <- blank
    keys <- make.unique(kinds$level)
    values <- keys[match(kind, unique(kind)[in_order])]
    color$scale$domain <- as.list(keys)
    color$scale$range <- as.list(kinds$colour)
    if (!identical(kinds$label, keys)) color$scale$names <- as.list(kinds$label)
    na <- if (any(residues$scaled)) scale$na.value
    if (!is.null(na) && !is.na(na)) color$scale$invalid <- hex(na)
  }
  copy <- match(residues$key, at$key, incomparables = NA)
  # every residue the lookup gives no value takes one colour
  missed <- residues$colour[on & is.na(copy)]
  if (length(missed)) color$scale$invalid <- commonest(missed)
  painted <- ifelse(on, ifelse(is.na(copy), color$scale$invalid %||% NO_VALUE, drawn[copy]), NO_VALUE)
  list(
    # a name of its own, since the plugin refuses a column named as a field of its own is
    color = c(list(field = "backbone"), color,
      if (any(residues$scaled)) list(legend = drop_null(list(title = colour_title(built))))),
    transform = if (by == "position") {
      list(type = "lookup", as = "backbone", from = list(values = as.list(stats::setNames(values, at$key))))
    } else {
      site_lookup("backbone", at, values)
    },
    painted = painted,
    why = if (anyNA(drawn)) {
      RAMP_BENDS
    } else if (by == "position") {
      "it colours a residue by its protein position, so copies of the protein are painted alike and other chains grey"
    } else if (anyNA(residues$key)) {
      "it cannot name a residue of a chain without an id"
    } else {
      "beside a ramp it has one colour for every residue without a value"
    }
  )
}

# Whether the view reads protein positions on the entity a mapping is on, which
# it is told of an mmCIF file. In a PDB file each chain is an entity, whose ids
# Mol* deals its own way, so there the view finds the protein's by alignment,
# which considers no nucleic acid
view_finds <- function(mapping) {
  s <- mapping$structure
  if (!is.null(mapping) && s$entities$nucleic_acid[match(mapping$entity, s$entities$entity)]) return(FALSE)
  is.null(mapping) || s$format == "mmcif" || sum(!s$entities$nucleic_acid) == 1 ||
    map_protein(s, mapping$protein, algorithm = mapping$algorithm)$entity == mapping$entity
}

# What names each residue apart from every other of the plot's structures; NA
# for one of a chain whose id the plugin reads no site of
site_key <- function(residues) {
  ifelse(grepl("^[^:@[:space:]]+$", residues$chain), residue_key(residues), NA)
}

# A lookup giving each of `residues` its value of `column`, keyed by site: an
# object of them on the first structure alone, or rows that name a structure as
# a mark does
site_lookup <- function(column, residues, values) {
  sites <- residue_site(residues)
  if (all(residues$structure == 1)) {
    return(list(type = "lookup", as = column,
      from = list(key = "site", values = as.list(stats::setNames(values, sites)))))
  }
  rows <- Map(function(site, value, k) {
    on_structure(stats::setNames(list(site, value), c("site", column)), k)
  }, sites, values, residues$structure, USE.NAMES = FALSE)
  list(type = "lookup", fields = list(column), from = list(key = "site", values = rows))
}

# The values ggplot2 paints na.value for lying outside a continuous or binned
# scale's limits
censored_values <- function(scale, values) {
  out <- rep(FALSE, length(values))
  if (!inherits(scale, c("ScaleContinuous", "ScaleBinned")) || !is.numeric(values)) return(out)
  lim <- scale$get_limits()
  probe <- lim[2] + abs(diff(lim)) + 1
  if (!is.na(scale$oob(probe, range = lim))) return(out)
  t <- scale$get_transformation()$transform(values)
  !is.na(t) & (t < min(lim) | t > max(lim))
}

drop_null <- function(x) x[!vapply(x, is.null, NA)]

# The plugin's log ramp is log10's, which spaces colours as any log does
LOG_TRANSFORMS <- c("log-10", "log-2", "log-2.718282", "log-e", "log")

# As few evenly spaced colours as a straight line between each two follows the
# scale by: `colours(n)` is the scale's own at n places
RAMP_STOPS <- c(9, 33, 129)
ramp_colours <- function(colours) {
  finest <- grDevices::col2rgb(colours(257))
  for (n in RAMP_STOPS) {
    stops <- colours(n)
    drawn <- apply(grDevices::col2rgb(stops), 1, function(v) stats::approx(seq(0, 1, length.out = n), v, seq(0, 1, length.out = 257))$y)
    if (max(abs(t(drawn) - finest)) <= 8) break
  }
  stops
}

# How the plugin's ramps space their colours evenly, each beside its inverse. A
# log1p scale is the symlog one's
RAMP_SPACES <- list(
  linear = list(along = identity, back = identity),
  symlog = list(along = function(x) sign(x) * log1p(abs(x)), back = function(x) sign(x) * expm1(abs(x))),
  log = list(along = log2, back = function(x) 2^x)
)

RAMP_BENDS <- "none of its ramps bends as sharply as the scale's transformation"

# The colour of each residue the plugin's ramp `scale` paints as the plot does,
# to the eye, and NA for another's. A scale that is no ramp says each apart, and
# a residue with no value is not the ramp's
ramp_follows <- function(scale, residues) {
  if (!scale$type %in% names(RAMP_SPACES)) return(residues$colour)
  along <- RAMP_SPACES[[scale$type]]$along
  low <- scale$domainMin
  high <- scale$domainMax
  value <- residues$value
  t <- if (high > low) {
    (along(pmin(pmax(value, low), high)) - along(low)) / (along(high) - along(low))
  } else {
    as.numeric(value > low)
  }
  stops <- grDevices::col2rgb(unlist(scale$range))
  # the plugin reads its ramp off a table of 256 colours
  drawn <- apply(stops, 1, function(v) {
    stats::approx(seq(0, 1, length.out = length(v)), v, round(t * 255) / 255)$y
  })
  off <- abs(matrix(drawn, ncol = 3) - t(grDevices::col2rgb(residues$colour)))
  ifelse(is.na(value) | pmax(off[, 1], off[, 2], off[, 3]) <= 10, residues$colour, NA)
}

# A ggplot2 colour scale as the plugin's Vega-Lite scale, a continuous one along
# the ramp that paints the most of `residues` the plot's colours
scale_spec <- function(scale, residues) {
  if (is.null(scale)) return(list())
  na <- scale$na.value
  invalid <- if (!is.null(na) && !is.na(na)) hex(na)
  trans <- if (inherits(scale, "ScaleContinuous") || inherits(scale, "ScaleBinned")) {
    scale$get_transformation()
  }
  if (inherits(scale, "ScaleBinned")) {
    lim <- scale$get_limits()
    at <- scale$get_breaks()
    breaks <- sort(at[!is.na(at) & at > min(lim) & at < max(lim)])
    edges <- c(min(lim), breaks, max(lim))
    mids <- (edges[-1] + edges[-length(edges)]) / 2
    cols <- hex(scale$map(mids))
    if (!length(breaks)) {
      return(list(scale = drop_null(list(
        type = "linear", domainMin = min(trans$inverse(lim)), domainMax = max(trans$inverse(lim)),
        range = as.list(rep(cols, 2)), invalid = invalid
      ))))
    }
    cuts <- trans$inverse(breaks)
    # a vector of labels is in the order the breaks were given
    labels <- as.character(scale$get_labels(at))[match(breaks, at)]
    reversed <- trans$inverse(lim[1]) > trans$inverse(lim[2])
    if (reversed) {
      cuts <- rev(cuts)
      cols <- rev(cols)
      labels <- rev(labels)
    } else {
      # ggplot2's bins close on the right, (50, 70], and the plugin's thresholds
      # on the left, [50, 70), as a reversed scale's bins do; a cut a hair above
      # each break puts a value on the break in the bin below, as the plot does
      cuts <- cuts + pmax(abs(cuts), 1) * 1e-9
    }
    names <- c(
      paste(if (reversed) "<" else "\u2264", labels[1]),
      if (length(labels) > 1) paste(labels[-length(labels)], "\u2013", labels[-1]),
      paste(if (reversed) "\u2265" else ">", labels[length(labels)])
    )
    return(list(scale = drop_null(list(
      type = "threshold", domain = as.list(cuts), range = as.list(cols),
      names = as.list(names), invalid = invalid
    ))))
  }
  if (inherits(scale, "ScaleContinuous")) {
    lim <- scale$get_limits()
    ends <- sort(trans$inverse(lim))
    ramp <- function(type) {
      space <- RAMP_SPACES[[type]]
      colours <- function(n) {
        at <- if (type == "linear") {
          seq(ends[1], ends[2], length.out = n)
        } else {
          space$back(seq(space$along(ends[1]), space$along(ends[2]), length.out = n))
        }
        # an end may come back a hair outside the limits
        hex(scale$map(pmin(pmax(trans$transform(at), min(lim)), max(lim))))
      }
      drop_null(list(
        type = type, domainMin = as.numeric(ends[1]), domainMax = as.numeric(ends[2]),
        range = as.list(ramp_colours(colours)),
        # a date goes over as the number it is, and its key as it is written
        names = if (!is.numeric(ends)) as.list(format(ends)), invalid = invalid
      ))
    }
    types <- if (trans$name %in% LOG_TRANSFORMS) {
      "log"
    } else if (is.numeric(ends)) {
      c("linear", "symlog", if (ends[1] > 0) "log")
    } else {
      "linear"
    }
    fewest <- Inf
    for (type in types) {
      found <- ramp(type)
      off <- sum(is.na(ramp_follows(found, residues)))
      if (off < fewest) {
        fewest <- off
        best <- found
      }
      if (off == 0) break
    }
    return(list(scale = best))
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


# What a discrete fill scale's key calls each of a layer's residues, whose
# `data` is as ggplot2 built it: two levels may share a colour, so a residue's
# level is read off the layer's own table
fill_names <- function(data, plot, layer, built) {
  m <- layer_aes(plot, layer, "fill")
  scale <- built$plot$scales$get_scales("fill")
  if (is.null(m) || !inherits(scale, "ScaleDiscrete") || inherits(scale, "ScaleDiscreteIdentity")) {
    return(rep(NA_character_, nrow(data)))
  }
  rows <- layer$layer_data(plot$data)
  # aes(fill = "a name") holds the name itself
  values <- as.character(rep_len(if (rlang::is_quosure(m)) rlang::eval_tidy(m, rows) else m, nrow(rows)))
  limits <- scale$get_limits()
  label <- as.character(scale$get_labels(limits))[match(values, limits, incomparables = NA)]
  # the plugin takes no blank name
  label[!nzchar(trimws(label))] <- NA
  label[match(paste(data$site, data$structure_index, hex(data$fill)),
    paste(rows$.site, rows$.structure, hex(scale$map(values))))]
}

# The plugin's key takes one color to a name, so of marks a scale's labels name
# alike in several colors the first color's keep it
one_name_each <- function(marks) {
  first <- list()
  lapply(marks, function(m) {
    name <- m$encoding$color$name
    if (is.null(name)) return(m)
    if (is.null(first[[name]])) first[[name]] <<- m$encoding$color$value
    if (first[[name]] != m$encoding$color$value) m$encoding$color$name <- NULL
    m
  })
}

# `cartoon` is the residues the plot's backbones draw (panel_residue())
residue_marks <- function(data, plot, layer, built, cartoon) {
  # the plot leaves out a residue with no fill or size, and draws the last of
  # those in one place over the others
  data <- data[!is.na(data$fill) & !is.na(data$size), , drop = FALSE]
  data <- data[!duplicated(data[intersect(c("site", "structure_index"), names(data))], fromLast = TRUE), , drop = FALSE]
  if (!nrow(data)) return(list())
  mark <- rep(layer$geom_params$mark %||% "sphere", nrow(data))
  if (!is.null(data$sticks)) {
    # one with no bonds but those the cartoon stands for is a sphere, as
    # settle_sticks() makes it
    bare <- vapply(data$sticks, function(h) all(h[, "trace"] == 1), NA)
    mark[lengths(data$sticks) == 0 | bare & panel_residue(data) %in% cartoon] <- "sphere"
  }
  names <- fill_names(data, plot, layer, built)
  # the plugin's size is a multiple of its sphere's own
  size <- data$size / GeomResidue$default_aes$size
  lapply(seq_len(nrow(data)), function(i) {
    color <- drop_null(list(value = hex(data$fill[i]), name = if (!is.na(names[i])) names[i]))
    enc <- list(color = color)
    if (!isTRUE(all.equal(size[i], 1))) enc$size <- list(value = size[i])
    on_structure(drop_null(list(site = data$site[i], mark = mark[i], encoding = enc,
      .radius = if (mark[i] == "stick") layer$geom_params$stick_radius,
      .alpha = if (!is.na(data$alpha[i]) && data$alpha[i] < 1) data$alpha[i])), data$structure_index[i])
  })
}

# The largest mark the plugin draws without a notice, which reads a larger one
# as a size in px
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
  # a blank label is a mark the plugin refuses
  data <- data[nzchar(trimws(text)), , drop = FALSE]
  text <- text[nzchar(trimws(text))]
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

# The least half width and height a camera frames, in angstroms, which one
# residue has none of
LEAST_HALF <- 4

# How far a base reaches past its N1 or N3, and a phosphate, which PyMOL and Mol*
# run a backbone by, off its C4', in angstroms
BASE_BEYOND <- 2.5
PHOSPHATE_OFF <- 4.5

# How far each nucleotide of `framed` reaches from the C4' the other residues'
# points are framed with: the far end of its base, and its phosphates' sides
nucleotide_reach <- function(framed, meta) {
  k <- framed$structure %||% rep(1L, nrow(framed))
  ends <- lapply(unique(k), function(i) {
    r <- plot_structures(meta)[[i]]$residues
    r <- r[match(residue_key(cbind(framed[k == i, c("chain", "residue", "ins_code")], structure = i)),
      residue_key(cbind(r[c("chain", "residue", "ins_code")], structure = i))), ]
    r <- r[r$nucleotide %in% TRUE & !is.na(r$gx), ]
    at <- as.matrix(r[c("x", "y", "z")])
    out <- as.matrix(r[c("gx", "gy", "gz")])
    page <- meta$view$rotation[c(1, 1, 2, 2), ] * c(1, -1, 1, -1) * PHOSPHATE_OFF
    sides <- lapply(1:4, function(k) sweep(at, 2, page[k, ], `+`))
    unname(do.call(rbind, c(list(out + BASE_BEYOND * unit3(out - at)), sides)))
  })
  do.call(rbind, ends)
}

# What a camera aims at to frame the polymer as the plot frames it, or in its
# place `drawn`, the residues the plot's backbones draw (drawn_alone()): the
# middle of its extent on the page, which is not the centering point when
# protein_view() centered on some chains, and the half width and height of
# that extent. A file of ligands alone is framed whole
view_fit <- function(meta, drawn = NULL) {
  v <- meta$view
  r <- meta$structure$residues
  framed <- drawn %||% if (any(r$polymer)) r[r$polymer, ] else r
  xyz <- rbind(as.matrix(framed[, c("x", "y", "z")]), nucleotide_reach(framed, meta))
  proj <- sweep(xyz, 2, v$center) %*% t(v$rotation)
  lo <- apply(proj[, 1:2, drop = FALSE], 2, min)
  hi <- apply(proj[, 1:2, drop = FALSE], 2, max)
  mid <- (lo + hi) / 2
  list(
    target = v$center + mid[1] * v$rotation[1, ] + mid[2] * v$rotation[2, ],
    half = pmax((hi - lo) / 2, LEAST_HALF),
    radius = sqrt(max(rowSums(proj^2)))
  )
}
