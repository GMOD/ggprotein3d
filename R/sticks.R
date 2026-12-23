# geom_residue(mark = "stick"): residues' side chains and ligands as sticks, a
# tube to each bond, in the cartoon's scene. The atoms and bonds are read from
# the structure's text when a plot of sticks is built, which most never are.

# PyMOL's stick_radius, in angstroms
STICK_RADIUS <- 0.25

# The backbone atoms the cartoon stands for, whose bonds are left out where it
# draws their residue, as PyMOL's cartoon_side_chain_helper does: a side chain
# starts at its CA, a proline's ring closes through its N, and a nucleotide
# keeps all but its phosphate's oxygens
BACKBONE_ATOMS <- c("N", "C", "O", "OXT")
PHOSPHATE_ATOMS <- c("OP1", "OP2", "OP3", "O1P", "O2P", "O3P")

# A ligand's atoms but carbon take their element's color, as PyMOL's do
ELEMENT_COLOURS <- c(
  N = "#3333FF", O = "#FF4C4C", S = "#E6C540", P = "#FF8000", F = "#B3FFFF", CL = "#1FF01F",
  BR = "#A62929", I = "#940094", SE = "#FFA100", B = "#FFB5B5", FE = "#E06633", MG = "#8AFF00",
  MN = "#9C7AC7", ZN = "#7D80B0", CU = "#C88033", CA = "#3DFF00", CO = "#F090A0", NI = "#50D050"
)
OTHER_ELEMENT <- "#808080"

# A structure's atoms, where superpose() has moved them, each with the `row` of
# the structure's residues it is of, and its `bonds`, pairs of atoms. A file's
# are read once a session
structure_atoms <- function(s) {
  cache <- the$atoms %||% (the$atoms <- new.env(parent = emptyenv()))
  key <- rlang::hash(s$text)
  if (is.null(cache[[key]])) {
    read <- js_call("readAtoms", list(text = s$text))
    a <- read$atoms
    cache[[key]] <- list(
      atoms = data.frame(
        row = as.integer(a$residue) + 1L, atom = as.character(a$atom), element = as.character(a$element),
        x = as.numeric(a$x), y = as.numeric(a$y), z = as.numeric(a$z)
      ),
      bonds = cbind(as.integer(read$bonds$from), as.integer(read$bonds$to)) + 1L
    )
  }
  out <- cache[[key]]
  if (!is.null(s$transform)) {
    out$atoms[c("x", "y", "z")] <- as.matrix(out$atoms[c("x", "y", "z")]) %*% t(s$transform$rotation) +
      rep(s$transform$translation, each = nrow(out$atoms))
  }
  out
}

# The sticks of a layer's residues `d`, a matrix for each, in the page's frame:
# half of each bond between two atoms the layer draws, from the residue's own
# atom (x, y, z) to the bond's middle (mx, my, mz); the `bond` it is half of,
# and which `end` of it; and the atom's `element`, by its place in
# ELEMENT_COLOURS, 0 for one in the mark's color. `cue` and `mcue` are the depth
# cues of its two ends, on the line `cue_line()` gives; and `trace`
# is 1 for a bond of the backbone, which a cartoon stands for. Its attribute `at`
# is the residue's own place on the page. NULL for a residue with no bond to draw. An ion's to what holds it are none, as PyMOL draws none.
residue_sticks <- function(d, meta, line) {
  out <- vector("list", nrow(d))
  parts <- c(list(meta$structure), lapply(meta$others, `[[`, "structure"))
  bonds <- 0
  for (k in unique(d$.structure)) {
    s <- parts[[k]]
    here <- which(d$.structure == k)
    r <- s$residues
    row <- match(d$.key[here], stick_key(r))
    read <- structure_atoms(s)
    a <- read$atoms
    polymer <- r$polymer[a$row]
    nucleotide <- r$nucleotide[a$row]
    backbone <- polymer & ifelse(nucleotide, a$atom %in% PHOSPHATE_ATOMS,
      a$atom %in% BACKBONE_ATOMS & !(a$atom == "N" & r$residue_name[a$row] == "PRO"))
    drawn <- a$row %in% row & tabulate(a$row, nrow(r))[a$row] > 1
    b <- read$bonds[drawn[read$bonds[, 1]] & drawn[read$bonds[, 2]], , drop = FALSE]
    if (!nrow(b)) next
    xyz <- sweep(as.matrix(a[c("x", "y", "z")]), 2, meta$view$center) %*% t(meta$view$rotation)
    middle <- (xyz[b[, 1], , drop = FALSE] + xyz[b[, 2], , drop = FALSE]) / 2
    element <- ifelse(polymer | a$element == "C", 0,
      match(a$element, names(ELEMENT_COLOURS), nomatch = length(ELEMENT_COLOURS) + 1))
    halves <- rbind(
      cbind(xyz[b[, 1], , drop = FALSE], middle, bonds + seq_len(nrow(b)), 1, element[b[, 1]]),
      cbind(xyz[b[, 2], , drop = FALSE], middle, bonds + seq_len(nrow(b)), 2, element[b[, 2]])
    )
    cue <- function(depth) pmin(pmax(line[["zero"]] + line[["slope"]] * depth, 0), 1)
    halves <- cbind(halves, cue(halves[, 3]), cue(halves[, 6]), backbone[b[, 1]] | backbone[b[, 2]])
    colnames(halves) <- c("x", "y", "z", "mx", "my", "mz", "bond", "end", "element", "cue", "mcue", "trace")
    bonds <- bonds + nrow(b)
    of <- split(seq_len(nrow(halves)), factor(a$row[c(b[, 1], b[, 2])], levels = unique(row)))
    out[here] <- Map(function(i, px, py) {
      if (length(i)) structure(halves[i, , drop = FALSE], at = c(px, py))
    }, of[as.character(row)], d$.px[here], d$.py[here])
  }
  out
}

# What tells a residue from every other of its structure
stick_key <- function(r) paste(r$chain, r$residue, r$ins_code, r$residue_name, r$label_seq_id)

# How far the depth cue of a plot's residues `d` changes with depth, and where
# it is 0, for atoms, which have a depth and no cue
cue_line <- function(d) {
  lo <- which.min(d$depth)
  hi <- which.max(d$depth)
  slope <- (d$depth_cue[hi] - d$depth_cue[lo]) / max(d$depth[hi] - d$depth[lo], 1e-9)
  c(slope = slope, zero = d$depth_cue[lo] - slope * d$depth[lo])
}

# A layer's sticks as the pieces cartoon_scene() draws a tube from, each half
# of a bond a piece. The two halves of one are numbered together, so that its
# tube runs on through the middle, and a gap apart from the next bond's, so
# that each end is rounded off. `mark` is the row of the layer's data each is of,
# and `trace` whether it is the backbone's.
stick_pieces <- function(data) {
  n <- vapply(data$sticks, NROW, 1L)
  if (!any(n > 0)) return(NULL)
  h <- as.data.frame(do.call(rbind, data$sticks))
  row <- rep.int(seq_len(nrow(data)), n)
  # a residue in the data twice is drawn as its last row says
  once <- !duplicated(h[c("bond", "end")], fromLast = TRUE)
  h <- h[once, ]
  row <- row[once]
  # from the first atom to the middle, and from the middle to the second
  first <- h$end == 1
  pick <- function(a, b) ifelse(first, a, b)
  out <- data.frame(
    x = pick(h$x, h$mx), y = pick(h$y, h$my), depth = pick(h$z, h$mz),
    xend = pick(h$mx, h$x), yend = pick(h$my, h$y), depthend = pick(h$mz, h$z)
  )
  along <- unit3(as.matrix(out[c("xend", "yend", "depthend")]) - as.matrix(out[c("x", "y", "depth")]))
  out[c("tx", "ty", "tz")] <- out[c("txend", "tyend", "tzend")] <- along
  out[c("sx", "sy", "sz", "sxend", "syend", "szend", "ix", "iy", "iz")] <- NA_real_
  out$wa <- out$wb <- 0
  out$kind <- "C"
  out$rung <- FALSE
  out$linewidth <- NA_real_
  out$piece <- 3 * h$bond + h$end
  element <- c(NA, ELEMENT_COLOURS, OTHER_ELEMENT)[h$element + 1]
  out$colour <- ifelse(is.na(element), data$fill[row], element)
  out$alpha <- data$alpha[row]
  out$cuea <- pick(h$cue, h$mcue)
  out$cueb <- pick(h$mcue, h$cue)
  out$cue <- (h$cue + h$mcue) / 2
  out$mark <- row
  out$trace <- h$trace == 1
  out
}

# Which residue of a panel each row of a layer's data is, by the aesthetics
# ggprotein() maps for every layer, and with_site() for sticks
panel_residue <- function(d) paste(d$chain, d$seq)

# A layer's sticks beside the panel's `backbones`: fogged, shaded and outlined as
# the first is, without the backbone bonds of the residues they draw. A residue
# left with no bond, such as a glycine, or that had none, is a sphere:
# `spheres`, rows of the layer's `marks`
settle_sticks <- function(cartoon, backbones = list()) {
  if (length(backbones)) {
    same <- c("shade", "outline", "outline_width", "fog", "background", "sampling")
    cartoon$look[same] <- backbones[[1]]$look[same]
  }
  drawn <- unlist(lapply(backbones, function(l) unique(panel_residue(l$pieces))))
  p <- cartoon$pieces
  marks <- cartoon$marks
  p <- p[!(p$trace & marks$residue[p$mark] %in% drawn), , drop = FALSE]
  # by its place, since a residue in the data twice has the sticks of one row
  place <- paste(marks$x, marks$y, marks$depth)
  bare <- !place %in% place[p$mark]
  cartoon$pieces <- p
  list(cartoon = cartoon, spheres = if (any(bare)) marks[bare, setdiff(names(marks), "residue"), drop = FALSE])
}
