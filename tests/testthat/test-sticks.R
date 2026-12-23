library(ggplot2)

marked <- function(...) ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A")) + geom_residue(..., mark = "stick")
halves <- function(p, layer = 2) as.data.frame(do.call(rbind, layer_data(p, layer)$sticks))
# the sticks a plot of one panel draws, and the spheres beside them
stick_scene <- function(p) {
  g <- cartoon_grobs(ggplot2::ggplotGrob(p))[[1]]
  sticks <- Filter(function(l) isTRUE(l$stick), g$cartoons)
  list(pieces = sticks[[1]]$pieces, look = sticks[[1]]$look, spheres = g$spheres)
}

test_that("a structure's atoms are bonded by their distances", {
  s <- tup()
  read <- structure_atoms(s)
  a <- read$atoms
  r <- s$residues
  i <- which(r$chain == "A" & r$residue == 248)
  expect_setequal(a$atom[a$row == i], c("N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"))
  own <- read$bonds[a$row[read$bonds[, 1]] == i & a$row[read$bonds[, 2]] == i, ]
  name <- function(b) sort(apply(b, 1, function(k) paste(sort(a$atom[k]), collapse = "-")))
  expect_equal(name(own), sort(c("CA-N", "C-CA", "C-O", "CA-CB", "CB-CG", "CD-CG", "CD-NE", "CZ-NE", "CZ-NH1", "CZ-NH2")))
  # the atoms are of the residue table's rows
  ca <- a[a$atom == "CA" & a$row %in% which(r$chain == "A"), ]
  expect_equal(ca$x, r$x[ca$row])
  # a zinc is held by three cysteines and a histidine
  zn <- which(a$element == "ZN" & a$row == which(r$residue_name == "ZN" & r$chain == "A"))
  held <- c(read$bonds[read$bonds[, 1] == zn, 2], read$bonds[read$bonds[, 2] == zn, 1])
  expect_setequal(r$residue[a$row[held]], c(176, 179, 238, 242))
})

test_that("a PDB file's elements are read from their column or the atom's name", {
  line <- function(record, n, name, comp, x, element) {
    sprintf("%-6s%5d %-4s %3s A   1    %8.3f%8.3f%8.3f  1.00 20.00          %2s", record, n, name, comp, x, 0, 0, element)
  }
  f <- tempfile(fileext = ".pdb")
  writeLines(c(
    line("HETATM", 1, " C1 ", "LIG", 0, " C"), line("HETATM", 2, "CL1 ", "LIG", 1.75, ""),
    line("HETATM", 3, " H1 ", "LIG", -1.1, ""), line("HETATM", 4, " O1 ", "LIG", 9, "")
  ), f)
  read <- structure_atoms(read_structure(f))
  # a hydrogen by any name, a carbon in the first column, and an old file's
  # serial number where the element goes
  element <- function(name, comp, column, record = "ATOM") {
    writeLines(c(line(record, 1, name, comp, 0, column), line(record, 2, " P  ", comp, 9, " P")), f)
    structure_atoms(read_structure(f))$atoms$element
  }
  expect_equal(element("HG11", "VAL", ""), "P")
  expect_equal(element("1HH1", "ARG", ""), "P")
  expect_equal(element("CA  ", "ALA", ""), c("C", "P"))
  expect_equal(element("CD  ", "ARG", "55"), c("C", "P"))
  expect_equal(element("CA  ", "CA", "", "HETATM"), c("CA", "P"))
  expect_equal(element("NA  ", "HEM", "", "HETATM"), c("N", "P"))
  expect_equal(element("FE  ", "HEM", "", "HETATM"), c("FE", "P"))
  # no hydrogen, and no bond to the far oxygen
  expect_equal(read$atoms$element, c("C", "CL", "O"))
  expect_equal(unname(read$bonds), cbind(1, 2))
})

test_that("a side chain's sticks start at its CA, and a proline's ring is closed", {
  arg <- stick_scene(marked(data = data.frame(residue = 248)))
  # CA to CB and on to NH1 and NH2: seven bonds, two halves each
  expect_equal(nrow(arg$pieces), 14)
  expect_null(arg$spheres)
  # its CA is where the layer has the residue
  d <- layer_data(marked(data = data.frame(residue = 248)), 2)
  h <- halves(marked(data = data.frame(residue = 248)))
  expect_lt(min(abs(h$x - d$x) + abs(h$y - d$y) + abs(h$z - d$depth)), 1e-6)
  # N, CA, CB, CG and CD in a ring
  pro <- tup()$residues
  pro <- pro$residue[pro$chain == "A" & pro$residue_name == "PRO"][1]
  expect_equal(nrow(stick_scene(marked(data = data.frame(residue = pro)))$pieces), 10)
  # a glycine has none, and is a sphere
  both <- stick_scene(marked(data = data.frame(residue = c(245, 248))))
  expect_equal(nrow(both$pieces), 14)
  expect_equal(nrow(both$spheres), 1)
  # and so is an ion, beside what holds it too
  zinc <- ~ subset(.x, chain == "A" & (residue_name == "ZN" | residue %in% c(176, 179, 238, 242)))
  held <- stick_scene(marked(data = zinc))
  expect_equal(nrow(held$spheres), 1)
  expect_false(ELEMENT_COLOURS[["ZN"]] %in% held$pieces$colour)
  # a residue named twice is drawn once
  twice <- stick_scene(marked(data = data.frame(residue = c(248, 248))))
  expect_equal(nrow(twice$pieces), 14)
  expect_null(twice$spheres)
})

test_that("a residue the cartoon does not draw keeps its backbone's bonds", {
  arg <- function(keep) {
    stick_scene(ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A" & residue %in% keep)) +
      geom_residue(data = data.frame(residue = 248), mark = "stick"))
  }
  # N-CA, CA-C and C-O besides
  expect_equal(nrow(arg(100:120)$pieces), 20)
  expect_equal(nrow(arg(240:260)$pieces), 14)
  alone <- ggprotein(tup()) + geom_residue(data = data.frame(residue = c(245, 248)), mark = "stick")
  expect_equal(nrow(stick_scene(alone)$pieces), 26)
  expect_null(stick_scene(alone)$spheres)
})

test_that("a bond between two residues of a layer is drawn half in each one's color", {
  # neighbours with no cartoon, a peptide bond between them
  p <- ggprotein(tup()) + geom_residue(aes(fill = factor(residue)), data = data.frame(residue = c(248, 249)), mark = "stick") +
    ggplot2::scale_fill_manual(values = c(`248` = "gold", `249` = "blue"))
  pieces <- stick_scene(p)$pieces
  ends <- tapply(pieces$colour, pieces$piece %/% 3, function(k) paste(sort(unique(k)), collapse = " "))
  expect_equal(sum(ends == "blue gold"), 1)
  # the halves of a bond meet in its middle, its tube running on
  both <- pieces[order(pieces$piece), ]
  a <- both[both$piece %% 3 == 1, ]
  b <- both[both$piece %% 3 == 2, ]
  expect_equal(as.matrix(a[c("xend", "yend", "depthend")]), as.matrix(b[c("x", "y", "depth")]), ignore_attr = TRUE)
})

test_that("a ligand is drawn whole, its atoms but carbon in their element's color", {
  f <- tempfile(fileext = ".pdb")
  line <- function(record, n, name, comp, num, x, y, element) {
    sprintf("%-6s%5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00 20.00          %2s", record, n, name, comp, num, x, y, 0, element)
  }
  writeLines(c(
    line("ATOM", 1, " CA ", "ALA", 1, 0, 0, " C"), line("ATOM", 2, " CA ", "ALA", 2, 3.8, 0, " C"),
    line("HETATM", 3, " C  ", "LIG", 9, 0, 5, " C"), line("HETATM", 4, " O  ", "LIG", 9, 1.3, 5, " O"),
    line("HETATM", 5, " N  ", "LIG", 9, 2.6, 5, " N")
  ), f)
  p <- ggprotein(read_structure(f)) + geom_residue(data = ~ subset(.x, !polymer), fill = "green", mark = "stick")
  pieces <- stick_pieces(layer_data(p, 1))
  expect_equal(nrow(pieces), 4)
  expect_setequal(pieces$colour, c("green", ELEMENT_COLOURS[["O"]], ELEMENT_COLOURS[["N"]]))
})

test_that("sticks move with a superposed structure", {
  s <- tup()
  turned <- s
  turn <- rotation_about("z", 40)
  turned$residues[c("x", "y", "z")] <- as.matrix(s$residues[c("x", "y", "z")]) %*% t(turn) + 5
  turned$transform <- list(rotation = turn, translation = c(5, 5, 5))
  a <- structure_atoms(turned)$atoms
  ca <- a[a$atom == "CA", ]
  expect_equal(ca$y, turned$residues$y[ca$row], tolerance = 1e-6)
  # and are those of the structure the layer's residue is of
  p <- ggprotein(list(a = s, b = turned)) + geom_backbone() +
    geom_residue(data = ~ subset(.x, structure == "b" & chain == "A" & residue == 248), mark = "stick")
  d <- layer_data(p, 2)
  h <- d$sticks[[1]]
  expect_lt(min(abs(h[, "x"] - d$x) + abs(h[, "y"] - d$y) + abs(h[, "z"] - d$depth)), 1e-6)
})

test_that("sticks join the cartoon's scene in its fog and outline, and draw without one", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A"), fog = 0.2, outline = "blue")
  arg <- data.frame(residue = 248)
  g <- cartoon_grobs(ggplot2::ggplotGrob(p + geom_residue(data = arg, mark = "stick", stick_radius = 0.4)))
  expect_length(g, 1)
  look <- g[[1]]$cartoons[[2]]$look
  expect_equal(look[c("fog", "outline", "tube_radius")], list(fog = 0.2, outline = "blue", tube_radius = 0.4))
  # over it all, in a grob of their own, and no different
  top <- cartoon_grobs(ggplot2::ggplotGrob(p + geom_residue(data = arg, mark = "stick", on_top = TRUE)))
  expect_length(top, 2)
  expect_equal(top[[2]]$cartoons[[1]]$look$outline, "blue")
  expect_equal(nrow(top[[2]]$cartoons[[1]]$pieces), 14)
  alone <- ggprotein(tup()) + geom_residue(data = arg, mark = "stick", fill = "red")
  polygons <- grep("polygon", grid::grid.ls(drawn(alone), print = FALSE)$name)
  expect_gt(length(polygons), 0)
  # a legend's key is a stick
  expect_silent(drawn(ggprotein(tup()) + geom_residue(aes(fill = aa), data = data.frame(residue = c(248, 273)), mark = "stick")))
  # a panel makes room for what reaches past the residues
  d <- layer_data(alone, 1)
  expect_lt(d$xmin, d$xmax)
})

test_that("a bond two layers draw is the later one's", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A"))
  sticks <- function(residue, fill, ...) geom_residue(data = data.frame(residue = residue), fill = fill, mark = "stick", ...)
  colours <- function(p) {
    g <- cartoon_grobs(ggplot2::ggplotGrob(p))
    lapply(unlist(lapply(g, `[[`, "cartoons"), recursive = FALSE)[-1], function(l) table(l$pieces$colour))
  }
  both <- colours(p + sticks(c(248, 273), "green") + sticks(248, "red"))
  # R273's seven bonds stay as they were
  expect_equal(c(both[[1]]), c(green = 14))
  expect_equal(c(both[[2]]), c(red = 14))
  # one drawn on top is over the other as it is
  apart <- colours(p + sticks(248, "green") + sticks(248, "red", on_top = TRUE))
  expect_equal(c(apart[[1]]), c(green = 14))
})

test_that("a mark on top is over the cartoon wherever its layer comes", {
  marks <- function(mark) geom_residue(data = data.frame(residue = c(175, 248)), fill = "red", mark = mark, on_top = TRUE)
  cartoon <- geom_backbone(data = ~ subset(.x, chain == "A"))
  names <- function(p) grid::grid.ls(drawn(p), print = FALSE)$name
  for (mark in c("sphere", "stick")) {
    before <- names(ggprotein(tup()) + marks(mark) + cartoon)
    after <- names(ggprotein(tup()) + cartoon + marks(mark))
    kind <- function(n) sub("\\..*", "", grep("circle|polygon", n, value = TRUE))
    expect_equal(kind(before), kind(after))
    expect_gt(length(kind(before)), 1)
  }
})

test_that("sticks lie on a cartoon a reversed scale has turned over", {
  p <- marked(data = data.frame(residue = 248))
  as_is <- halves(p)
  turned <- halves(p + ggplot2::scale_x_reverse())
  expect_equal(turned$x, -as_is$x)
  expect_equal(turned$mx, -as_is$mx)
  expect_equal(turned$y, as_is$y)
  both <- halves(p + ggplot2::scale_x_reverse() + ggplot2::scale_y_reverse())
  expect_equal(both$my, -as_is$my)
})

test_that("a table's own columns and a layer that inherits nothing keep a residue the cartoon's", {
  s <- tup()
  p <- ggprotein(list(crystal = s, model = s)) + geom_backbone(data = ~ subset(.x, chain == "A"))
  one <- data.frame(residue = 248, chain = "A")
  n <- function(...) nrow(stick_scene(p + geom_residue(..., mark = "stick"))$pieces)
  expect_equal(n(data = one), 14)
  expect_equal(n(data = transform(one, structure = "1TUP")), 14)
  expect_equal(n(data = one, inherit.aes = FALSE), 14)
})

test_that("sticks say what they need where the plot's data was replaced", {
  p <- ggprotein(tup()) + geom_residue(mark = "stick")
  p$data <- subset(p$data, chain == "A")
  expect_error(ggplot2::ggplot_build(p), "filter in the layer")
})

test_that("sticks that are not opaque have one disc at an atom, and no outline's under it", {
  p <- stick_scene(ggprotein(tup()) + geom_residue(data = data.frame(residue = 248), mark = "stick"))
  discs <- function(alpha) {
    pieces <- p$pieces
    pieces$alpha <- alpha
    s <- cartoon_surfaces(pieces, 3, p$look)
    sum(s$len == CAP_SIDES)
  }
  # R248's eleven atoms and ten bonds: two discs at each end of a bond, or one an atom
  expect_equal(discs(NA), 40)
  expect_equal(discs(0.5), 11)
})
