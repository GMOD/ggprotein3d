library(ggplot2)

# the script's set_view, its last line
view_line <- function(p) utils::tail(pymol_script(p, "s.cif", width = 1200, height = 900), 1)

test_that("the PyMOL script colours each residue as the plot does", {
  p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_binned(breaks = c(50, 70, 90), type = "viridis")
  script <- pymol_script(p, structure_file = "s.cif")
  defs <- grep("^set_color ggp\\d+", script, value = TRUE)
  expect_length(defs, 4)
  cols <- backbone_residues(p)
  r248 <- cols$colour[cols$residue == 248]
  name <- sub("^set_color (ggp\\d+).*", "\\1", defs[vapply(defs, function(d) {
    v <- as.numeric(strsplit(sub(".*\\[(.*)\\]", "\\1", d), ", ")[[1]])
    identical(hex(grDevices::rgb(v[1], v[2], v[3])), r248)
  }, NA)])
  expect_true(any(grepl(sprintf("^color %s, s and chain A and resi .*\\b248\\b", name), script)))
})

test_that("marks, labels and distances reach the script", {
  p <- ggprotein(tup()) + geom_backbone(colour = "grey70") +
    geom_residue(data = data.frame(site = "A:248"), fill = "red") +
    geom_residue(data = data.frame(site = "B:100"), mark = "stick") +
    geom_residue_label(data = data.frame(site = "A:248")) +
    geom_distance("A:248", "B:248")
  script <- pymol_script(p, structure_file = "s.cif")
  expect_true(any(grepl("show spheres, \\(\\(s and chain A and resi 248\\) and \\(name CA", script)))
  expect_true(any(grepl("show sticks, (s and chain B and resi 100)", script, fixed = TRUE)))
  expect_true(any(grepl('label first .*chain A and resi 248.*"R248"', script)))
  expect_true(any(grepl("^distance d1, ", script)))
  expect_match(script[length(script)], "^set_view \\(")
})

test_that("a mark's color stays off the cartoon under it", {
  p <- ggprotein(tup()) + geom_backbone(colour = "blue") +
    geom_residue(data = data.frame(site = "A:248"), fill = "red") +
    geom_residue(data = data.frame(site = "B:100"), fill = "red", mark = "stick")
  script <- pymol_script(p, "s.cif")
  red <- sub("^set_color (ggp\\d+), \\[1.0000, 0.0000, 0.0000\\]", "\\1", grep("\\[1.0000, 0.0000, 0.0000\\]", script, value = TRUE))
  expect_match(grep(paste0("^set sphere_color, ", red), script, value = TRUE), "chain A and resi 248.* and polymer$")
  expect_match(grep(paste0("^set stick_color, ", red), script, value = TRUE), "chain B and resi 100.* and polymer$")
  # but on a ligand, or a side chain's atom bonded to another residue, neither of
  # which a cartoon reads
  expect_match(grep(paste0("^color ", red), script, value = TRUE),
    " and not polymer$| and sidechain and neighbor \\(polymer and not .*\\)$")
})

test_that("a mark's alpha and size and the plot's background reach PyMOL", {
  s <- ggprotein(tup())
  site <- data.frame(site = "A:248")
  script <- pymol_script(s + geom_backbone(background = "black") + geom_residue(data = site, alpha = 0.25, size = 12) +
    geom_residue(data = data.frame(site = "B:100"), alpha = 0.25, mark = "stick"), "s.cif")
  expect_true(any(grepl("^set sphere_transparency, 0.75, .*resi 248", script)))
  expect_true(any(grepl("^set_bond stick_transparency, 0.75, .*resi 100", script)))
  expect_true("set_color ggp_bg, [0, 0, 0]" %in% script)
  # a mark over three times the default's size is drawn at its own
  scale <- function(size) {
    script <- pymol_script(s + geom_backbone() + geom_residue(data = site, size = size), "s.cif")
    as.numeric(sub("^set sphere_scale, ([0-9.]+), .*", "\\1", grep("^set sphere_scale.*resi 248.*and polymer$", script, value = TRUE)))
  }
  expect_equal(scale(12) / scale(6), 2, tolerance = 0.01)
  expect_true("set_color ggp_bg, [1, 1, 1]" %in% pymol_script(s, "s.cif", background = "white"))
})

test_that("a residue the plot draws as a sphere for want of bonds is one in the exports", {
  marks <- function(p) vapply(protein3d_spec(p)$marks, `[[`, "", "mark")
  # a glycine, an arginine and a zinc
  sticks <- geom_residue(data = ~ subset(.x, chain == "A" & (residue %in% c(245, 248) | residue_name == "ZN")), mark = "stick")
  p <- ggprotein(tup()) + geom_backbone() + sticks
  expect_equal(marks(p), c("sphere", "stick", "sphere"))
  script <- pymol_script(p, "s.cif")
  expect_length(grep("^show sticks, .*chain A and resi", script), 1)
  expect_length(grep("^show spheres, .*chain A and resi 245", script), 1)
  # with no cartoon the glycine's backbone is drawn
  expect_equal(marks(ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "B")) + sticks), c("stick", "stick", "sphere"))
})

test_that("PyMOL draws a marked residue's side chain in the mark's color", {
  skip_if(!nzchar(pymol_executable()), "no PyMOL")
  skip_if_not_installed("png")
  skip_on_cran()
  f <- tempfile(fileext = ".png")
  shares <- function(...) {
    p <- ggprotein(tup(), view = protein_view(chains = "A")) +
      geom_backbone(data = ~ subset(.x, chain == "A" & residue %in% 170:180), colour = "blue", fog = 0)
    pymol_save(p + list(...), f, width = 300, height = 240, outline = FALSE)
    rgb <- png::readPNG(f)
    hue <- function(hi, lo) sum(rgb[, , hi] > 0.4 & rgb[, , lo] < 0.2)
    c(red = hue(1, 3), blue = hue(3, 1))
  }
  plain <- shares()
  marked <- shares(geom_residue(data = data.frame(site = "A:175"), fill = "red", mark = "stick"))
  expect_equal(plain[["red"]], 0)
  # an arginine's long side chain, and no more blue than the cartoon had
  expect_gt(marked[["red"]], 100)
  expect_lte(marked[["blue"]], plain[["blue"]])
  expect_gt(marked[["blue"]], 0.7 * plain[["blue"]])
})

test_that("a backbone of no residues is an error in 3D", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "Z"))
  expect_error(pymol_script(p, "s.cif"), "draws no residues")
  expect_error(protein3d_spec(p), "draws no residues")
})

test_that("PyMOL sets labels, spheres and distances as the plot draws them", {
  p <- ggprotein(tup()) + geom_backbone() +
    geom_residue(data = data.frame(site = "A:248")) +
    geom_residue_label(data = data.frame(site = "A:248"), nudge_x = 5, nudge_y = 0) +
    geom_distance("A:248", "B:248", label = FALSE)
  script <- pymol_script(p, structure_file = "s.cif")
  # the page's nudge, turned into the model's axes, then brought forward
  offset <- sub("^set label_placement_offset, \\[(.*)\\], .*", "\\1",
    grep("^set label_placement_offset", script, value = TRUE))
  v <- as.numeric(strsplit(offset, ",")[[1]])
  on_page <- v %*% t(attr(p$data, "protein3d")$view$rotation)
  expect_equal(on_page[1:2], c(5, 0), tolerance = 0.01)
  expect_gt(on_page[3], 0)
  expect_true("hide labels, d1" %in% script)
  # a sphere is as large a share of the image at any resolution
  scale <- function(dpi) {
    line <- grep("^set sphere_scale, .* and polymer", pymol_script(p, "s.cif", dpi = dpi), value = TRUE)
    as.numeric(sub("^set sphere_scale, ([0-9.e-]+),.*", "\\1", line))
  }
  expect_equal(scale(300) / scale(150), 2, tolerance = 0.01)
})

test_that("the PyMOL view looks down the plot's depth axis", {
  p <- ggprotein(af(), view = protein_view(turn = 40, tilt = -20))
  view <- as.numeric(strsplit(sub("set_view \\((.*)\\)", "\\1",
    view_line(p)), ",")[[1]])
  rot <- matrix(view[1:9], 3)
  meta <- attr(p$data, "protein3d")
  expect_equal(rot, meta$view$rotation, tolerance = 1e-6)
  expect_equal(view[13:15], unname(view_fit(meta)$target), tolerance = 1e-6)
  expect_equal(view[18], 1)
})

test_that("a plot of one structure whose backbones leave chains out draws only theirs in 3D", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain %in% c("A", "E", "F")))
  script <- pymol_script(p, structure_file = "s.cif")
  expect_true("hide cartoon, s" %in% script)
  shown <- grep("^show cartoon, s and chain", script, value = TRUE)
  expect_setequal(unique(sub("^show cartoon, s and chain (\\w).*", "\\1", shown)), c("A", "E", "F"))
  spec <- protein3d_spec(p)
  expect_setequal(unlist(spec$structures[[1]]$chains), c("A", "E", "F"))
  # every chain drawn: the whole structure, as before
  whole <- pymol_script(ggprotein(tup()) + geom_backbone(), structure_file = "s.cif")
  expect_false("hide cartoon, s" %in% whole)
  expect_null(protein3d_spec(ggprotein(tup()) + geom_backbone())$structures[[1]]$chains)
})

test_that("a plot of one structure whose backbones leave residues out draws only theirs in PyMOL", {
  p <- ggprotein(af()) + geom_backbone(data = ~ subset(.x, residue %in% 94:292))
  script <- pymol_script(p, structure_file = "s.cif")
  expect_true("hide cartoon, s" %in% script)
  shown <- grep("^show cartoon, s and chain", script, value = TRUE)
  resi <- as.integer(unlist(strsplit(sub(".* resi (\\S+) and polymer$", "\\1", shown), "+", fixed = TRUE)))
  expect_setequal(resi, 94:292)
  expect_equal(protein3d_spec(p)$structures[[1]]$filter,
    list(list(field = "residue", gte = 94, lte = 292)))
})

test_that("a negative residue number is escaped for PyMOL", {
  expect_equal(pml_site("A:-3"), "(s and chain A and resi \\-3)")
  expect_equal(pml_site("A:100A"), "(s and chain A and resi 100A)")
})

test_that("pymol_save renders when PyMOL is installed", {
  skip_if(!nzchar(pymol_executable()), "no PyMOL")
  skip_on_cran()
  f <- tempfile(fileext = ".png")
  pymol_save(ggprotein(tup()) + geom_backbone(aes(colour = chain)), f, width = 300, height = 240)
  expect_gt(file.size(f), 1000)
})

test_that("protein3d_save writes Mol*'s image of the view", {
  skip_if(Sys.getenv("GGPROTEIN3D_BROWSER_TESTS") == "", "set GGPROTEIN3D_BROWSER_TESTS to drive Chrome")
  skip_if_not_installed("chromote")
  f <- tempfile(fileext = ".png")
  protein3d_save(ggprotein(af()) + geom_backbone(aes(colour = plddt)), f, width = 400, height = 300)
  expect_equal(readBin(f, "raw", 4), as.raw(c(0x89, 0x50, 0x4e, 0x47)))
})

test_that("a view centered on one chain still frames the whole structure", {
  p <- ggprotein(tup(), view = protein_view(chains = "A"))
  meta <- attr(p$data, "protein3d")
  f <- view_fit(meta)
  r <- meta$structure$residues
  drawn <- rbind(as.matrix(r[r$polymer, c("x", "y", "z")]), nucleotide_reach(r[r$polymer, ], meta))
  proj <- sweep(drawn, 2, f$target) %*% t(meta$view$rotation)
  # the target sits mid-extent on the page, not on chain A
  expect_equal(unname((apply(proj[, 1:2], 2, min) + apply(proj[, 1:2], 2, max)) / 2), c(0, 0), tolerance = 1e-9)
})

# The script's colour for a residue: the last `color` line that names it
script_colour <- function(script, residue, chain = "A", object = "s") {
  defs <- grep("^set_color ggp\\d+", script, value = TRUE)
  rgb <- lapply(strsplit(sub(".*\\[(.*)\\]", "\\1", defs), ", "), as.numeric)
  names(rgb) <- sub("^set_color (ggp\\d+).*", "\\1", defs)
  hit <- grep(sprintf("^color ggp\\d+, %s and chain %s and resi (.*\\+)?%d(\\+| )", object, chain, residue),
    script, value = TRUE)
  v <- rgb[[sub("^color (ggp\\d+).*", "\\1", hit[length(hit)])]]
  grDevices::rgb(v[1], v[2], v[3])
}

test_that("a residue two backbones draw takes the last one's colour", {
  over <- function(...) ggprotein(af()) + geom_backbone(...) +
    geom_backbone(data = ~ subset(.x, residue %in% 100:290), colour = "red")
  script <- pymol_script(over(colour = "grey80"), "s.cif")
  expect_equal(script_colour(script, 50), "#CCCCCC")
  expect_equal(script_colour(script, 200), "#FF0000")
  script <- pymol_script(over(aes(colour = plddt)), "s.cif")
  expect_equal(script_colour(script, 200), "#FF0000")
  expect_false(script_colour(script, 50) == "#FF0000")
})

test_that("a backbone's alpha is the cartoon's transparency", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A")) +
    geom_backbone(data = ~ subset(.x, chain != "A"), alpha = 0.3)
  script <- pymol_script(p, "s.cif")
  see <- grep("^set cartoon_transparency", script, value = TRUE)
  expect_true(all(startsWith(see, "set cartoon_transparency, 0.7, s and chain ")))
  expect_false(any(grepl("chain A ", see)))
  expect_length(grep("cartoon_transparency", pymol_script(ggprotein(tup()) + geom_backbone(), "s.cif")), 0)
  p <- ggprotein(af()) + geom_backbone(aes(alpha = plddt))
  expect_gt(length(grep("cartoon_transparency", pymol_script(p, "s.cif"))), 2)
})

test_that("what the plot leaves out has no surface, and no ligands", {
  p <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "A"))
  shown <- grep("^show surface", pymol_script(p, "s.cif", surface = TRUE), value = TRUE)
  expect_true(all(grepl("chain A and resi", shown)))
  two <- ggprotein(list(a = tup(), b = suppressMessages(superpose(af(), tup())))) +
    geom_backbone(data = ~ subset(.x, structure == "b"))
  script <- pymol_script(two, c("a.cif", "b.cif"))
  expect_false(any(grepl("chain )", script, fixed = TRUE)))
})

test_that("a stick's radius reaches PyMOL where it is not PyMOL's own", {
  sticks <- function(...) {
    p <- ggprotein(tup()) + geom_backbone() + geom_residue(data = data.frame(site = "B:100"), mark = "stick", ...)
    grep("stick_radius", pymol_script(p, "s.cif"), value = TRUE)
  }
  expect_length(sticks(), 0)
  expect_match(sticks(stick_radius = 0.4), "^set_bond stick_radius, 0.4, .*chain B and resi 100")
})

test_that("two structures' residues of one chain and number are both drawn", {
  copy <- tup()
  p <- ggprotein(list(a = tup(), b = copy)) +
    geom_backbone(aes(colour = structure), data = ~ subset(.x, chain == "A" & residue %in% 170:180))
  shown <- grep("^show cartoon, s2? and chain", pymol_script(p, c("a.cif", "b.cif")), value = TRUE)
  expect_equal(shown, sprintf("show cartoon, %s and chain A and resi %s and polymer", c("s", "s2"), paste(170:180, collapse = "+")))
})

test_that("a superposed structure is moved wherever it is in the plot", {
  fit <- suppressMessages(superpose(af(), tup()))
  moves <- function(script) sub("'.*", "", sub("^/cmd.transform_selection\\('", "", grep("transform", script, value = TRUE)))
  expect_equal(moves(pymol_script(ggprotein(fit) + geom_backbone(), "s.cif")), "s")
  p <- ggprotein(list(fit, tup())) + geom_backbone()
  expect_equal(moves(pymol_script(p, c("a.cif", "b.cif"))), "s")
  p <- ggprotein(list(tup(), fit)) + geom_backbone()
  expect_equal(moves(pymol_script(p, c("a.cif", "b.cif"))), "s2")
})

test_that("pymol_save fails where PyMOL does, though an image is there already", {
  skip_on_os("windows")
  f <- tempfile(fileext = ".png")
  writeLines("last week's", f)
  p <- ggprotein(af()) + geom_backbone()
  expect_error(pymol_save(p, f, pymol = "false"), "PyMOL wrote no image")
  expect_equal(readLines(f), "last week's")
})

test_that("PyMOL's fog starts and ends where the plot's does", {
  p <- ggprotein(af()) + geom_backbone(fog = 0.4)
  z <- range(p$data$depth)
  script <- pymol_script(p, "s.cif")
  number <- function(line) as.numeric(sub(".*, ", "", grep(line, script, value = TRUE)))
  view <- as.numeric(strsplit(gsub("set_view \\(|\\)", "", script[length(script)]), ",")[[1]])
  fade <- function(depth) {
    way <- (-view[12] - depth - view[16]) / (view[17] - view[16])
    number("^set fog, ") * max(0, way - number("^set fog_start")) / (1 - number("^set fog_start"))
  }
  expect_equal(fade(z[1]), 0.4, tolerance = 1e-3)
  expect_equal(fade(mean(z)), fog_at(0.5, 0.4), tolerance = 0.02)
  expect_equal(fade(z[2]), 0)
})

test_that("a disulfide's two halves take their marks' color in PyMOL", {
  # stick_color is not read for a bond between two residues; its atoms' color is
  s <- ggprotein(tup()) + geom_backbone()
  script <- pymol_script(s + geom_residue(data = data.frame(site = "B:176"), mark = "stick", fill = "red"), "s.cif")
  expect_length(grep("^color ggp\\d+, .*resi 176\\) and sidechain and neighbor \\(polymer and not .*resi 176\\)\\)$", script), 1)
})

test_that("the camera takes in a nucleotide's base", {
  meta <- attr(ggprotein(tup())$data, "protein3d")
  r <- meta$structure$residues
  r <- r[r$nucleotide & r$chain == "E" & !is.na(r$gx), ]
  # each alone, whose backbone is one point
  framed <- vapply(seq_len(nrow(r)), function(i) {
    fit <- view_fit(meta, cbind(r[i, c("chain", "residue", "ins_code", "x", "y", "z")], structure = 1))
    off <- (unlist(r[i, c("gx", "gy", "gz")]) - fit$target) %*% t(meta$view$rotation)
    all(abs(off[1:2]) <= fit$half)
  }, NA)
  expect_true(all(framed))
})

test_that("a residue of a chain with no CA is one sphere in PyMOL, where the plot has it", {
  # R248 of chain A, its CA renamed as a chromophore's is
  s <- tup()
  row <- which(s$residues$chain == "A" & s$residues$residue == 248)
  lines <- strsplit(s$text, "\n", fixed = TRUE)[[1]]
  ca <- grep("^ATOM .* CA .* 248 +ARG A CA ", lines)
  lines[ca] <- gsub(" CA ", " CA1 ", lines[ca], fixed = TRUE)
  s$text <- paste(lines, collapse = "\n")
  atoms <- structure_atoms(s)$atoms
  expect_true("CA1" %in% atoms$atom[atoms$row == row])
  script <- pymol_script(ggprotein(s) + geom_backbone() + geom_residue(data = data.frame(site = "A:248")) +
    geom_residue_label(data = data.frame(site = "A:248")) + geom_distance("A:248", "A:273"), "s.cif")
  expect_length(grep("^pseudoatom point1, ", script), 1)
  expect_length(grep("^show spheres, .*(point1|resi 248)", script), 1)
  expect_match(grep("^label ", script, value = TRUE), "^label point1, ")
  expect_match(grep("^distance ", script, value = TRUE), "^distance d1, point1, .*resi 273")
})
