library(ggplot2)

test_that("the PyMOL script colours each residue as the plot does", {
  p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_binned(breaks = c(50, 70, 90), type = "viridis")
  script <- pymol_script(p, structure_file = "s.cif")
  defs <- grep("^set_color ggp\\d+", script, value = TRUE)
  expect_length(defs, 4)
  cols <- residue_colours(p)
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
    pymol_view(attr(p$data, "protein3d"), 4 / 3)), ",")[[1]])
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
  proj <- sweep(as.matrix(r[r$polymer, c("x", "y", "z")]), 2, f$target) %*% t(meta$view$rotation)
  # the target sits mid-extent on the page, not on chain A
  expect_equal(unname((apply(proj[, 1:2], 2, min) + apply(proj[, 1:2], 2, max)) / 2), c(0, 0), tolerance = 1e-9)
})
