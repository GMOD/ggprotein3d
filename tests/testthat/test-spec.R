library(ggplot2)

spec_of <- function(p, ...) protein3d_spec(p, ...)

test_that("a plugin field colours through the plugin's own field", {
  sp <- spec_of(ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_c(name = "pLDDT", limits = c(0, 100)))
  col <- sp$encoding$color
  expect_equal(col$field, "plddt")
  expect_equal(col$scale$type, "linear")
  expect_equal(c(col$scale$domainMin, col$scale$domainMax), c(0, 100))
  expect_equal(col$scale$range[[1]], "#440154")
  expect_equal(col$legend$title, "pLDDT")
  expect_null(sp$transform)
  expect_equal(sp$structures[[1]]$url, af_url)
})

test_that("a discrete scale becomes an ordinal scale with its colours", {
  sp <- spec_of(ggprotein(tup()) + geom_backbone(aes(colour = chain)) +
    scale_colour_manual(values = c(A = "red", B = "green", C = "blue", E = "grey", F = "grey"),
      labels = c(A = "p53 A", B = "p53 B", C = "p53 C", E = "DNA", F = "DNA")))
  s <- sp$encoding$color$scale
  expect_equal(sp$encoding$color$field, "chain")
  expect_equal(s$type, "ordinal")
  expect_equal(unlist(s$domain), c("A", "B", "C", "E", "F"))
  expect_equal(unlist(s$range), c("#FF0000", "#00FF00", "#0000FF", "#BEBEBE", "#BEBEBE"))
  expect_equal(unlist(s$names), c("p53 A", "p53 B", "p53 C", "DNA", "DNA"))
})

test_that("a column of the user's goes over as a lookup by protein position", {
  m <- map_protein(tup(), p53())
  score <- data.frame(protein_pos = 1:393, score = (1:393) / 393)
  expect_silent(sp <- spec_of(ggprotein(m) +
    geom_backbone(aes(colour = score), data = function(d) merge(d, score, all.x = TRUE)) +
    scale_colour_binned(breaks = c(0.3, 0.5, 0.7))))
  t <- sp$transform[[1]]
  expect_equal(t$type, "lookup")
  expect_equal(t$as, sp$encoding$color$field)
  # the residues the model resolves on the mapped chain
  pos <- as.integer(names(t$from$values))
  expect_true(all(pos >= 94 & pos <= 312))
  expect_true(248 %in% pos)
  expect_equal(t$from$values[["248"]], 248 / 393)
  s <- sp$encoding$color$scale
  expect_equal(s$type, "threshold")
  # the observed residues' scores span 0.24 to 0.74, so every break is inside
  expect_equal(unlist(s$domain), c(0.3, 0.5, 0.7), tolerance = 1e-6)
  expect_true(all(unlist(s$domain) > c(0.3, 0.5, 0.7)))
  expect_length(s$range, 4)
  expect_length(s$names, 4)
  expect_equal(sp$structures[[1]]$userProvidedTranscriptSequence, p53())
  expect_equal(sp$structures[[1]]$mappedEntityId, "3")
})

test_that("a local file travels inside the spec", {
  sp <- spec_of(ggprotein(tup()) + geom_backbone())
  expect_match(sp$structures[[1]]$data, "^data_1TUP")
  expect_equal(sp$structures[[1]]$fileName, "1TUP.cif.gz")
  expect_equal(sp$encoding$color$value, "#7A8BA3")
})

test_that("residue, label and distance layers become marks and distances", {
  hot <- data.frame(residue = c(175, 248), kind = c("structural", "contact"))
  sp <- spec_of(ggprotein(af()) + geom_backbone() +
    geom_residue(aes(fill = kind), data = hot, size = 6) +
    scale_fill_manual(values = c(structural = "orange", contact = "#d1007a")) +
    geom_residue(data = data.frame(residue = 1), mark = "stick") +
    geom_residue_label(data = hot) +
    geom_distance("A:175", "A:248"))
  spheres <- Filter(function(m) identical(m$mark, "sphere"), sp$marks)
  expect_equal(vapply(spheres, `[[`, "", "site"), c("A:175", "A:248"))
  expect_equal(spheres[[1]]$encoding$color, list(value = "#FFA500", name = "structural"))
  expect_equal(spheres[[1]]$encoding$size$value, 2)
  sticks <- Filter(function(m) identical(m$mark, "stick"), sp$marks)
  expect_equal(sticks[[1]]$site, "A:1")
  texts <- Filter(function(m) identical(m$mark, "text"), sp$marks)
  expect_equal(vapply(texts, function(m) m$encoding$text$value, ""), c("R175", "R248"))
  expect_equal(sp$distances[[1]][c("a", "b")], list(a = "A:175", b = "A:248"))
  # PyMOL's own fields stay out of the plugin's spec, whose schema refuses them
  expect_false(any(startsWith(unlist(lapply(c(sp$marks, sp$distances), names)), ".")))
})

test_that("the camera sees what the plot draws", {
  p <- ggprotein(af(), view = protein_view(turn = 40, tilt = -20))
  cam <- spec_of(p + geom_backbone())$camera
  meta <- attr(p$data, "protein3d")
  pos <- unlist(cam$position)
  target <- unlist(cam$target)
  up <- unlist(cam$up)
  expect_null(names(cam$position))
  # looking from the eye to the target is looking down the plot's depth axis
  dir <- (target - pos) / sqrt(sum((target - pos)^2))
  expect_equal(dir, -meta$view$rotation[3, ], tolerance = 1e-9)
  expect_equal(up, meta$view$rotation[2, ], tolerance = 1e-9)
  expect_equal(cam$mode, "orthographic")
})

test_that("protein3d_url puts the spec in the fragment", {
  u <- protein3d_url(ggprotein(af()) + geom_backbone(), surface = 0.3)
  expect_match(u, "^https://jbrowse.org/code/jb2/main/#config=%2Fucsc%2Fhg38%2Fconfig.json&session=spec-")
  spec <- jsonlite::fromJSON(utils::URLdecode(sub(".*session=spec-", "", u)), simplifyVector = FALSE)
  expect_equal(spec$views[[1]]$type, "ProteinView")
  expect_equal(spec$views[[1]]$surface$encoding$opacity$value, 0.3)
  w <- protein3d(ggprotein(af()) + geom_backbone())
  expect_s3_class(w, "htmlwidget")
})

test_that("protein3d refuses a plot that is not a ggprotein", {
  expect_error(protein3d_spec(ggplot(mtcars)), "ggprotein")
})

# The plugin's threshold scale: the first cut a value reaches, from the left
threshold_colour <- function(s, v) unlist(s$range)[findInterval(v, unlist(s$domain)) + 1]
# The plugin's linear ramp: evenly spaced colours between the domain's ends
ramp_colour <- function(s, v) {
  r <- unlist(s$range)
  t <- (v - s$domainMin) / (s$domainMax - s$domainMin)
  r[round(t * (length(r) - 1)) + 1]
}

test_that("a value on a break falls in the bin ggplot2 puts it in", {
  p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_b(breaks = c(50, 70, 90))
  s <- spec_of(p)$encoding$color$scale
  sc <- ggplot_build(p)$plot$scales$get_scales("colour")
  for (v in c(50, 70, 70.001, 90, 95)) {
    expect_equal(threshold_colour(s, v), hex(sc$map(v)), info = v)
  }
  expect_equal(unlist(s$names), c("\u2264 50", "50 \u2013 70", "70 \u2013 90", "> 90"))
})

test_that("a reversed binned scale puts a value on a break in the bin ggplot2 does", {
  p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_b(breaks = c(50, 70, 90), transform = "reverse")
  s <- spec_of(p)$encoding$color$scale
  sc <- ggplot_build(p)$plot$scales$get_scales("colour")
  for (v in c(49.999, 50, 70, 90, 95)) {
    expect_equal(threshold_colour(s, v), hex(sc$map(sc$transform(v))), info = v)
  }
  expect_equal(unlist(s$names), c("< 50", "50 \u2013 70", "70 \u2013 90", "\u2265 90"))
  one <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) + scale_colour_viridis_b(breaks = NULL, transform = "reverse")
  s <- spec_of(one)$encoding$color$scale
  expect_lt(s$domainMin, s$domainMax)
})

test_that("a binned scale's labels stay on the breaks they were given with", {
  names_of <- function(...) {
    p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) + scale_colour_viridis_b(...)
    unlist(spec_of(p)$encoding$color$scale$names)
  }
  said <- c("fifty", "seventy", "ninety")
  expect_equal(names_of(breaks = c(50, 70, 90), labels = said, transform = "reverse"),
    c("< fifty", "fifty \u2013 seventy", "seventy \u2013 ninety", "\u2265 ninety"))
  expect_equal(names_of(breaks = c(90, 50, 70), labels = said[c(3, 1, 2)]),
    c("\u2264 fifty", "fifty \u2013 seventy", "seventy \u2013 ninety", "> ninety"))
})

test_that("a layer that relabels the structures still says which is which", {
  p <- ggprotein(list(crystal = tup(), model = af())) + geom_backbone(aes(colour = structure),
    data = \(d) transform(d, structure = factor(structure, labels = c("X-ray", "AlphaFold"))))
  plain <- ggprotein(list(crystal = tup(), model = af())) + geom_backbone(aes(colour = structure))
  paint <- function(p) suppressWarnings(protein3d_spec(p))$encoding$color$scale$range
  expect_equal(paint(p), paint(plain))
  expect_no_match(pymol_script(p, c("a.cif", "b.cif")), "NA", fixed = TRUE)
})

test_that("a mapping onto RNA in a PDB file goes to 3D", {
  bases <- strsplit("GCGGAUUUAGCUCAGUUGGG", "")[[1]]
  atoms <- c("P", "C4'", "C3'", "C1'")
  at <- expand.grid(atom = seq_along(atoms), i = seq_along(bases))
  lines <- sprintf("ATOM  %5d  %-3s   %s A%4d    %8.3f%8.3f%8.3f  1.00 20.00           %s",
    seq_len(nrow(at)), atoms[at$atom], bases[at$i], at$i, 8 * cos(at$i / 2), 8 * sin(at$i / 2),
    3 * at$i + at$atom / 2, substr(atoms[at$atom], 1, 1))
  file <- withr::local_tempfile(lines = c(lines, "TER", "END"), fileext = ".pdb")
  s <- read_structure(file)
  m <- map_protein(s, s$entities$sequence[1], chain = "A")
  expect_true(s$entities$nucleic_acid[1])
  spec <- suppressWarnings(protein3d_spec(ggprotein(m) + geom_backbone()))
  expect_type(spec, "list")
})

test_that("reversed and transformed scales paint as the plot does", {
  for (trans in c("reverse", "sqrt")) {
    p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
      scale_colour_viridis_c(transform = trans, limits = c(40, 100), oob = scales::squish)
    s <- spec_of(p)$encoding$color$scale
    expect_lt(s$domainMin, s$domainMax)
    expect_equal(s$type, "linear")
    sc <- ggplot_build(p)$plot$scales$get_scales("colour")
    for (v in c(40, 55, 70, 85, 100)) {
      expect_equal(ramp_colour(s, v), hex(sc$map(sc$transform(v))), info = paste(trans, v))
    }
  }
  s <- spec_of(ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_c(transform = "log10"))$encoding$color$scale
  expect_equal(s$type, "log")
})

test_that("values outside the limits go over missing, painted as na.value", {
  p <- ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_c(limits = c(50, 90), na.value = "grey80")
  sp <- spec_of(p)
  expect_equal(sp$encoding$color$field, "backbone")
  vals <- unlist(sp$transform[[1]]$from$values)
  expect_true(all(vals >= 50 & vals <= 90))
  expect_lt(length(vals), 393)
  expect_equal(sp$encoding$color$scale$invalid, "#CCCCCC")
  # squished values keep the plugin's own field
  sq <- spec_of(ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
    scale_colour_viridis_c(limits = c(50, 90), oob = scales::squish))
  expect_null(sq$transform)
})

test_that("a logical colour goes over as the strings its domain names", {
  sp <- spec_of(ggprotein(af()) + geom_backbone(aes(colour = residue > 100)))
  vals <- unlist(sp$transform[[1]]$from$values)
  expect_setequal(unique(vals), c("FALSE", "TRUE"))
  expect_equal(unlist(sp$encoding$color$scale$domain), c("FALSE", "TRUE"))
})

test_that("a chain without an id is left out of the 3D view, with a warning", {
  lines <- c(
    "ATOM      1  CA  MET    10       0.000   0.000   0.000  1.00 20.00           C",
    "ATOM      2  CA  GLY    11       3.800   0.000   0.000  1.00 30.00           C",
    "ATOM      3  CA  ALA    12       7.600   0.000   0.000  1.00 40.00           C"
  )
  f <- tempfile(fileext = ".pdb")
  writeLines(lines, f)
  p <- ggprotein(read_structure(f)) + geom_backbone() + geom_residue(data = ~ .x[1, ])
  expect_warning(sp <- spec_of(p), "without an id")
  expect_null(sp$marks)
})

test_that("several backbones reach the view as one coloring", {
  over <- function(s, ..., keep) ggprotein(s) + geom_backbone(...) + geom_backbone(data = keep, colour = "red")
  # one colour to a chain
  color <- protein3d_spec(over(tup(), colour = "grey80", keep = ~ subset(.x, chain == "A")))$encoding$color
  expect_equal(color$field, "chain")
  expect_equal(unlist(color$scale$range[match(c("A", "B"), color$scale$domain)]), c("#FF0000", "#CCCCCC"))
  # a stretch of the protein in its own
  domain <- ~ subset(.x, residue %in% 100:290)
  spec <- protein3d_spec(over(af(), colour = "grey80", keep = domain))
  values <- unlist(spec$transform[[1]]$from$values)
  expect_equal(unname(values[c("50", "200")]), c("grey80", "red"))
  expect_equal(unlist(spec$encoding$color$scale[c("domain", "range")], use.names = FALSE), c("grey80", "red", "#CCCCCC", "#FF0000"))
  # over a continuous scale, the residues the scale does not colour
  expect_silent(spec <- protein3d_spec(over(af(), aes(colour = plddt), keep = domain)))
  expect_equal(spec$encoding$color$scale$type, "linear")
  expect_equal(spec$encoding$color$scale$invalid, "#FF0000")
  expect_false("200" %in% names(spec$transform[[1]]$from$values))
  # a stretch of one copy alone, by site
  p <- over(tup(), colour = "grey80", keep = ~ subset(.x, chain == "A" & residue < 120))
  expect_silent(spec <- protein3d_spec(p))
  expect_equal(unlist(spec$transform[[1]]$from$values[c("A:119", "B:119", "E:1001")], use.names = FALSE), c("red", "grey80", "grey80"))
})

test_that("colours named by the data or a constant reach the view", {
  s <- af()
  expect_equal(protein3d_spec(ggprotein(s) + geom_backbone(aes(colour = "wt")))$encoding$color$value, "#F8766D")
  named <- list(
    ggprotein(s) + geom_backbone(aes(colour = ifelse(plddt > 70, "blue", "orange"))) + scale_colour_identity(),
    ggprotein(s) + geom_backbone(aes(colour = I(ifelse(plddt > 70, "blue", "orange"))))
  )
  for (p in named) {
    color <- protein3d_spec(p)$encoding$color
    expect_setequal(unlist(color$scale$range), c("#0000FF", "#FFA500"))
    expect_equal(backbone_residues(p)$colour[200], "#0000FF")
  }
  p <- ggprotein(s) + geom_backbone(aes(colour = plddt)) + scale_colour_binned(breaks = NULL)
  expect_length(unique(unlist(protein3d_spec(p)$encoding$color$scale$range)), 1)
})

test_that("a mark in every facet is one mark in the view", {
  p <- ggprotein(af()) + geom_backbone() +
    geom_residue(data = data.frame(residue = c(175, 248), k = c("a", "b"))) +
    geom_residue_label(data = data.frame(residue = 273)) + geom_distance("A:175", "A:248") + facet_wrap(~k)
  expect_warning(spec <- protein3d_spec(p), "one picture")
  expect_length(spec$marks, 3)
  expect_length(spec$distances, 1)
})

test_that("the camera sees a superposed structure where its file has it", {
  fit <- suppressMessages(superpose(af(), tup()))
  spec <- protein3d_spec(ggprotein(fit) + geom_backbone())
  # up the page is the file's own coordinates along the camera's up
  up <- function(spec, r) drop(as.matrix(r[, c("x", "y", "z")]) %*% unlist(spec$camera$up))
  py <- ggprotein(fit)$data$py
  expect_equal(diff(up(spec, af()$residues)), diff(py), tolerance = 1e-6)
  # and the camera aims at the middle of the page
  aim <- sum(unlist(spec$camera$target) * unlist(spec$camera$up))
  expect_equal(aim, mean(range(up(spec, af()$residues))), tolerance = 1e-6)
  expect_equal(unlist(protein3d_spec(ggprotein(list(fit, tup())) + geom_backbone(aes(colour = structure)))$camera$up),
    unlist(spec$camera$up))
})

test_that("a backbone's alpha is said to stay in the plot", {
  expect_warning(protein3d_spec(ggprotein(af()) + geom_backbone(alpha = 0.3)), "takes no alpha")
})

test_that("a chain or structure's entry in the key is the plot's", {
  scale <- function(p) protein3d_spec(p)$encoding$color
  p <- ggprotein(tup())
  # in the plot's order, by its labels
  color <- scale(p + geom_backbone(aes(colour = ifelse(nucleotide, "DNA", paste("p53", chain)))) + labs(colour = "part"))
  expect_equal(unlist(color$scale$names), c("DNA", "DNA", "p53 A", "p53 B", "p53 C"))
  expect_equal(color$legend$title, "part")
  # a value to a chain is written beside it
  color <- scale(p + geom_backbone(aes(colour = c(A = 1.5, B = 2, C = 3, E = 4, F = 5)[chain])))
  expect_equal(unlist(color$scale$names)[1:2], c("A (1.5)", "B (2.0)"))
  # chains of several structures alike
  both <- ggprotein(list(a = tup(), b = tup())) + geom_backbone(aes(colour = ifelse(nucleotide, "DNA", "p53")))
  expect_silent(color <- scale(both))
  expect_equal(color$field, "chain")
})

test_that("pLDDT on a crystal beside a model is said to be grey", {
  p <- ggprotein(list(model = af(), crystal = tup())) + geom_backbone(aes(colour = plddt))
  expect_silent(spec <- protein3d_spec(p))
  expect_equal(spec$encoding$color$field, "plddt")
  # the plugin's own field leaves the crystal its grey, so another colour takes a lookup
  expect_silent(spec <- protein3d_spec(p + scale_colour_viridis_c(na.value = "black")))
  expect_equal(spec$encoding$color$scale$invalid, "#000000")
  expect_equal(spec$transform[[1]]$from$key, "site")
})

test_that("dates and blank names go over as the plugin takes them", {
  day <- function(d) transform(d, day = as.Date("2026-01-01") + residue)
  color <- protein3d_spec(ggprotein(af()) + geom_backbone(aes(colour = day), data = day))$encoding$color
  expect_equal(color$scale$domainMin, as.numeric(as.Date("2026-01-02")))
  expect_equal(color$scale$names, list("2026-01-02", "2027-01-29"))
  spec <- protein3d_spec(ggprotein(af()) + geom_backbone(aes(colour = ifelse(residue > 100, "tail", ""))))
  expect_equal(unlist(spec$encoding$color$scale$domain), c("(blank)", "tail"))
  expect_equal(spec$transform[[1]]$from$values[["1"]], "(blank)")
  hot <- data.frame(residue = c(175, 248), k = c("", "b"))
  marks <- protein3d_spec(ggprotein(af()) + geom_backbone() + geom_residue(aes(fill = k), data = hot) +
    geom_residue_label(aes(label = k), data = hot))$marks
  expect_equal(lapply(marks, function(m) m$encoding$color$name), list(NULL, "b", NULL))
  expect_equal(marks[[3]]$encoding$text$value, "b")
})

test_that("each of several structures in one colour is coloured by structure", {
  two <- ggprotein(list(a = af(), b = af()))
  p <- two + geom_backbone(colour = "red", data = ~ subset(.x, structure == "a")) +
    geom_backbone(colour = "blue", data = ~ subset(.x, structure == "b"))
  expect_silent(color <- protein3d_spec(p)$encoding$color)
  expect_equal(color$field, "structure")
  expect_equal(unlist(color$scale$range), c("#FF0000", "#0000FF"))
  # a data function that loses the plot's attributes, as merge() does
  scores <- data.frame(residue = 1:393, v = 1:393)
  expect_silent(spec <- protein3d_spec(two + geom_backbone(aes(colour = v), data = function(d) merge(d, scores))))
  expect_equal(names(spec$transform[[1]]$from$values), as.character(1:393))
  # one the plot draws nothing of is hidden, but for one a mark is on
  shows <- function(p) vapply(protein3d_spec(p)$structures, function(s) s$show %||% TRUE, NA)
  first <- two + geom_backbone(data = ~ subset(.x, structure == "a"))
  expect_equal(shows(first), c(TRUE, FALSE))
  expect_warning(marked <- shows(first + geom_residue(data = data.frame(structure = "b", residue = 175))), "b is drawn whole")
  expect_equal(marked, c(TRUE, TRUE))
})

test_that("the view builds every chain the plot has", {
  sp <- protein3d_spec(ggprotein(list(a = af(), b = tup())) + geom_backbone(aes(colour = structure)))
  expect_equal(vapply(sp$structures, `[[`, "", "assembly"), rep("deposited", 2))
})

test_that("a mark is named by its own level", {
  marks <- function(..., fill = c("red", "blue", "red")) {
    d <- data.frame(residue = c(175, 248, 273), k = c("a", "b", "c"))
    protein3d_spec(ggprotein(af()) + geom_backbone() + geom_residue(aes(fill = k), data = d) +
      scale_fill_manual(values = fill, ...))$marks
  }
  name <- function(marks) vapply(marks, function(m) m$encoding$color$name %||% "", "")
  expect_equal(name(marks()), c("a", "b", "c"))
  # the plugin's key takes one color to a name
  expect_equal(name(marks(labels = c("x", "x", "y"))), c("x", "", "y"))
  one <- ggprotein(af()) + geom_backbone() + geom_residue(aes(fill = "hot"), data = data.frame(residue = c(175, 248)))
  expect_equal(name(protein3d_spec(one)$marks), c("hot", "hot"))
})

test_that("a residue with no fill is left out, as the plot leaves it out", {
  d <- data.frame(residue = c(175, 248), v = c(NA, 1))
  p <- ggprotein(af()) + geom_backbone() + geom_residue(aes(fill = v), data = d) + scale_fill_viridis_c(na.value = NA)
  expect_equal(vapply(protein3d_spec(p)$marks, `[[`, "", "site"), "A:248")
})

test_that("each distance keeps its colour", {
  p <- ggprotein(af()) + geom_backbone() + geom_distance(c("A:175", "A:248"), c("A:248", "A:273"), colour = c("red", "blue"))
  expect_equal(vapply(protein3d_spec(p)$distances, function(d) d$encoding$color$value, ""), c("#FF0000", "#0000FF"))
})

test_that("what the 3D view cannot draw is said", {
  hot <- data.frame(residue = c(175, 248), k = c("a", "b"))
  p <- ggprotein(af()) + geom_backbone()
  expect_warning(protein3d_spec(p + geom_residue(data = hot, alpha = 0.3)), "marks are opaque")
  big <- p + geom_residue(data = hot, size = 12)
  expect_warning(spec <- protein3d_spec(big), "2 mark\\(s\\) are smaller")
  expect_equal(spec$marks[[1]]$encoding$size$value, 3)
  facets <- p + geom_residue(data = hot) + facet_wrap(~k)
  expect_warning(protein3d_spec(facets), "one picture")
  expect_warning(pymol_script(facets, "s.cif"), "one picture")
  # the same marks in every panel are the one picture
  expect_silent(protein3d_spec(p + geom_residue(data = hot["residue"]) +
    geom_blank(aes(x = 0, y = 0), data = hot, inherit.aes = FALSE) + facet_wrap(~k)))
  uneven <- ggprotein(tup()) + geom_backbone(data = ~ subset(.x, chain == "B" | chain == "A" & residue < 200))
  # which no stretch says of both chains, so a column does
  expect_silent(spec <- protein3d_spec(uneven))
  expect_equal(spec$structures[[1]]$filter, list(list(field = "drawn", valid = TRUE)))
  drawn <- names(spec$transform[[1]]$from$values)
  expect_true(all(c("A:199", "B:289") %in% drawn))
  expect_false("A:200" %in% drawn)
  expect_silent(pymol_script(uneven, "s.cif"))
  # copies that resolve different residues of one stretch share its filter
  expect_silent(spec <- protein3d_spec(ggprotein(tup()) + geom_backbone(data = ~ subset(.x, !nucleotide & residue >= 100))))
  expect_equal(spec$structures[[1]]$filter[[1]]$gte, 100)
})

# A PDB file of CA atoms, a row of `residues` each
ca_structure <- function(residues, before = character(), after = character(), record = "ATOM  ", name = " CA ") {
  f <- tempfile(fileext = ".pdb")
  rows <- sprintf("%s%5d %s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C", record,
    seq_len(nrow(residues)), name, residues$comp, residues$chain, residues$residue, residues$x, 0, 0)
  writeLines(c(before, rows, after), f)
  read_structure(f)
}

test_that("a structure of one residue, or of a ligand alone, has a camera off its target", {
  one <- ca_structure(data.frame(comp = "GLY", chain = "A", residue = 10, x = 5))
  ligand <- ca_structure(data.frame(comp = "ZN", chain = "A", residue = 1, x = 5), record = "HETATM", name = "ZN  ")
  for (s in list(one, ligand)) {
    p <- ggprotein(s) + geom_residue()
    expect_silent(camera <- spec_of(p)$camera)
    expect_equal(unlist(camera$target), c(5, 0, 0))
    expect_gt(sqrt(sum((unlist(camera$position) - unlist(camera$target))^2)), 1)
    expect_silent(pymol_script(p, "s.pdb"))
  }
})

test_that("the view colours the copy of the protein the plot's mapping is on", {
  comps <- c("GLY", "TRP", "ALA", "HIS", "LYS", "PHE")
  copies <- ca_structure(data.frame(comp = rep(comps, 2), chain = rep(c("A", "B"), each = 6), residue = rep(1:6, 2), x = 1:12 * 3.8))
  coloured <- function(...) {
    sp <- spec_of(ggprotein(map_protein(copies, "GWAHKF", ...)) + geom_backbone(aes(colour = protein_pos)))
    sp$transform[[1]]$from
  }
  # the view finds the protein's chain itself, and in a PDB file each is an entity
  expect_null(coloured()$key)
  by_site <- coloured(chain = "B")
  expect_equal(by_site$key, "site")
  expect_equal(by_site$values[["B:2"]], 2)
  expect_false("A:2" %in% names(by_site$values))
})

test_that("the view aligns by the mapping's algorithm", {
  algorithm <- function(...) spec_of(ggprotein(map_protein(tup(), p53(), ...)) + geom_backbone())$alignmentAlgorithm
  expect_null(algorithm())
  expect_equal(algorithm(algorithm = "needleman_wunsch"), "needleman_wunsch")
})

test_that("an ensemble's models are said to draw over one another in the view", {
  row <- data.frame(comp = c("GLY", "ALA"), chain = "A", residue = 1:2, x = c(0, 3.8))
  atoms <- c("ATOM      1  CA  GLY A   1       0.000   1.000   0.000  1.00 20.00           C", "ENDMDL")
  s <- ca_structure(row, before = "MODEL        1", after = c("ENDMDL", "MODEL        2", atoms))
  expect_equal(s$models, 2)
  expect_equal(nrow(s$residues), 2)
  said <- capture_warnings(spec_of(ggprotein(s) + geom_backbone(alpha = 0.5)))
  expect_match(said, "all 2 models", all = FALSE)
  expect_match(said, "takes no alpha", all = FALSE)
  expect_equal(af()$models, 1)
})

test_that("a column of the user's named structure is theirs in a plot of one structure", {
  named <- function(d, as = identity) transform(d, structure = as(ifelse(ss == "H", "helix", "other")))
  for (as in list(identity, factor)) {
    p <- ggprotein(af()) + geom_backbone(aes(colour = structure), data = function(d) named(d, as)) +
      geom_residue(data = ~ subset(named(.x, as), residue == 175))
    expect_silent(spec <- spec_of(p))
    expect_equal(spec$transform[[1]]$from$values[["340"]], "helix")
    expect_null(spec$marks[[1]]$structure)
    expect_equal(painted_otherwise(p), c(painted = 0, said = 0))
    expect_silent(pymol_script(p, "s.cif"))
  }
})
