library(ggplot2)

test_that("the 3D view paints each residue the plot's colour, or says how many it does not", {
  s <- tup()
  p <- function(...) ggprotein(s) + geom_backbone(...)
  exact <- list(
    chain = p(aes(colour = chain)),
    computed = p(aes(colour = factor(chain))),
    grouped = p(aes(colour = ifelse(chain %in% c("E", "F"), "DNA", paste("chain", chain)))),
    residue = p(aes(colour = residue)) + scale_colour_viridis_c(option = "turbo"),
    residue_number = p(aes(colour = residue), data = function(d) transform(d, residue = as.numeric(residue))),
    pronoun = p(aes(colour = .data[["b_factor"]])) + scale_colour_gradient2(midpoint = 20),
    residue_name = p(aes(colour = residue_name)),
    nucleotide = p(aes(colour = nucleotide)),
    limits = p(aes(colour = chain)) + scale_colour_manual(values = c(A = "red", B = "blue"), limits = "A", na.value = "grey30"),
    constant = ggprotein(s, aes(colour = chain)) + geom_backbone(colour = "red"),
    constant_beside_a_scale = ggprotein(s, aes(colour = chain)) + geom_backbone(colour = "red") + geom_point(),
    log = p(aes(colour = b_factor)) + scale_colour_viridis_c(transform = "log10"),
    # a ramp bent as the scale is, on a field of the plugin's own and a lookup
    log1p = ggprotein(af()) + geom_backbone(aes(colour = 10^(residue / 80))) + scale_colour_viridis_c(transform = "log1p"),
    log1p_copies = p(aes(colour = 10^(b_factor / 14) * (1 + (chain == "B")))) + scale_colour_viridis_c(transform = "log1p"),
    pseudo_log = p(aes(colour = b_factor)) + scale_colour_viridis_c(transform = "pseudo_log"),
    sqrt = p(aes(colour = b_factor)) + scale_colour_viridis_c(transform = "sqrt"),
    layers = p(colour = "grey80") + geom_backbone(data = ~ subset(.x, chain == "B"), colour = "red"),
    model = ggprotein(af()) + geom_backbone(aes(colour = plddt)) +
      scale_colour_gradientn(colours = c("blue", "white", "red"), values = c(0, 0.3, 1)),
    model_limits = ggprotein(af()) + geom_backbone(aes(colour = plddt)) + scale_colour_viridis_c(limits = c(50, 90)),
    model_column = ggprotein(af()) + geom_backbone(aes(colour = exon), data = function(d) transform(d, exon = residue %/% 50)),
    # a column of the user's by a field's name is the user's
    model_own = ggprotein(af()) + geom_backbone(aes(colour = b_factor), data = function(d) transform(d, b_factor = -residue)),
    # each panel a copy of the residues, the last panel's colours standing
    model_long = ggprotein(af()) + facet_wrap(~which) + geom_backbone(aes(colour = v), data = function(d) {
      rbind(transform(d, which = 1, v = residue), transform(d, which = 2, v = -residue))
    }),
    # what differs from one copy of the protein to another, or colours the DNA
    copies = p(aes(colour = residue - 100)),
    strands = p(aes(colour = ss)),
    stretch = p(colour = "blue") + geom_backbone(data = ~ subset(.x, residue %in% 100:120 & chain == "A"), colour = "red"),
    binned_reversed = p(aes(colour = b_factor)) + scale_colour_viridis_b(transform = "reverse"),
    binned_clipped = p(aes(colour = b_factor)) + scale_colour_viridis_b(limits = c(10, 40), oob = scales::censor),
    clipped = p(aes(colour = b_factor)) + scale_colour_viridis_c(limits = c(0, 40), na.value = "red"),
    bases = p(aes(colour = ifelse(nucleotide, residue_name, NA))),
    stretch_and_chains = p(aes(colour = ifelse(chain == "A" & residue %in% 100:110, "stretch", chain))),
    constant_and_ramp = p(colour = "blue") + geom_backbone(aes(colour = residue), data = ~ subset(.x, nucleotide))
  )
  for (name in names(exact)) expect_equal(painted_otherwise(exact[[!!name]]), c(painted = 0, said = 0))
  # beside a ramp the view has one colour for all the rest
  two <- p(colour = "blue") + geom_backbone(colour = "red", data = ~ subset(.x, chain == "A")) +
    geom_backbone(aes(colour = residue), data = ~ subset(.x, nucleotide))
  expect_equal(painted_otherwise(two), c(painted = 196, said = 196))
  # a log has no value for a negative, which draws as missing; ggplot2 warns of it
  negatives <- p(aes(colour = b_factor - 20)) + scale_colour_viridis_c(transform = "log10", na.value = "black")
  expect_equal(suppressWarnings(painted_otherwise(negatives)), c(painted = 0, said = 0))
  # nor does JSON carry an infinite value
  infinite <- p(aes(colour = ifelse(residue == 200, Inf, residue))) + scale_colour_viridis_c()
  expect_equal(painted_otherwise(infinite), c(painted = 0, said = 0))
  # a scale that bends where no ramp of the plugin's does
  late <- ggprotein(af()) + geom_backbone(aes(colour = residue)) + scale_colour_viridis_c(transform = scales::exp_trans(1.05))
  counts <- painted_otherwise(late)
  expect_gt(counts[["said"]], 0)
  expect_equal(counts[["painted"]], counts[["said"]])
  expect_warning(protein3d_spec(late), "none of its ramps bends as sharply")
  # PyMOL draws each residue in its own colour
  expect_silent(pymol_script(two, "s.cif"))
})

test_that("a lookup is keyed by site only where copies or other chains need it", {
  lookup <- function(p) protein3d_spec(p)$transform[[1]]
  on <- function(...) ggprotein(tup()) + geom_backbone(...)
  # by position, as its author would write it
  expect_null(lookup(on(aes(colour = protein_pos)))$from$key)
  expect_null(lookup(ggprotein(af()) + geom_backbone(aes(colour = residue %/% 50)))$from$key)
  by_site <- lookup(on(aes(colour = residue - 100)))
  expect_equal(by_site$from$key, "site")
  expect_length(by_site$from$values, 627)
  expect_equal(by_site$from$values[["B:248"]], 148)
  # over several structures, rows that name each but the first
  two <- ggprotein(list(a = tup(), b = tup())) + geom_backbone(aes(colour = ifelse(structure == "a", b_factor, -b_factor)))
  expect_silent(rows <- lookup(two))
  expect_equal(rows$fields, list("backbone"))
  first <- rows$from$values[[1]]
  expect_equal(names(first), c("site", "backbone"))
  last <- rows$from$values[[length(rows$from$values)]]
  expect_equal(last$structure, 1)
  expect_length(rows$from$values, 2 * 627)
})

test_that("the closest coloring keeps the plot's colours, then the most residues'", {
  field <- function(p) suppressWarnings(protein3d_spec(p))$encoding$color$field
  p <- ggprotein(tup())
  # the ramp and one of two flat colours, over a flat colour to each chain
  expect_equal(field(p + geom_backbone(colour = "blue") + geom_backbone(colour = "red", data = ~ subset(.x, chain == "A")) +
    geom_backbone(aes(colour = residue), data = ~ subset(.x, nucleotide))), "backbone")
  # a flat colour to each chain needs no lookup
  expect_equal(field(p + geom_backbone(aes(colour = factor(chain)))), "chain")
  # a score the DNA has none of is grey there in both
  expect_silent(protein3d_spec(p + geom_backbone(aes(colour = protein_pos))))
})
