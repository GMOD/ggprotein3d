test_that("p53 maps to 1TUP's protein chains, past the DNA", {
  m <- map_protein(tup(), p53())
  expect_equal(m$entity, "3")
  expect_equal(m$chains, c("A", "B", "C"))
  expect_false(m$low_similarity)
  expect_equal(range(m$positions$protein_pos), c(94, 312))
  r <- protein_to_residue(m, c(248, 1))
  expect_equal(r$residue, c(248L, NA))
  expect_equal(r$label_seq_id, c(155L, NA))
  expect_equal(residue_to_protein(m, 273), 273)
  expect_match(m$description, "100% identity")
})

test_that("a chosen chain is aligned as chosen", {
  m <- map_protein(tup(), p53(), chain = "B")
  expect_equal(m$chain, "B")
  expect_error(map_protein(tup(), p53(), chain = "Z"), "no chain Z")
})

test_that("a structure alone maps to its own first protein", {
  m <- map_protein(af())
  expect_equal(nrow(m$positions), 393)
  expect_equal(m$positions$protein_pos, m$positions$residue)
})

test_that("an unrelated protein is flagged as possible chance", {
  m <- map_protein(af(), "GSGSGSGSWWWWHHHHHHKKKKPPPP")
  expect_true(m$low_similarity)
})

test_that("structure_residues adds protein positions on every mapped chain", {
  s <- tup()
  r <- structure_residues(s, map_protein(s, p53()))
  hit <- r[!is.na(r$protein_pos) & r$residue == 248, ]
  expect_setequal(hit$chain, c("A", "B", "C"))
  expect_true(all(is.na(r$protein_pos[r$chain %in% c("E", "F")])))
})
