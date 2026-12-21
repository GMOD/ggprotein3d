test_that("TP53 hotspots map from the genome to residues", {
  tx <- tp53_tx()
  expect_equal(tx$strand, "-")
  expect_equal(max(tx$codons$protein_pos), 394) # 393 residues and the stop
  g <- genome_to_protein(tx, c(7674220, 7673802, 7675088, 7660000))
  expect_equal(g$protein_pos, c(248, 273, 175, NA))
  expect_equal(g$codon_base, c(2, 2, 2, NA))
  pg <- protein_to_genome(tx, c(1, 248))
  expect_equal(pg$start, c(7676592, 7674219))
  expect_equal(pg$end, c(7676594, 7674221))
})

test_that("genome_to_residue carries positions through to every chain", {
  m <- map_protein(tup(), p53())
  v <- data.frame(pos = c(7674220, 7673802), id = c("R248W", "R273H"))
  out <- genome_to_residue(v, tp53_tx(), m, chains = "all")
  expect_equal(nrow(out), 6)
  expect_equal(unique(out$id), c("R248W", "R273H"))
  expect_equal(out$residue[out$chain == "B"], c(248, 273))
  expect_equal(unique(out$aa), "R")
  a <- genome_to_residue(7674220, tp53_tx(), map_protein(af()))
  expect_gt(a$plddt, 90)
})

test_that("a codon split by an intron gives two genome pieces", {
  # g2p_mapper's README transcript: CDS 100-103 and 201-205, + strand
  cds <- data.frame(chrom = "chr1", start = c(100, 201), end = c(103, 205), strand = "+")
  tx <- transcript_map(cds)
  expect_equal(genome_to_protein(tx, 201)$protein_pos, 2)
  pg <- protein_to_genome(tx, 2)
  expect_equal(pg$start, c(103, 201))
  expect_equal(pg$end, c(103, 202))
})

test_that("GRanges CDS parts read as data frames do", {
  skip_if_not_installed("GenomicRanges")
  cds <- read.csv(ex("NM_000546.6.cds.csv"))
  gr <- GenomicRanges::GRanges(cds$chrom, IRanges::IRanges(cds$start, cds$end), strand = cds$strand)
  expect_equal(transcript_map(gr)$codons, tp53_tx()$codons)
})

test_that("CDS parts on two strands are refused", {
  cds <- data.frame(chrom = "chr1", start = c(1, 10), end = c(6, 15), strand = c("+", "-"))
  expect_error(transcript_map(cds), "one strand")
})

test_that("a counted partial first codon holds the codon's last bases", {
  # phase 2: the CDS starts two bases into its first codon
  cds <- data.frame(chrom = "chr1", start = c(100, 201), end = c(103, 205), strand = "+", phase = 2)
  tx <- transcript_map(cds)
  first <- tx$codons[tx$codons$protein_pos == 1, ]
  expect_equal(first$codon_base, c(2, 3))
  expect_equal(genome_to_residue(numeric(), tx, map_protein(af()))$protein_pos, integer())
})
