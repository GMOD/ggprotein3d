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

td <- function(f) test_path("testdata", f)

test_that("read_cds takes a transcript from RefSeq GFF3, GENCODE GFF3 and GTF", {
  refseq <- read_cds(ex("tp53_refseq.gff3.gz"), "NM_000546")
  expect_equal(unique(refseq$transcript), "NM_000546.6")
  expect_equal(nrow(refseq), 10)
  # the same CDS parts the hand-made table holds
  hand <- read.csv(ex("NM_000546.6.cds.csv"))
  expect_equal(sort(refseq$start), sort(hand$start))
  expect_equal(sort(refseq$end), sort(hand$end))
  gff <- read_cds(td("gapdh_gencode.gff3"), "ENST00000229239.10")
  gtf <- read_cds(td("gapdh_gencode.gtf"), "ENST00000229239")
  expect_equal(gff[, 1:5], gtf[, 1:5])
  expect_equal(nrow(gff), 8)
  expect_equal(gff$phase[1], 0L)
})

test_that("an id with a version matches only that version", {
  expect_error(read_cds(ex("tp53_refseq.gff3.gz"), "NM_000546.5"), "no CDS records for NM_000546.5")
  expect_error(read_cds(ex("tp53_refseq.gff3.gz"), "NM_9"), "no CDS records")
  expect_error(read_cds(ex("tp53_refseq.gff3.gz"), ""), "name the transcript")
})

test_that("an id two transcripts share is refused", {
  f <- tempfile(fileext = ".gff3")
  writeLines(c(
    "chr1\t.\tCDS\t1\t9\t.\t+\t0\tParent=tx1.1",
    "chr1\t.\tCDS\t1\t9\t.\t+\t0\tParent=tx1.2"
  ), f)
  expect_error(read_cds(f, "tx1"), "several transcripts: tx1.1, tx1.2")
  expect_equal(nrow(read_cds(f, "tx1.2")), 1)
})

test_that("transcript_map reads a file and translates from the genome on either strand", {
  tx <- transcript_map(ex("tp53_refseq.gff3.gz"), "NM_000546")
  expect_equal(tx$codons, tp53_tx()$codons)
  fa <- readLines(ex("tp53_hg38.fa.gz"))
  protein <- translate_transcript(tx, paste(fa[-1], collapse = ""), start = 7668401)
  expect_equal(protein, paste0(p53(), "*"))
  plus <- transcript_map(data.frame(chrom = "c", start = c(1, 8), end = c(4, 12), strand = "+"))
  expect_equal(translate_transcript(plus, "ATGGNNNCCTGG"), "MAW")
  expect_error(translate_transcript(tx, "ACGT", start = 7668401), "does not cover")
})


test_that("a position on another chromosome misses the transcript", {
  m <- map_protein(af())
  v <- data.frame(chrom = c("chr1", "17", "chr17", "NC_000017.11"), pos = 7674220, score = 1:4)
  expect_silent(out <- genome_to_residue(v, tp53_tx(), m))
  expect_equal(out$residue, c(NA, 248, 248, 248))
  expect_equal(out$score, 1:4)
  # an accession of another genome cannot be compared
  v$chrom <- "NC_000077.7"
  expect_warning(out <- genome_to_residue(v, tp53_tx(), m), "cannot tell whether")
  expect_equal(out$residue, rep(248, 4))
  skip_if_not_installed("GenomicRanges")
  gr <- GenomicRanges::GRanges(c("chr1", "chr17"), IRanges::IRanges(7674220, width = 1))
  expect_equal(genome_to_residue(gr, tp53_tx(), m)$residue, c(NA, 248))
})

test_that("genome_to_residue's columns stand in for the input's of the same name", {
  v <- data.frame(pos = c(7674220, 1), chain = "heavy", residue = 9)
  # a ligand has no label_seq_id either, and its B-factor is no position's pLDDT
  s <- af()
  ligand <- s$residues[1, ]
  ligand$polymer <- FALSE
  ligand$label_seq_id <- NA
  s$residues <- rbind(s$residues, ligand)
  out <- genome_to_residue(v, tp53_tx(), map_protein(s))
  expect_equal(anyDuplicated(names(out)), 0)
  expect_equal(out$residue, c(248, NA))
  expect_equal(is.na(out$plddt), c(FALSE, TRUE))
})

test_that("protein_to_genome of no positions has no rows", {
  none <- protein_to_genome(tp53_tx(), integer())
  expect_equal(nrow(none), 0)
  expect_named(none, c("protein_pos", "chrom", "start", "end", "strand"))
  expect_true(is.na(protein_to_genome(tp53_tx(), 9999)$start))
})

test_that("read_cds takes a versioned id from Ensembl's files", {
  row <- function(attr) paste("17\t.\tCDS\t1\t9\t.\t+\t.", attr, sep = "\t")
  gtf <- tempfile(fileext = ".gtf")
  writeLines(row('transcript_id "ENST1"; transcript_version "9";'), gtf)
  expect_equal(read_cds(gtf, "ENST1.9")$transcript, "ENST1.9")
  expect_error(read_cds(gtf, "ENST1.8"), "no CDS records")
  gff <- tempfile(fileext = ".gff3")
  writeLines(row("ID=CDS:ENSP1;Parent=transcript:ENST1;version=4"), gff)
  expect_message(cds <- read_cds(gff, "ENST1.9"), "no version for ENST1")
  expect_equal(cds$phase, 0L)
  expect_silent(read_cds(gff, "ENST1"))
})

test_that("a CDS table with GFF3's dot for a phase maps", {
  cds <- data.frame(chrom = "c", start = 1, end = 6, strand = "+", phase = ".")
  expect_equal(max(transcript_map(cds)$codons$protein_pos), 2)
})

test_that("coding_exons gives each coding exon's residues, a split codon in both", {
  e <- coding_exons(tp53_tx())
  expect_equal(nrow(e), 10)
  expect_equal(e$exon, 1:10)
  expect_true(all(diff(e$start) < 0)) # minus strand, so transcription runs down
  expect_equal(range(e$protein_start, e$protein_end), c(1, 394)) # the stop codon is 394
  # each exon starts on the residue after the last, or shares a split codon
  expect_true(all(e$protein_start[-1] - e$protein_end[-10] %in% 0:1))

  # exon 1 holds codon 1 and a base of codon 2, exon 2 the other two
  plus <- coding_exons(transcript_map(data.frame(chrom = "c", start = c(1, 8), end = c(4, 12), strand = "+")))
  expect_equal(plus$start, c(1, 8))
  expect_equal(plus$end, c(4, 12))
  expect_equal(plus$protein_start, c(1, 2))
  expect_equal(plus$protein_end, c(2, 3))
})

test_that("CDS parts of several transcripts, or of none, are refused", {
  two <- data.frame(chrom = "c", start = c(1, 1), end = c(6, 9), strand = "+", transcript = c("tx1", "tx2"))
  expect_error(transcript_map(two), "several transcripts: tx1, tx2")
  expect_error(transcript_map(two[0, ]), "no CDS parts")
  expect_error(transcript_map(data.frame(chrom = "c", start = c(1, NA), end = 6, strand = "+")), "start or an end")
  # as rtracklayer::import() names it, and a part that names none
  expect_error(transcript_map(setNames(two, sub("transcript", "transcript_id", names(two)))), "tx1, tx2")
  expect_silent(transcript_map(transform(two[c(1, 1), ], start = c(1, 7), end = c(6, 12), transcript = c("tx1", NA))))
  skip_if_not_installed("GenomicRanges")
  part <- GenomicRanges::GRanges("c", IRanges::IRanges(1, 6), strand = "+")
  # as GenomicFeatures::cdsBy() gives them
  by <- GenomicRanges::GRangesList(tx1 = part, tx2 = GenomicRanges::shift(part, 3))
  expect_error(transcript_map(by), "several transcripts: tx1, tx2")
  expect_equal(transcript_map(by[2])$codons, transcript_map(by[["tx2"]])$codons)
  imported <- c(part, GenomicRanges::shift(part, 3))
  imported$transcript_id <- c("tx1", "tx2")
  expect_error(transcript_map(imported), "several transcripts: tx1, tx2")
})

test_that("a position read as text is the position it says", {
  tx <- transcript_map(data.frame(chrom = "c", start = 99998, end = 100003, strand = "+"))
  # R writes the number 100000 as 1e+05
  expect_equal(genome_to_protein(tx, c("100000", "100003"))$protein_pos, 1:2)
  expect_equal(genome_to_residue(data.frame(pos = factor("100000")), tx, map_protein(af()))$codon_base, 3)
})

test_that("a stop codon inside a translated protein is said", {
  tx <- transcript_map(data.frame(chrom = "chrM", start = 1, end = 12, strand = "+"))
  # TGA is tryptophan to a vertebrate's mitochondrion
  expect_warning(protein <- translate_transcript(tx, "ATGTGACCTTAA"), "stop codon at residue 2 of 4")
  expect_equal(protein, "M*P*")
  expect_silent(translate_transcript(tx, "ATGTGGCCTTAA"))
})
