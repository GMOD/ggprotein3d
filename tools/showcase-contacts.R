# Draws docs/showcase.md's BPTI figure: which residues touch, read from the
# sequences of its Pfam family alone by mean-field direct coupling analysis
# (Morcos et al. 2011), and checked against the crystal. Needs patchwork.
#   Rscript tools/showcase-contacts.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# --- the family's alignment, on the columns bovine BPTI fills ---------------
pfam <- file.path(out, "PF00014.full.gz")
if (!file.exists(pfam)) {
  curl::curl_download(paste0("https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF00014/",
    "?annotation=alignment:full&download"), pfam)
}
lines <- readLines(gzfile(pfam))
lines <- lines[nzchar(lines) & !grepl("^(#|//)", lines)]
rows <- sub("^\\S+\\s+", "", lines)
letters_at <- matrix(charToRaw(paste(rows, collapse = "")), ncol = length(rows))
bpti <- letters_at[, grep("^BPT1_BOVIN/", lines)]
letters_at <- letters_at[bpti >= charToRaw("A") & bpti <= charToRaw("Z"), ]
AA <- "ACDEFGHIKLMNPQRSTVWY"
x <- matrix(match(letters_at, charToRaw(AA), nomatch = 21L), nrow(letters_at)) # 21 is a gap
x <- x[, colMeans(x == 21L) < 0.2]
x <- x[, !duplicated(t(x))]
found <- ncol(x)
# the weights take time as the square of the number of sequences, so 8,000 of
# the 30,000 are used; another 8,000 moves a pair or two in or out of the top
set.seed(1)
x <- x[, sort(sample(found, min(found, 8000)))]
len <- nrow(x)

# --- how strongly each two columns are coupled ------------------------------
couplings <- function(x, q = 21, pseudo = 0.5) {
  # a sequence counts for less the more there are at least 80% like it
  w <- unlist(parallel::mclapply(seq_len(ncol(x)), function(k) 1 / sum(colSums(x == x[, k]) >= 0.8 * nrow(x)),
    mc.cores = 4))
  at <- which(x < q, arr.ind = TRUE)
  seen <- matrix(0, ncol(x), nrow(x) * (q - 1))
  seen[cbind(at[, 2], (at[, 1] - 1) * (q - 1) + x[at])] <- 1
  one <- (1 - pseudo) * colSums(seen * w) / sum(w) + pseudo / q
  two <- (1 - pseudo) * crossprod(seen * sqrt(w)) / sum(w) + pseudo / q^2
  block <- function(i) (i - 1) * (q - 1) + seq_len(q - 1)
  for (i in seq_len(nrow(x))) two[block(i), block(i)] <- diag(one[block(i)])
  # the inverse leaves the direct couplings, without those that pass through
  # a third column
  j <- -solve(two - tcrossprod(one))
  strength <- matrix(NA, nrow(x), nrow(x))
  for (a in seq_len(nrow(x) - 1)) for (b in (a + 1):nrow(x)) {
    e <- rbind(cbind(j[block(a), block(b)], 0), 0)
    e <- e - outer(rowMeans(e), colMeans(e), "+") + mean(e)
    strength[a, b] <- strength[b, a] <- sqrt(sum(e^2))
  }
  m <- rowMeans(strength, na.rm = TRUE)
  strength - outer(m, m) / mean(strength, na.rm = TRUE)
}
cache <- file.path(out, "couplings.rds")
if (!file.exists(cache)) saveRDS(couplings(x), cache)
score <- readRDS(cache)

# --- the crystal, to check them against -------------------------------------
crystal <- pdb_structure("5PTI")
r <- crystal$residues[crystal$residues$polymer, ]
family <- rawToChar(bpti[bpti >= charToRaw("A") & bpti <= charToRaw("Z")])
r <- r[regexpr(family, paste(r$aa, collapse = "")) + seq_len(len) - 1, ]
apart <- as.matrix(dist(r[c("x", "y", "z")]))
pairs <- as.data.frame(which(upper.tri(score), arr.ind = TRUE))
pairs$score <- score[as.matrix(pairs[1:2])]
pairs$apart <- apart[as.matrix(pairs[1:2])]
pairs$a <- r$residue[pairs$row]
pairs$b <- r$residue[pairs$col]
pairs <- pairs[pairs$b - pairs$a >= 5, ]
pairs <- pairs[order(-pairs$score), ]
top <- head(pairs, len / 2)
top$kind <- ifelse(paste(top$a, top$b) %in% c("5 55", "14 38", "30 51"), "disulfide",
  ifelse(top$apart < 10, "within 10 \u00c5", "farther"))
message(sprintf("%d sequences, %d used; top %d pairs: %d within 10 A, %d within 8 A; all pairs: %.0f%% and %.0f%%",
  found, ncol(x), nrow(top), sum(top$apart < 10), sum(top$apart < 8),
  100 * mean(pairs$apart < 10), 100 * mean(pairs$apart < 8)))
print(table(top$kind))
# every way to pair the six cysteines, not only the three that are bonded
cysteines <- c(5, 14, 30, 38, 51, 55)
pairs$rank <- seq_len(nrow(pairs))
print(pairs[pairs$a %in% cysteines & pairs$b %in% cysteines, c("a", "b", "rank", "apart")],
  row.names = FALSE, digits = 2)

# --- the figure -------------------------------------------------------------
kinds <- setNames(c("#e6a100", "#1b7f79", "#c0143c"), c("disulfide", "within 10 \u00c5", "farther"))
kind_scale <- function(...) scale_colour_manual(values = kinds, breaks = names(kinds), name = NULL, ...)
small <- theme_minimal(base_size = 9) + theme(panel.grid = element_blank())
shown <- x[, sample(ncol(x), 120)]
classes <- c(C = "Cys", A = "hydrophobic", I = "hydrophobic", L = "hydrophobic", M = "hydrophobic",
  V = "hydrophobic", F = "aromatic", W = "aromatic", Y = "aromatic", K = "charged", R = "charged",
  D = "charged", E = "charged", G = "Gly, Pro", P = "Gly, Pro",
  S = "polar", T = "polar", N = "polar", Q = "polar", H = "polar")
tiles <- data.frame(residue = r$residue[row(shown)], sequence = as.vector(col(shown)),
  class = classes[strsplit(paste0(AA, "-"), "")[[1]][shown]])
alignment <- ggplot(tiles, aes(residue, sequence, fill = class)) +
  geom_raster() +
  scale_fill_manual(values = c(Cys = "#e6a100", hydrophobic = "#9db7d5", aromatic = "#5b7fa8",
    charged = "#d9a5a0", `Gly, Pro` = "#b9cfae", polar = "#d6cde4"),
    na.value = "white", breaks = c("Cys", "aromatic", "hydrophobic", "charged", "polar", "Gly, Pro"), name = NULL) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "BPTI residue", y = sprintf("120 of %s sequences", format(found, big.mark = ","))) +
  small + theme(axis.text.y = element_blank(), legend.position = "bottom", legend.key.size = unit(3, "mm")) +
  guides(fill = guide_legend(nrow = 2))
touching <- as.data.frame(which(apart < 10 & abs(row(apart) - col(apart)) >= 5, arr.ind = TRUE))
touching <- touching[touching$row < touching$col, ]
map <- ggplot() +
  geom_tile(aes(r$residue[row], r$residue[col]), data = touching, fill = "grey78") +
  geom_abline(colour = "grey60", linewidth = 0.3) +
  geom_point(aes(b, a, colour = kind), data = top, size = 1.5) +
  geom_point(aes(a, b, colour = kind), data = top, size = 0.6) +
  kind_scale(guide = "none") + coord_fixed() +
  annotate("text", x = c(6, 58), y = c(58, 14), label = c("crystal", "couplings"), hjust = c(0, 1),
    size = 2.8, colour = "grey30") +
  labs(x = "BPTI residue", y = "BPTI residue") + small
# each pair a segment between its two residues' places on the page
links <- function(d) {
  d <- d[d$polymer, ]
  cbind(top, d[match(top$a, d$residue), c("px", "py")],
    setNames(d[match(top$b, d$residue), c("px", "py")], c("to_x", "to_y")))
}
structure_panel <- ggprotein(crystal, view = protein_view(turn = 320, tilt = 10)) +
  geom_backbone(colour = "#d4d8de") +
  geom_segment(aes(px, py, xend = to_x, yend = to_y, colour = kind), data = links, inherit.aes = FALSE,
    linewidth = 0.9, lineend = "round") +
  kind_scale() + theme(legend.position = "bottom")
fig <- (alignment | map | structure_panel) + plot_layout(widths = c(1, 1.15, 1.25)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "contacts.png"), fig, width = 9.6, height = 3.9, dpi = 200, bg = "white")
