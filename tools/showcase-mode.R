# Draws docs/showcase.md's adenylate kinase figures: an elastic network built
# from the open crystal's CA atoms, whose slowest mode points where the enzyme
# closes. Needs patchwork, and Pillow for the animation.
#   Rscript tools/showcase-mode.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(file.path(out, "frames"), showWarnings = FALSE, recursive = TRUE)

open <- map_protein(pdb_structure("4AKE"), chain = "A")
closed <- superpose(map_protein(pdb_structure("1AKE"), open$protein, chain = "A"), open)
ca <- function(m) {
  r <- structure_residues(m$structure, m)
  as.matrix(r[r$chain == m$chain & !is.na(r$protein_pos), c("x", "y", "z")])
}
from <- ca(open)
n <- nrow(from)

# The anisotropic network model: a spring between every two CA atoms within
# 15 A. Its Hessian's six zero modes are the rigid moves; the next is the
# softest way to bend the structure
hessian <- function(xyz, cutoff = 15) {
  d <- as.matrix(dist(xyz))
  near <- d > 0 & d < cutoff
  h <- matrix(0, 3 * nrow(xyz), 3 * nrow(xyz))
  for (a in 1:3) for (b in 1:3) {
    k <- -near * outer(xyz[, a], xyz[, a], "-") * outer(xyz[, b], xyz[, b], "-") / pmax(d, 1e-9)^2
    diag(k) <- -rowSums(k)
    h[seq(a, by = 3, length.out = nrow(xyz)), seq(b, by = 3, length.out = nrow(xyz))] <- k
  }
  h
}
modes <- eigen(hessian(from), symmetric = TRUE)$vectors[, 3 * n - 6:15]

# the move the crystals show, fitted on every CA, and each mode's overlap
fitted <- function(p, q) {
  f <- kabsch(p, q)
  p %*% t(f$rotation) + rep(f$translation, each = nrow(p))
}
rmsd <- function(p, q) sqrt(mean(rowSums((fitted(p, q) - q)^2)))
seen <- fitted(ca(closed), from) - from
overlap <- drop(crossprod(modes, as.vector(t(seen)))) / sqrt(sum(seen^2))
mode1 <- matrix(modes[, 1], ncol = 3, byrow = TRUE) * sign(overlap[1])
step <- seq(0, 120, 2.5)
path <- data.frame(moved = step / sqrt(n),
  rmsd = vapply(step, function(s) rmsd(from + s * mode1, ca(closed)), 0))
best <- which.min(path$rmsd)
message(sprintf("overlap %.2f; RMSD to closed %.2f A at the start, %.2f A after an RMS move of %.1f A",
  abs(overlap[1]), path$rmsd[1], path$rmsd[best], path$moved[best]))
# whether the answer hangs on the 15 A cutoff
for (cutoff in c(10, 20)) {
  soft <- eigen(hessian(from, cutoff), symmetric = TRUE)$vectors[, 3 * n - 6]
  message(sprintf("with springs to %d A: overlap %.2f", cutoff, abs(sum(soft * as.vector(t(seen)))) / sqrt(sum(seen^2))))
}
# what a direction of no meaning reaches, for scale
set.seed(1)
chance <- replicate(2000, {
  any_way <- rnorm(3 * n)
  abs(sum(any_way * as.vector(t(seen)))) / sqrt(sum(any_way^2) * sum(seen^2))
})
message(sprintf("a random direction overlaps it by %.2f at the 99.9th percentile",
  stats::quantile(chance, 0.999)))

# the structure moved along the mode: its residue table is a data frame
move <- function(m, by) {
  r <- m$structure$residues
  i <- which(r$chain == m$chain & r$polymer)
  r[i, c("x", "y", "z")] <- r[i, c("x", "y", "z")] + by
  r[i, c("gx", "gy", "gz")] <- r[i, c("gx", "gy", "gz")] + by
  m$structure$residues <- r
  m
}
domain <- function(pos) ifelse(pos %in% 122:159, "LID", ifelse(pos %in% 30:59, "NMP-binding", "core"))
colours <- c(LID = "#e66100", `NMP-binding` = "#2c7fb8", core = "#c9ced6")
view <- protein_view(turn = 0, tilt = 0, chains = "A")
draw <- function(by) {
  ggprotein(list(open = open, moved = move(open, by), closed = closed), view = view)
}
only <- function(which) function(d) {
  d <- d[d$structure == which & d$chain == "A" & d$polymer, ]
  d$domain <- domain(d$protein_pos)
  d
}
arrows <- function(d) {
  a <- only("open")(d)
  b <- only("moved")(d)
  a[c("to_x", "to_y")] <- b[match(a$protein_pos, b$protein_pos), c("px", "py")]
  a[a$protein_pos %% 2 == 0 & a$domain != "core", ]
}
small <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "none")

structure_panel <- draw(step[best] * mode1) +
  geom_backbone(aes(colour = domain), data = only("open")) +
  geom_segment(aes(px, py, xend = to_x, yend = to_y), data = arrows, inherit.aes = FALSE,
    arrow = grid::arrow(length = grid::unit(1.3, "mm"), type = "closed"), linewidth = 0.35) +
  scale_colour_manual(values = colours, name = NULL) +
  theme(legend.position = "bottom")
overlap_panel <- ggplot(data.frame(mode = 1:10, overlap = abs(overlap)), aes(mode, overlap, fill = mode == 1)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c("#c9ced6", "#4d4d4d")) +
  scale_x_continuous(breaks = 1:10) + scale_y_continuous(limits = c(0, 1)) +
  labs(x = "mode, slowest first", y = "overlap with\nthe real move") + small
each <- data.frame(residue = seq_len(n), seen = sqrt(rowSums(seen^2)),
  mode = step[best] * sqrt(rowSums(mode1^2)))
message("per-residue correlation: ", round(cor(each$seen, each$mode), 2))
for (d in names(colours)) {
  message(sprintf("%s: the crystals move it %.1f A on average, mode 1 %.1f A", d,
    mean(each$seen[domain(each$residue) == d]), mean(each$mode[domain(each$residue) == d])))
}
residue_panel <- ggplot(each, aes(residue)) +
  annotate("rect", xmin = c(30, 122), xmax = c(59, 159), ymin = -Inf, ymax = Inf,
    fill = colours[c("NMP-binding", "LID")], alpha = 0.15) +
  geom_area(aes(y = seen), fill = "grey75") +
  geom_line(aes(y = mode), linewidth = 0.6) +
  annotate("text", x = 163, y = c(17.5, 14.5), label = c("crystals", "mode 1"),
    hjust = 0, size = 2.6, colour = c("grey50", "black")) +
  labs(x = "residue", y = "C\u03b1 moved (\u00c5)") + small
still <- structure_panel + (overlap_panel / residue_panel) + plot_layout(widths = c(1.7, 1)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "mode.png"), still, width = 7.2, height = 4.2, dpi = 200, bg = "white")

# the animation: there and back along the mode, over the closed crystal's trace
box <- draw(0 * mode1)$data
box <- box[box$chain == "A" & box$polymer, ]
frame <- function(k, s) {
  now <- data.frame(moved = s / sqrt(n), rmsd = rmsd(from + s * mode1, ca(closed)))
  p <- suppressMessages(draw(s * mode1) + coord_fixed(xlim = range(box$px) + c(-4, 4), ylim = range(box$py) + c(-4, 4))) +
    geom_path(aes(px, py, colour = domain, group = domain), inherit.aes = FALSE, linewidth = 0.5, alpha = 0.55,
      data = ~ subset(only("closed")(.x), domain != "core" & protein_pos %in% c(30:59, 122:159))) +
    geom_backbone(aes(colour = domain), data = only("moved")) +
    scale_colour_manual(values = colours, guide = "none")
  q <- ggplot(path, aes(moved, rmsd)) + geom_line(colour = "grey60") +
    geom_point(data = now, colour = "#e66100", size = 3) + scale_y_continuous(limits = c(0, NA)) +
    labs(x = "moved along mode 1 (\u00c5 RMS)", y = "RMSD to the closed crystal (\u00c5)") + small
  ggsave(file.path(out, "frames", sprintf("%03d.png", k)), p + q + plot_layout(widths = c(2, 1)),
    width = 6.4, height = 3.3, dpi = 130, bg = "white")
}
stops <- step[best] * (1 - cos(seq(0, pi, length.out = 16))) / 2
cl <- parallel::makeCluster(6)
invisible(parallel::clusterCall(cl, function(wd) {
  setwd(wd); devtools::load_all(quiet = TRUE); library(ggplot2); library(patchwork); NULL
}, getwd()))
parallel::clusterExport(cl, setdiff(ls(), c("cl", "still")))
invisible(parallel::clusterMap(cl, frame, seq_along(stops), stops, .scheduling = "dynamic"))
parallel::stopCluster(cl)

# there and back, resting at each end
turns <- c(1, 1, 1, seq_along(stops), rep(length(stops), 4), rev(seq_along(stops)))
files <- file.path(out, "frames", sprintf("%03d.png", turns))
status <- system2("python3", c("-I", "tools/animate.py", shQuote(file.path(out, "mode-anim.webp")), shQuote(files)))
if (status) stop("tools/animate.py failed")
