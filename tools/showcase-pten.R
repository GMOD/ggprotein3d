# Draws docs/showcase.md's PTEN figure: two mutation scans, one of how much
# protein a variant leaves and one of how well it works. The catalytic loops
# lose activity and keep their protein, so the activity that abundance does
# not explain is lowest around the active site. Needs patchwork.
#   Rscript tools/showcase-pten.R <out dir>
devtools::load_all(quiet = TRUE)
library(ggplot2)
library(patchwork)
out <- commandArgs(TRUE)[1]
if (is.na(out)) stop("name an out dir")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# A MaveDB score set's missense variants, p.Arg130Gly as 130 and Gly
scan <- function(urn) {
  d <- utils::read.csv(text = read_text(sprintf("https://api.mavedb.org/api/v1/score-sets/urn:mavedb:%s/scores", urn)))
  part <- regmatches(d$hgvs_pro, regexec("^p\\.([A-Z][a-z]{2})(\\d+)([A-Z][a-z]{2})$", d$hgvs_pro))
  ok <- lengths(part) == 4 & !is.na(d$score)
  if (!is.null(d$High_conf)) ok <- ok & d$High_conf %in% 1
  part <- do.call(rbind, part[ok])
  d <- data.frame(residue = as.integer(part[, 3]), to = part[, 4], score = as.numeric(d$score[ok]))
  d[d$to != "Ter", ]
}
abundance <- scan("00000102-0-1") # VAMP-seq, Matreyek et al. 2018 and 2021
activity <- scan("00000054-a-1") # lipid phosphatase in yeast, Mighell et al. 2018
both <- merge(abundance, activity, by = c("residue", "to"), suffixes = c("_abundance", "_activity"))

fit <- loess(score_activity ~ score_abundance, both)
both$unexplained <- residuals(fit)

per_residue <- aggregate(cbind(unexplained, score_activity, score_abundance) ~ residue, both, mean)
per_residue$variants <- as.vector(table(both$residue))
# five variants or more, in the two folded domains
per_residue <- per_residue[per_residue$variants >= 5 & per_residue$residue <= 351, ]

# --- does it find the active site? ------------------------------------------
pten <- alphafold_structure("P60484")
r <- pten$residues
c124 <- unlist(r[r$residue == 124, c("x", "y", "z")])
per_residue$to_c124 <- sqrt(colSums((t(as.matrix(r[match(per_residue$residue, r$residue), c("x", "y", "z")])) - c124)^2))
loops <- data.frame(loop = c("WPD loop", "P loop", "TI loop"), start = c(88, 123, 160), end = c(98, 130, 171))
in_loops <- per_residue$residue %in% unlist(Map(seq, loops$start, loops$end))
message(nrow(both), " variants, ", nrow(per_residue), " residues, ", sum(in_loops), " of them in the loops")
for (by in c("unexplained", "score_activity", "score_abundance")) {
  top <- rank(per_residue[[by]], ties.method = "first") <= 20
  message(sprintf("lowest 20 by %-15s %2d in the loops (Fisher p = %.1g), median %.1f A from C124, the rest %.1f A",
    by, sum(top & in_loops), fisher.test(table(top, in_loops))$p.value,
    median(per_residue$to_c124[top]), median(per_residue$to_c124[!top])))
}

message(sprintf("abundance explains %.0f%% of the variance in activity",
  100 * (1 - sum(both$unexplained^2) / sum((both$score_activity - mean(both$score_activity))^2))))
# over every residue rather than the lowest 20: the chance that a loop
# residue scores below one outside the loops, 0.5 for a score that cannot tell
below <- function(x, inside) (mean(rank(-x)[inside]) - (sum(inside) + 1) / 2) / sum(!inside)
for (by in c("unexplained", "score_activity", "score_abundance")) {
  message(sprintf("a loop residue is lower by %-15s with probability %.2f (Wilcoxon p = %.1g)", by,
    below(per_residue[[by]], in_loops),
    wilcox.test(per_residue[[by]][in_loops], per_residue[[by]][!in_loops])$p.value))
}
set.seed(1)
gain <- replicate(4000, {
  i <- sample(nrow(per_residue), replace = TRUE)
  below(per_residue$unexplained[i], in_loops[i]) - below(per_residue$score_activity[i], in_loops[i])
})
message(sprintf("the residual's gain over activity alone: 95%% interval %.2f to %.2f",
  quantile(gain, 0.025), quantile(gain, 0.975)))
lowest <- rank(per_residue$unexplained, ties.method = "first") <= 20
message("the 20 lowest outside the loops, and their distance from C124: ",
  paste(sprintf("%d (%.0f A)", per_residue$residue, per_residue$to_c124)[lowest & !in_loops], collapse = ", "))

# --- the figure: one scale for the variants, the residues and the structure -
unexplained_scale <- function(aesthetics, ...) {
  scale_colour_gradient2(low = "#b2182b", mid = "#ece9e6", high = "#4a7fb5", midpoint = 0, limits = c(-2.5, 2.5),
    oob = scales::squish, aesthetics = aesthetics, name = "activity beyond what\nabundance explains", ...)
}
small <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank())
curve <- data.frame(score_abundance = seq(0, 1.3, 0.02))
curve$score_activity <- predict(fit, curve)
variants_panel <- ggplot(both, aes(score_abundance, score_activity)) +
  geom_point(aes(colour = unexplained), size = 0.5) +
  geom_line(data = curve, linewidth = 0.7) +
  unexplained_scale("colour", guide = "none") +
  labs(x = "abundance (1 is wild type)", y = "activity (0 is wild type)") + small
residues_panel <- ggplot(per_residue, aes(residue, unexplained)) +
  geom_rect(aes(xmin = start, xmax = end, ymin = -Inf, ymax = Inf), data = loops, inherit.aes = FALSE,
    fill = "#f2c14e", alpha = 0.45) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_segment(aes(xend = residue, yend = 0, colour = unexplained), linewidth = 0.55) +
  geom_text(aes((start + end) / 2, c(1.75, 2.15, 1.75), label = sub(" loop", "", loop)), data = loops, size = 2.6) +
  unexplained_scale("colour", guide = "none") +
  labs(x = "PTEN residue", y = "mean unexplained\nactivity") + small
structure_panel <- ggprotein(pten, view = protein_view(turn = -30, tilt = 20)) +
  geom_backbone(aes(colour = unexplained), data = function(d) {
    merge(d[d$residue %in% 14:351, ], per_residue[c("residue", "unexplained")], all.x = TRUE)
  }) +
  unexplained_scale("colour", na.value = "#c9c9c9", guide = guide_colourbar(barwidth = 8, barheight = 0.5)) +
  geom_residue(data = data.frame(residue = c(92, 124, 130)), fill = "#f2c14e", size = 3) +
  geom_residue_label(data = data.frame(residue = 92), nudge_x = -9, nudge_y = 6) +
  geom_residue_label(data = data.frame(residue = 124), nudge_x = 11, nudge_y = -8) +
  geom_residue_label(data = data.frame(residue = 130), nudge_x = -11, nudge_y = -5) +
  theme(legend.position = "bottom")
fig <- (variants_panel / residues_panel | structure_panel) + plot_layout(widths = c(1, 1.35)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(out, "pten.png"), fig, width = 7.6, height = 4.6, dpi = 200, bg = "white")
