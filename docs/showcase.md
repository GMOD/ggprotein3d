# Findings computed in R, drawn on the structure

The [gallery](gallery.md) draws findings on structures. In each figure here
the finding is itself a calculation over the coordinates, run in R and drawn
as a ggplot2 layer beside the plot of the numbers it came from. Every overlay
is a ggplot2 layer, so these figures have no PyMOL or Mol\* half.

Each figure's script is in [tools/](../tools). It fetches its data from public
sources and prints the numbers quoted here as it runs.

## How adenylate kinase closes, from one crystal

Adenylate kinase opens and shuts over its substrates. Given only the open
crystal, a spring between every two Cα atoms within 15 Å makes a network whose
Hessian is a `3n × 3n` matrix, and `eigen()` gives that matrix's softest mode,
the shape change of lowest energy.

The softest mode is the enzyme closing. It overlaps the move between the open
(4AKE) and closed (1AKE) crystals by 0.80, where a random direction in the
same space reaches 0.12 at the 99.9th percentile, and its per-residue sizes
track the real ones at r = 0.88 (panel C). Moved along that mode, the open
structure comes within 4.3 Å RMSD of the closed one, from 7.1 Å where it
starts. Neither crystal is read until the mode exists.

<p align="center"><img src="../man/figures/showcase/mode.webp" alt="Adenylate kinase in three panels. A, the open structure as a grey cartoon with its LID domain orange and its NMP-binding domain blue, arrows on both pointing inward toward the core. B, the overlap of each of the ten slowest modes with the real move: mode 1 reaches 0.80 and the rest stay under 0.31. C, how far each residue moves, the crystals' own distances in grey and mode 1's as a black line, both peaking over the shaded LID and NMP-binding spans"></p>

The animation follows the mode, with the closed crystal's two domains drawn
behind as thin lines, and the distance to the closed crystal below:

<p align="center"><img src="../man/figures/showcase/mode-anim.webp" alt="Adenylate kinase closing and opening again along mode 1: the orange LID and blue NMP-binding domains swing in toward the core and out again, over thin lines showing where the closed crystal holds them, while a point on the curve beside it slides from 7.1 to 4.3 angstroms and back"></p>

```r
hessian <- function(xyz, cutoff = 15) { ... }                 # springs between nearby CA
modes <- eigen(hessian(from), symmetric = TRUE)$vectors       # the softest ways to bend
mode1 <- matrix(modes[, 3 * n - 6], ncol = 3, byrow = TRUE)   # after the six rigid moves

# the structure moved along it, drawn as a third structure in the same plot
ggprotein(list(open = open, moved = move(open, 85 * mode1), closed = closed)) +
  geom_backbone(aes(colour = domain), data = only("open")) +
  geom_segment(aes(px, py, xend = to_x, yend = to_y), data = arrows,
    arrow = grid::arrow(length = grid::unit(1.3, "mm"), type = "closed"))
```

[tools/showcase-mode.R](../tools/showcase-mode.R). The arrows are a plain
`geom_segment()` between each residue's place on the page and the place it
moves to: `ggprotein()` projects both, so any ggplot2 geom can join them.

## Which residues touch, from sequences alone

Residues that touch tend to change together over evolution, because a
substitution on one side is tolerated when the other side changes to match.
Direct coupling analysis separates that signal from the correlations that
merely pass through a third column: it fits one large covariance matrix over
the alignment and inverts it, which is `solve()` on a 1,100 × 1,100 matrix.

Over Pfam's Kunitz domain family (PF00014, 30,476 distinct sequences, 8,000
sampled), the top 26 pairs are nearly all real contacts in bovine BPTI: 25 of
26 lie within 10 Å, where 22% of all pairs do, and 19 within 8 Å against 9%.
All three of BPTI's disulfides are in that top 26, found from sequences with
no structure in the calculation.

<p align="center"><img src="../man/figures/showcase/contacts.webp" alt="BPTI in three panels. A, 120 of the alignment's sequences as coloured tiles, with three orange Cys columns conserved down the whole family. B, a contact map: the crystal's contacts as grey squares above the diagonal and the top 26 coupled pairs as points below it, nearly all of them inside the grey, three orange disulfides among them and one red pair farther than 10 angstroms. C, BPTI as a pale cartoon with each of the 26 pairs drawn as a line between its two residues, teal within 10 angstroms, orange for the disulfides, one red"></p>

```r
score <- couplings(alignment)                 # one solve() of the covariance matrix
top <- head(pairs[order(-pairs$score), ], 26)

# each pair as a line between the two residues' places on the page
ggprotein(crystal, view = protein_view(turn = 320, tilt = 10)) +
  geom_backbone(colour = "#d4d8de") +
  geom_segment(aes(px, py, xend = to_x, yend = to_y, colour = kind), data = links)
```

[tools/showcase-contacts.R](../tools/showcase-contacts.R). Panels A and B are
ordinary ggplot2 over the same tables, so the alignment, the contact map and
the structure all number residues the same way.

## PTEN's active site, from what two mutation scans disagree about

Two deep mutational scans of PTEN measured different things: how much protein
each variant leaves in the cell (VAMP-seq abundance), and how well it works
(lipid phosphatase activity in yeast). Most variants lose activity by being
destroyed, so activity follows abundance. `loess()` fits that trend over the
4,368 variants both scans share, and the residual is the activity each variant
loses for some other reason.

The residuals point at the active site. The 20 residues with the lowest mean
residual include 10 of the 29 in PTEN's three catalytic loops (Fisher
p = 2 × 10⁻⁶), and sit a median 11.0 Å from the catalytic C124 against 22.4 Å
for the rest. Ranking by activity alone finds 6 of the 29, at a median 13.6 Å;
ranking by abundance finds 1, at 19.3 Å, no better than chance. The site shows
up in the difference between the two scans, not in either scan alone.

<p align="center"><img src="../man/figures/showcase/pten.webp" alt="PTEN in three panels. A, every shared variant as a point, abundance across and activity up, with the loess trend through them, red below the curve and blue above. B, each residue's mean residual along the sequence, the deepest red bars falling in three shaded loops. C, PTEN's model coloured by the same red-to-blue scale, the red residues gathered around three yellow spheres marking D92, C124 and R130, the rest of the fold pale"></p>

```r
both$unexplained <- residuals(loess(score_activity ~ score_abundance, both))
per_residue <- aggregate(unexplained ~ residue, both, mean)

ggprotein(pten, view = protein_view(turn = -30, tilt = 20)) +
  geom_backbone(aes(colour = unexplained),
    data = function(d) merge(d, per_residue, all.x = TRUE)) +
  scale_colour_gradient2(low = "#b2182b", mid = "#ece9e6", high = "#4a7fb5")
```

[tools/showcase-pten.R](../tools/showcase-pten.R). One scale spans all three
panels, so a colour means the same thing on a variant, on a residue and on the
fold. The scans are MaveDB's
[00000102-0-1](https://mavedb.org/score-sets/urn:mavedb:00000102-0-1) and
[00000054-a-1](https://mavedb.org/score-sets/urn:mavedb:00000054-a-1), both
CC0.

## Every KRAS structure in the PDB, compared at once

This figure reads every PDB entry whose chain is KRAS, 591 of them, maps each
to the UniProt sequence and moves it onto one reference with `superpose()`,
fitted on the core outside the switches. What is left is how each crystal
holds its two switch loops, a matrix of 429 structures by 105 coordinates,
which `prcomp()` takes.

The switches alone tell what the protein is holding. For 97% of the 429, the
most similar other structure holds the same nucleotide, against 61% from
always guessing GDP, the commoner one. The drugs show up too: of the 15
GTP-state structures with a drug in the switch II pocket, 13 sit nearer a
drug-bound GDP structure than any plain GTP one. A drug wedged under switch II
pins the loops in one shape whatever the nucleotide is, and that shape is the
one sotorasib's pocket needs. The gallery's
[pocket row](gallery.md#a-drugs-pocket-under-switch-ii) shows one case.

<p align="center"><img src="../man/figures/showcase/kras.webp" alt="KRAS in two panels. A, 429 structures as points on their first two principal components, GDP-bound in blue to the left, GTP-analogue in red to the right, and a tight green-and-orange cloud of drug-bound structures above them both, with four circled and named by PDB id. B, the four named structures' switch loops drawn over one pale core in the same four colours, following each other closely at the helix and parting along the upper loop"></p>

```r
fits <- parallel::parLapplyLB(cl, hits, read_one)     # 583 structures, superposed
shape <- t(vapply(fits, switch_shape, numeric(3 * length(switches))))
axes <- prcomp(shape[compared, ])

# the middle structure of each group, its switches over one core
ggprotein(drawn, view = protein_view(turn = 190, tilt = 25)) +
  geom_backbone(aes(colour = structure, alpha = part == "core"),
    data = ~ subset(parts(.x), part != "core" | structure == names(drawn)[1]))
```

[tools/showcase-kras.R](../tools/showcase-kras.R). It downloads a few hundred
megabytes of mmCIF on its first run and reuses them after. `superpose()` is
the same call the gallery uses for two structures; nothing changes at 583
except the loop around it.

The comparison has two limits. Many PDB entries are near-duplicates of one
another, which flatters the 97%. A few dozen structures whose switch I swings
right out, crystals where another protein holds KRAS open, are set aside
first, since they would otherwise set the scale of every comparison.

## Mutations that are far apart in the gene and together on the fold

Cancer genomes name mutated residues by their place in the sequence, which is
not where they are. For 25 cancer genes, this counts the missense mutations
MSK-IMPACT found in about 10,000 tumours, then asks how many fall within 10 Å
of one residue on the AlphaFold model, against the best run of the same number
of residues in the sequence. The null is the same counts dealt again over the
modelled residues, 1,000 times.

Fifteen of the 22 genes gather more tightly than chance (q < 0.05), and the
ones well above the diagonal are the ones whose sites the sequence scatters:
TP53's busiest ball holds 44% of its 3,015 tumours against 27% for any window,
FBXW7's 56% against 39%. Three genes are left out, because AlphaFold leaves
too much of them disordered to place their mutations: BRAF (31% placed),
CTNNB1 (27%) and FGFR3 (55%).

FBXW7 is the clearest case. Its three busiest residues, R465, R479 and R505,
together span 40 residues of sequence and hold 118 of the 236 tumours on residues 2OVR
models, but all three lie within 9.9 Å of the cyclin E degron, the short
peptide FBXW7 grips to mark it for destruction. They are one site, and only
the structure shows it.

<p align="center"><img src="../man/figures/showcase/tumours.webp" alt="Three panels. A, 22 genes plotted by how tightly their mutations gather in the sequence against on the structure, most above the diagonal and filled red where tighter than chance, KRAS and NRAS near the top right and TP53, FBXW7 and PTEN well above the line. B, FBXW7's mutation counts along its sequence, three tall red spikes at R465, R479 and R505 separated by quiet stretches. C, FBXW7's beta-propeller seen down its axis, the teal cyclin E degron across its face and the three red spheres together above it, Skp1 pale behind"></p>

```r
near <- (as.matrix(dist(r[c("x", "y", "z")])) < 10) * 1
in_ball <- drop(near %*% counted)                  # tumours within 10 A of each residue
dealt <- replicate(1000, max(near %*% deal_again(counted)))   # the null

ggprotein(complex, view = protein_view(turn = 120, tilt = 20)) +
  geom_backbone(aes(colour = part), data = pieces) +
  geom_residue(aes(size = tumours, fill = to_degron < 10), data = sites)
```

[tools/showcase-tumours.R](../tools/showcase-tumours.R). The mutations come
from cBioPortal's MSK-IMPACT study and the models from AlphaFold DB; each
sphere's size is a count straight from the tumour table, scaled by ggplot2.
