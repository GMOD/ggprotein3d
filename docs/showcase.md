# Findings computed in R, drawn on the structure

The [gallery](gallery.md) draws findings on structures. In each figure here
the finding is itself a calculation over the coordinates, run in R and drawn
as a ggplot2 layer beside the plot of the numbers it came from. Every overlay
is a ggplot2 layer, so these figures have no PyMOL or Mol\* half.

Each figure's script is in [tools/](../tools). It fetches its data from public
sources and prints the numbers quoted here as it runs. Each section ends with
what its figure does not show.

## Open adenylate kinase bends most easily toward closed

Adenylate kinase opens and shuts over its substrates. Given only the open
crystal, a spring between every two Cα atoms within 15 Å makes a network whose
Hessian is a `3n × 3n` matrix, and `eigen()` gives that matrix's softest mode,
the shape change of lowest energy.

The softest mode points the way the enzyme closes. It overlaps the move
between the open (4AKE) and closed (1AKE) crystals by 0.80, where 1 is the same
direction and none of the next nine modes passes 0.31. Its per-residue sizes
track the real ones at r = 0.88 (panel C). Moved along it as far as helps, the
open structure comes within 4.3 Å RMSD of the closed one, from 7.1 Å where it
starts.

<p align="center"><img src="../man/figures/showcase/mode.webp" alt="Adenylate kinase in three panels. A, the open structure as a grey cartoon with its LID domain orange and its NMP-binding domain blue, arrows on both pointing toward each other across the cleft between them. B, the overlap of each of the ten slowest modes with the real move: mode 1 reaches 0.80 and the rest stay under 0.31. C, how far each residue moves, the crystals' own distances in grey and mode 1's as a black line, both peaking over the shaded LID and NMP-binding spans"></p>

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
    arrow = grid::arrow(length = grid::unit(1.3, "mm"), type = "closed")) +
  scale_colour_manual(values = c(LID = "#e66100", `NMP-binding` = "#2c7fb8", core = "#c9ced6"))
```

[tools/showcase-mode.R](../tools/showcase-mode.R). The arrows are a plain
`geom_segment()` between each residue's place on the page and the place it
moves to: `ggprotein()` projects both, so any ggplot2 geom can join them.

The mode's shape comes from the open crystal alone, but a mode has no sign and
no length: which way the arrows point, and how far, are chosen to fit the
closed crystal. The mode carries the LID nearly as far as the crystals do (9.8
of 11.2 Å on average) and the NMP-binding domain only 6.0 of 10.2 Å. The
overlap holds with springs to 10 Å (0.81) and drops with springs to 20 Å
(0.68).

## Which residues touch, from sequences alone

Residues that touch tend to change together over evolution, because a
substitution on one side is tolerated when the other side changes to match.
Direct coupling analysis separates that signal from the correlations that
merely pass through a third column: it fits one large covariance matrix over
the alignment and inverts it, which is `solve()` on a 1,100 × 1,100 matrix.

Over Pfam's Kunitz domain family (PF00014, 30,476 distinct sequences, 8,000
sampled), the top 26 pairs are nearly all close together in bovine BPTI: 25 of
26 lie within 10 Å, where 22% of all pairs do, and 19 within 8 Å against 9%.
Pairs fewer than five residues apart in the sequence are left out of both
counts, since they are always close.

<p align="center"><img src="../man/figures/showcase/contacts.webp" alt="BPTI in three panels. A, 120 of the alignment's sequences as coloured tiles, with six orange Cys columns conserved down nearly the whole family. B, a contact map: the crystal's contacts as grey squares above the diagonal and the top 26 coupled pairs as large points below it and again as small ones above, where nearly all fall on the grey, three orange disulfides among them and one red pair farther than 10 angstroms. C, BPTI as a pale cartoon with each of the 26 pairs drawn as a line between its two residues, teal within 10 angstroms, orange for the disulfides, one red"></p>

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

The couplings find which cysteines are near each other, not which are bonded.
The three disulfides rank 1st, 3rd and 15th, but 5-55 and 30-51 sit side by
side, and three wrong pairings among those four cysteines rank 6th, 8th and
12th. The eight pairings that would span the molecule all rank 52nd or lower.
Another sample of 8,000 sequences puts 24 of the top 26 within 10 Å.

## PTEN's catalytic loops lose activity without losing protein

A variant can break an enzyme by destroying the protein or by leaving it whole
and inactive. Two deep mutational scans of PTEN tell the two apart: one
measured how much protein each variant leaves in the cell (VAMP-seq abundance),
the other how well it works (lipid phosphatase activity in yeast). `loess()`
fits activity on abundance over the 4,368 variants both share. The residual is
the activity a variant loses beyond what its abundance accounts for.

In the 29 residues of PTEN's three catalytic loops, variants lose activity but
not abundance. Pick a loop residue and one from elsewhere: the loop residue has
the lower mean activity with probability 0.73 (Wilcoxon p = 5 × 10⁻⁵), and the
lower abundance with probability 0.47, no different from chance. The 20
residues with the lowest residual include 10 of the 29 and sit a median 11.0 Å
from the catalytic C124, against 22.4 Å for the rest.

<p align="center"><img src="../man/figures/showcase/pten.webp" alt="PTEN in three panels. A, every shared variant as a point, abundance across and activity up, with the loess trend through them, red below the curve and blue above. B, each residue's mean residual along the sequence, deep red bars in three shaded loops and several more before residue 62. C, PTEN's model coloured by the same red-to-blue scale, most of the deep red residues around three yellow spheres marking D92, C124 and R130, much of the rest of the fold pale"></p>

```r
both$unexplained <- residuals(loess(score_activity ~ score_abundance, both))
per_residue <- aggregate(unexplained ~ residue, both, mean)

ggprotein(pten, view = protein_view(turn = -30, tilt = 20)) +
  geom_backbone(aes(colour = unexplained),
    data = function(d) merge(d[d$residue %in% 14:351, ], per_residue, all.x = TRUE)) +
  scale_colour_gradient2(low = "#b2182b", mid = "#ece9e6", high = "#4a7fb5",
    limits = c(-2.5, 2.5), oob = scales::squish) +
  geom_residue(data = data.frame(residue = c(92, 124, 130)), fill = "#f2c14e", size = 3)
```

[tools/showcase-pten.R](../tools/showcase-pten.R). One scale spans all three
panels, so a colour means the same thing on a variant, on a residue and on the
fold. The scans are MaveDB's
[00000102-0-1](https://mavedb.org/score-sets/urn:mavedb:00000102-0-1) and
[00000054-a-1](https://mavedb.org/score-sets/urn:mavedb:00000054-a-1), both
CC0.

The residual says why the loops matter; it is not a better way to find them.
Its probability is 0.75 against activity's 0.73, a gain whose 95% interval
(-0.02 to 0.06) includes none. Abundance explains 22% of the variance in
activity, across two assays in different cells, so a residual also holds what
the assays disagree about. Ten of the 20 lowest residues are outside the loops,
eight of them within 16 Å of C124.

## Every KRAS structure in the PDB, compared at once

This figure reads every PDB entry whose chain is KRAS, 591 of them, maps each
to the UniProt sequence and moves it onto one reference with `superpose()`,
fitted on the core outside the switches. What is left is how each crystal
holds its two switch loops, a matrix of 429 structures by 105 coordinates,
which `prcomp()` takes.

The switches' shape follows the nucleotide. For 97% of the 429, the most
similar other structure holds the same one, GDP or GTP (or an analogue of it),
against 61% from always guessing GDP. Many entries are near-duplicates, but
they are not the reason: with every structure barred from matching one from its
own paper or its own crystal form, it is 95%.

A drug in the pocket under switch II takes most of that difference away. The
switches of a GDP and a GTP structure sit a median 3.5 Å apart without one and
1.3 Å with one. Most of the change is in switch II, from 4.3 to 1.0 Å (panel C);
switch I goes from 1.9 to 1.3 Å. The gallery's
[pocket row](gallery.md#a-drugs-pocket-under-switch-ii) shows sotorasib in that
pocket.

<p align="center"><img src="../man/figures/showcase/kras.webp" alt="KRAS in three panels. A, 429 structures as points on their first two principal components: GDP-bound in blue to the left, GTP or an analogue in red to the right, and most of those with a pocket drug, green for GDP and orange for GTP, in one cluster at the top left; the middle structure of each group is ringed and named by PDB id. B, the switches of the two middle structures without a drug, blue and red, over one grey core, the switch II helix at the lower left clearly apart. C, the same for the two with a drug, green and orange, the switch II helices on top of each other and the switch I loops still apart"></p>

```r
fits <- parallel::parLapplyLB(cl, hits, read_one)     # 583 structures, superposed
shape <- t(vapply(fits, switch_shape, numeric(3 * length(switches))))
axes <- prcomp(shape[compared, ])

# the middle structures of two groups, their switches over one core
ggprotein(drawn, view = protein_view(turn = 0, tilt = 25)) +
  geom_backbone(aes(colour = shown),
    data = ~ subset(parts(.x), !core | structure == names(drawn)[1])) +
  scale_colour_manual(values = c(colours, core = "#dfe2e7")) +
  # the nucleotide lies behind the switches from here
  geom_residue(data = nucleotide, fill = "grey25", size = 2.5, on_top = TRUE)
```

[tools/showcase-kras.R](../tools/showcase-kras.R). It downloads a few hundred
megabytes of mmCIF on its first run and reuses them after. `superpose()` is
the same call the gallery uses for two structures; nothing changes at 583
except the loop around it.

Only 13 of the 429 hold both a GTP-like nucleotide and a pocket drug, from nine
papers, so the drug comparison rests on few structures. All 13 have a nearer
neighbour among the drug-bound GDP structures than among the plain GTP ones. A
drug here is a ligand of at least 20 atoms near helix α3's face of the pocket.
Set aside first are the structures with an unmodelled switch residue, those
with no nucleotide, and a few whose switch I swings right out, which would set
the scale of every comparison.

## FBXW7's hotspots, far apart in the gene and together on the fold

FBXW7 grips a short peptide, the degron, on proteins it marks for destruction.
Its three busiest residues in tumours, R465, R479 and R505, span 40 residues of
sequence and hold 118 of the 236 tumours on the residues 2OVR models. All three
lie within 10 Å of the cyclin E degron in that crystal, as only 25 of its 442
residues do; three residues taken at random would all land there about twice in
10,000 tries.

Panel A asks how common that is. For 25 cancer genes it takes the missense
mutations MSK-IMPACT found in about 10,000 tumours, and compares the share
within 10 Å of one residue on the AlphaFold model with the share in the best
run of as many residues in the sequence.

<p align="center"><img src="../man/figures/showcase/tumours.webp" alt="Three panels. A, 22 genes plotted by how tightly their mutations gather in the sequence against on the structure, most of them on or above the diagonal, with KEAP1, TP53, STK11 and SMAD4 filled red as tighter than the sequence explains. B, FBXW7's mutation counts along its sequence, three tall red spikes at R465, R479 and R505 and low counts elsewhere. C, FBXW7's beta-propeller seen down its axis, the teal cyclin E degron across its face and the three red spheres together above it, Skp1 pale behind"></p>

```r
near <- (as.matrix(dist(r[c("x", "y", "z")])) < 10) * 1
in_ball <- drop(near %*% counted)                  # tumours within 10 A of each residue
slid <- sapply(seq_along(counted), slide)          # the counts moved along the sequence
mean(apply(near %*% slid, 2, max) >= max(in_ball)) # how often that gathers as tightly

ggprotein(complex, view = protein_view(turn = 120, tilt = 20)) +
  geom_backbone(aes(colour = part), data = pieces) +
  # the degron is eight residues, and would be a thread beside the propeller
  geom_backbone(aes(colour = part), data = ~ subset(pieces(.x), chain == "C"), tube_radius = 0.75) +
  scale_colour_manual(values = c(Skp1 = "#c9ced6", FBXW7 = "#9fb9d9", `cyclin E degron` = "#1b7f79")) +
  geom_residue(aes(size = tumours, fill = to_degron < 10), data = sites) +
  scale_fill_manual(values = c(`TRUE` = "#c0143c", `FALSE` = "grey70")) +
  scale_size_area(max_size = 5)
```

[tools/showcase-tumours.R](../tools/showcase-tumours.R). The mutations come
from cBioPortal's MSK-IMPACT study and the models from AlphaFold DB; each
sphere's size is a count straight from the tumour table, scaled by ggplot2.

Most of the gathering in panel A is already there in the sequence. Against the
same counts scattered over the protein, 16 of the 22 genes gather tightly
(q < 0.05), but any gene with neighbouring hotspots does. Sliding the counts
along the sequence keeps those neighbours together, and only four genes still
pass: KEAP1 (q = 0.04) and, barely, TP53, SMAD4 and STK11 (q just under 0.05).
FBXW7 does not (p = 0.03, q = 0.08), so its case rests on the degron, not on
panel A. BRAF, CTNNB1 and FGFR3 are left out, because AlphaFold leaves too many
of their mutated residues disordered.
