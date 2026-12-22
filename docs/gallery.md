# Gallery

Each figure carries a finding you can check in the figure, from public data:
UCSC's ClinVar track, RCSB, UniProt and AlphaFold DB. Where a figure has two
images, the left is the plot as ggplot2 draws it and the right is the same
plot ray-traced by `pymol_save()`. The code for all of them is
[tools/gallery.R](../tools/gallery.R), apart from the GAPDH and MET figures,
which have their own scripts.

[showcase.md](showcase.md) has the figures whose finding is a calculation over
the coordinates, run in R: a mode of motion, coevolving contacts, an active
site from two mutation scans, every KRAS structure at once, and tumour
mutations that gather on the fold.

## ClinVar's TP53 variants in one panel per significance

ClinVar's missense variants in TP53, from UCSC's track, placed on AlphaFold's
whole p53 chain by `genome_to_protein()`. Each sphere is a residue with at
least one variant, sized by how many and filled by AlphaMissense's mean over
all of that residue's substitutions. 94% of the pathogenic variants lie in the
DNA-binding domain (residues 94-292), against 30% of the benign ones, which
spread along the disordered tails. The 577 of uncertain significance fall in
between: 56% lie in the DNA-binding domain, and 49% sit on residues whose
AlphaMissense mean is above 0.564, its likely-pathogenic cutoff.

`facet_wrap(~ class)` draws one panel per class. The variant layer has a
`class` column and splits across the panels. The backbone layer has none, so
ggplot2 draws it in each panel, and every panel shares one fill scale and one
size scale. PyMOL draws one panel, so this figure is ggplot2's alone.

```r
ggprotein(af, view = protein_view(turn = 20)) +
  geom_backbone(colour = "grey80") +         # no `class` column: in every panel
  geom_residue(aes(size = variants, fill = am_pathogenicity), data = by_class) +
  scale_fill_gradient2(low = "#3b6fb6", mid = "#f2f2f2", high = "#c0143c",
    midpoint = 0.5, limits = c(0, 1), name = "AlphaMissense\nmean") +
  scale_size_area(max_size = 3.5) +
  facet_wrap(~ class)
```

<p align="center"><img src="../man/figures/gallery/facets-ggplot.webp" alt="Three panels of the same p53 AlphaFold model in grey, titled Pathogenic (244), Uncertain (577) and Benign (160). In the pathogenic panel red spheres pack the DNA-binding domain and the tails are bare; in the benign panel small blue spheres line the long disordered loops and few sit on the domain; the uncertain panel has red spheres on the domain and blue ones along the loops"></p>

## AlphaFold confidence in AlphaFold DB's own bands

p53 folds two of its domains and leaves the rest loose. The DNA-binding and
tetramerization domains have a median pLDDT of 97 and 94; the N-terminal 93
residues, the linker and the C-terminal tail have 43-47, and almost all of
their residues are under 70. The three commonest cancer hotspots, R175, R248
and R273, sit in the folded core (pLDDT 97-99). A binned
<code>scale_colour_stepsn()</code> draws the bands.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/plddt-ggplot.webp" alt="p53's AlphaFold model drawn by ggplot2 as a cartoon colored in pLDDT bands, dark blue in the folded DNA-binding domain and orange in the disordered termini, with R175, R248 and R273 as labelled magenta spheres"></td>
<td width="50%"><img src="../man/figures/gallery/plddt-pymol.webp" alt="The same plot ray-traced by PyMOL as a cartoon in the same bands and at the same angle, the three hotspots as magenta spheres"></td></tr>
</table>

## Pathogenic TP53 variants are buried, benign ones on the surface

<code>genome_to_residue()</code> places ClinVar's missense variants on chain B
of 1TUP, the core domain in the DNA's major groove, each sphere sized by its
variant count. A pathogenic site has a median of 20 Cα within 10 Å, a benign
one 13 (Wilcoxon p = 5 × 10<sup>-7</sup>); the panel beside the structure shows
each site. The other p53 chains and the DNA each have their own colour.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/clinvar-ggplot.webp" alt="1TUP drawn by ggplot2: p53 chains A, B and C in pale green, grey and lavender on an orange DNA duplex, chain B covered in red spheres for pathogenic missense variants and blue for benign ones; beside it, a box plot of each site's Cα neighbours within 10 Å, the pathogenic sites higher than the benign"></td>
<td width="50%"><img src="../man/figures/gallery/clinvar-pymol.webp" alt="The structure ray-traced by PyMOL: red pathogenic spheres fill chain B's core above the DNA, blue benign ones sit around its rim"></td></tr>
</table>

## AlphaMissense falls with distance from PTEN's active site

PTEN's AlphaFold model coloured by each residue's mean pathogenicity over its
substitutions. Over the phosphatase and C2 domains it averages 0.98 within 10 Å
of the catalytic C124, then 0.89, 0.75 and 0.63 in each 10 Å shell out, and
0.47 beyond 40 Å, as the panel beside the structure plots.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/alphamissense-ggplot.webp" alt="PTEN drawn by ggplot2 with a blue-white-red scale, red across the phosphatase core and blue on its loops and tail, a yellow sphere on C124; beside it, each residue's AlphaMissense mean against its distance from C124, high near C124 and spreading lower past 20 Å"></td>
<td width="50%"><img src="../man/figures/gallery/alphamissense-pymol.webp" alt="The same plot ray-traced by PyMOL: a red phosphatase core of helices and sheets with pale and blue loops, C124 as a yellow sphere"></td></tr>
</table>

## A drug's pocket under switch II

KRAS G12C bound to sotorasib (6OIM), the residues within 9 Å of the drug picked
in R from the residue table. Six of the 13 are switch II's (58-63), the rest
the P-loop with C12, to which the drug bonds, and H95, Y96 and Q99 of helix α3.
The crystal holds GDP: sotorasib binds the inactive state, under the switch
that moves when KRAS turns on (the KRAS switch row below).

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/pocket-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey with its P-loop purple, switch I pale blue, switch II teal and helix α3 green, pocket residues as small dark spheres around an orange sphere for sotorasib, C12 in magenta and GDP labelled"></td>
<td width="50%"><img src="../man/figures/gallery/pocket-pymol.webp" alt="The same plot ray-traced by PyMOL: sotorasib in orange sticks between teal switch II and green helix α3, pocket residues as dark sticks, C12 as a magenta sphere, GDP in grey sticks above"></td></tr>
</table>

## PD-1 closes a loop over PD-L1

PD-1 against PD-L1 (4ZQK), each chain's residues within 9 Å of the other in a
darker shade, and unbound PD-1 (3RRQ) laid on it by <code>superpose()</code>,
its CC′ loop in dark grey. Bound and unbound PD-1 agree to a median 0.36 Å per
Cα, except at the CC′ loop: residues 74-76 move up to 8.2 Å, and their Cα come
within 5.8-8.3 Å of PD-L1, against 9.9-13.2 Å unbound.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/interface-ggplot.webp" alt="PD-L1 in pale blue on the left and PD-1 in pale orange on the right drawn by ggplot2, the strands where they meet in dark blue and dark red, and unbound PD-1's CC' loop in dark grey hanging below the bound loop"></td>
<td width="50%"><img src="../man/figures/gallery/interface-pymol.webp" alt="The same plot ray-traced by PyMOL: two immunoglobulin domains side by side, the touching strands of each in dark blue and dark red, unbound PD-1's CC' loop in dark grey"></td></tr>
</table>

## One protein in 1D and 3D

ClinVar's pathogenic missense counts along p53, composed with patchwork above
its AlphaFold model in the same domain colours and with the same hotspots. 229
of the 244 pathogenic variants fall in the DNA-binding domain, half the
protein; the transactivation domain has none.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/track-ggplot.webp" alt="A lollipop plot of pathogenic missense counts along p53 over bars for its transactivation, DNA-binding and tetramerization domains, above p53's structure in the same domain colours with the busiest residues as red spheres"></td>
<td width="50%"><img src="../man/figures/gallery/track-pymol.webp" alt="The structure half ray-traced by PyMOL: the DNA-binding domain in green with red spheres on its hotspots, the tetramerization helix in orange, the disordered regions in grey"></td></tr>
</table>

## One base to one contact

The sickle cell variant rs334, carried by <code>genome_to_residue()</code> from
chr11:5,227,002 to valine 6 of a β chain in deoxyhemoglobin S (2HBS), where it
reaches the F85 and L88 of the next molecule's β chain and joins the two into a
fibre.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/sickle-ggplot.webp" alt="Two hemoglobin tetramers drawn by ggplot2 side by side, all helices, the first in blues and the second in oranges, touching at one point where a magenta sphere labelled V6 (rs334) on the second meets two teal spheres labelled F85, L88 on the first"></td>
<td width="50%"><img src="../man/figures/gallery/sickle-pymol.webp" alt="The same plot ray-traced by PyMOL, each chain's heme in green sticks, the magenta valine of one tetramer against the teal pocket of the other"></td></tr>
</table>

## What moves when KRAS switches on

The GDP state (4OBE) laid on the GTP state (6GOD) by <code>superpose()</code>,
the GTP state colored by how far each Cα moved and the GDP state drawn in blue
at the two switches. The hotspot Q61 rides switch II, 4.9 Å from where it was;
G12 and G13 stay put beside the nucleotide.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/switch-ggplot.webp" alt="KRAS drawn by ggplot2 in pale grey, its two switch loops red where the GTP state has moved and their GDP-state positions in blue beside them, yellow spheres on G12, G13 and Q61, Q61 on the red switch II"></td>
<td width="50%"><img src="../man/figures/gallery/switch-pymol.webp" alt="The same plot ray-traced by PyMOL: a grey KRAS with its nucleotide in sticks, red and blue copies of the two switches diverging at the left, and three yellow spheres, Q61 on the red loop"></td></tr>
</table>

## What an isoform keeps of an interface

RAD51C isoform 2's AlphaFold model (O43502-2, 134 of 376 residues) laid by
<code>superpose(on = 90:134)</code> on the canonical chain of AlphaFold DB's
predicted RAD51C–XRCC3 complex, as <a
href="https://cmdcolin.github.io/isoform-explorer/">isoform explorer</a>
superposes it (0.74 Å over 38 Cα). Of the 52 RAD51C residues within 8 Å of
XRCC3, the isoform keeps 6.

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/isoform-ggplot.webp" alt="Drawn by ggplot2: XRCC3 in pale orange beside RAD51C, whose first 134 residues are grey and the rest pale lilac; the blue isoform model lies over the grey part, and 52 spheres mark the RAD51C residues touching XRCC3, 46 red on the lilac part the isoform lacks and 6 blue near residue 130"></td>
<td width="50%"><img src="../man/figures/gallery/isoform-pymol.webp" alt="The same plot ray-traced by PyMOL: the blue isoform over RAD51C's grey N-terminal part, red contact residues lining the lilac core where it meets the orange XRCC3"></td></tr>
</table>

## An interface only some isoforms carry

AlphaFold DB's predicted complex of APP with the protease KLK11, APP's folded
domains colored by the isoforms that carry them. All 14 APP residues within 8 Å
of KLK11 lie in the Kunitz domain, which APP751 keeps and the neuronal APP695
lacks; APP751's own model folds it as the complex does (0.41 Å over 53 Cα, by
<code>superpose()</code>).

<table>
<tr><th>ggplot2</th><th>pymol_save()</th></tr>
<tr><td width="50%"><img src="../man/figures/gallery/kunitz-ggplot.webp" alt="Drawn by ggplot2: KLK11 in pale tan against APP's E1 and E2 domains in pale blue, the orange Kunitz domain between them with a ring of red spheres where it presses into KLK11, a sliver of purple OX-2 at its edge"></td>
<td width="50%"><img src="../man/figures/gallery/kunitz-pymol.webp" alt="The same plot ray-traced by PyMOL: the orange Kunitz domain's red contact residues against the tan protease, APP's E1 above and E2's long helices below in pale blue"></td></tr>
</table>

## The exon that holds GAPDH together, with ggjbrowse

[ggjbrowse](https://github.com/GMOD/ggjbrowse) reads genome tracks as JBrowse
draws them. This example combines it with both mappers to ask what one exon
adds to how GAPDH assembles. g2p_mapper's codons give each residue the exon
that encodes it, and translate the transcript from the genome, matching UniProt
letter for letter. p2s_mapper places the residues on 1U8F, the GAPDH tetramer.
The walkthrough is in [genome-to-structure.md](genome-to-structure.md).

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="../man/figures/gapdh-linked.webp" alt="A linked figure in five lettered panels: A, GAPDH-201's gene model on chr12 with its eight coding exons numbered, exon 7 orange and the rest blue; B, phyloP across it, high over every coding exon; C, ribbons joining each coding exon's genome span to the residues it encodes, exon 7's orange ribbon covering residues 176 to 313; D, lanes along chain P marking the exon that encodes each residue and the residues that touch chains O, Q and R, most of them in the orange stretch, with the S-loop tip beside chain Q's NAD; E, the GAPDH tetramer with chain P blue and orange, chains O, Q and R green, lavender and pink, NAD as dark spheres and chain P's S-loop tip as orange spheres against chain Q's NAD"></td>
<td><img src="../man/figures/gapdh-pymol.webp" alt="The structure panel ray-traced by PyMOL: chain P blue with its exon-7 domain orange, chains O, Q and R green, lavender and pink, the NAD as dark spheres and chain P's S-loop tip as orange spheres reaching chain Q's NAD, labelled as in the ggplot2 panel"></td></tr>
<tr><td colspan="2">GAPDH works as a tetramer. Exon 7, its largest coding exon at 413 bases,
encodes residues 176-313, most of the catalytic domain (orange). It encodes
41% of the chain but 49 of the 63 residues where chain P comes within 8 Å of
another chain (panel D). Among them is the S-loop, whose tip, residues 188-191,
reaches across to the NAD bound by chain Q: each subunit's cofactor site is
finished by a neighbour, and exon 7 encodes that reach. Conservation (B)
doesn't single out exon 7; its median phyloP is no higher than the other
coding exons'.</td></tr>
</table>

## An exon skipped, from reads to structure

Many lung cancers carry a DNA change at a splice site around _MET_ exon 14 that
makes the RNA skip the exon. Exon 14 encodes tyrosine 1003, which CBL binds to
mark the MET receptor for degradation. This figure follows the skip in two
CCLE cell lines from the reads to the structure: ggjbrowse draws the reads as
JBrowse does, `genome_to_protein()` finds the residues exon 14 encodes
(963-1010), and `map_protein()` places them on 3BUX, CBL bound to MET residues
998-1005. The script is [tools/demo-met.R](../tools/demo-met.R); it follows
jbrowse-components'
[MET exon 14
tutorial](https://jbrowse.org/jb2/docs/tutorials/protein_variants_met_exon14/)
and reads its BAM files by URL.

<table>
<tr><th width="55%">ggjbrowse + ggplot2, composed with patchwork</th><th width="45%">pymol_save() of the structure panel</th></tr>
<tr><td><img src="../man/figures/met-linked.webp" alt="Four panels, top to bottom: NCI-H596 RNA-seq coverage over MET exons 13 to 15 with an arc of 339 reads joining exon 13 to exon 15 and almost no coverage on exon 14; EBC-1 RNA-seq with arcs of 462 and 475 reads into and out of exon 14; NCI-H596 DNA reads sorted on the first base of the intron after exon 14, every read carrying a red T; and CBL's TKB domain in pale grey holding the short orange MET peptide, phosphotyrosine 1003 as a magenta sphere"></td>
<td><img src="../man/figures/met-pymol.webp" alt="The structure panel ray-traced by PyMOL: CBL's TKB domain in pale blue, the orange MET peptide in its groove, pY1003 in magenta sticks against teal CBL residues"></td></tr>
<tr><td colspan="2">NCI-H596 joins exon 13 straight to exon 15 in 339 reads and enters exon
14 in 8, and all 15 of its DNA reads at the first base of the next intron
read T where the donor site needs G. EBC-1 keeps the exon. Every MET residue in
3BUX is encoded by exon 14, so the skipped receptor lacks the whole stretch CBL
grips.</td></tr>
</table>
