# Developing ggprotein3d

## The bundle

`inst/js/ggprotein3d.js` is built by `pnpm bundle` (`tools/bundle.sh`) from
`tools/bridge.js` and the g2p_mapper and p2s_mapper releases pinned in
`package.json`, and git tracks it. R calls the bridge's functions with JSON
(`js_call()` in `R/js.R`). Positions inside the bridge are 0-based, as the
libraries number them, and R converts them to 1-based on the way out.

`tools/structure.js` reads mmCIF and PDB text for the bridge. It numbers
entities as Mol\* does, so that a residue R names is the one the plugin draws:

- mmCIF: an entity's sequence is `entity_poly_seq`, and its seqIds are
  `label_seq_id`
- PDB: the observed residues of each chain, and seqIds are the author numbers

## Keeping the bundle current

R users get the mappers only through the tracked bundle, so CI keeps it
current:

- `update-deps.yml`, daily or on a `dependency-released` dispatch, runs
  `tools/update-deps.sh` (the mappers and esbuild to their latest releases,
  then `pnpm bundle`) and commits to `main` once the numbering check below and
  `R CMD check` pass
- `check.yml`, on every push, rebuilds the bundle from the lockfile and fails
  if it differs from the tracked one, so a hand edit or a stale bundle cannot
  land
- `hosted.yml`, weekly, fetches from AlphaFold DB and RCSB, and validates and
  draws the docs' specs in the live plugin

A mapper release can start the update at once:
`gh api repos/GMOD/ggprotein3d/dispatches -f event_type=dependency-released`.

## Numbering checked against Mol*

`node tools/molstar-conformance.mjs`, which check.yml runs on every push, reads
each file in `tests/conformance`, plus synthetic PDB files built around Mol*'s
PDB rules, with both `readStructure()` and Mol*. Mol* is pinned in
`package.json` to the plugin's version, and the plugin's own
`extractEntities()` from p2s_mapper does the reading. The script then compares
every polymer entity's sequence and label_seq_ids, and every observed residue's
label_seq_id. The files cover SEQRES (1TUP, 1ATP, 1HHO), insertion codes (1PPB,
in both formats), NMR models (1D3Z), modified residues (1ATP's TPO and SEP),
modified bases (1EHZ), DNA and hemes, and the synthetic ones unobserved loops,
which `alignToSeqres()` skips as Mol*'s own alignment does. A PDB file's free
amino-acid ligand is the one residue the two may disagree on: Mol* numbers it
into the chain, and `readStructure()` reads it as the ligand its mmCIF file says. `tools/update-deps.sh` leaves Mol* where it is; move it with the
plugin. A file that reads differently from Mol* is a fixture to add here.

That matches p2s_mapper's `Entity` (see its `extractStructureSequences.ts`). A
mapping rule change belongs in p2s_mapper; bump the pin and rebundle.

## The spec compiler

`protein3d_spec()` in `R/spec.R` builds the plot with `ggplot_build()` and reads
each layer by its geom class. Residue layers carry a `site` aesthetic, `A:248`
or a ligand's component id, so the built data names each mark's site.

`view_color()` lists the ways the plugin's one color channel can say the
backbones' colouring (a field of its own, a constant, one color to a chain or
structure, a lookup by protein position or by site) and compares the colour each
paints a residue with the one `backbone_residues()` says the plot does. It takes
the way that leaves out the fewest of the plot's colours, then the one that paints the
fewest residues another, with a warning of how many where that is not none. Colours
come first because a highlighted stretch is few residues and the point of its
figure. A residue with no value, grey in both, is not counted.
`tests/testthat/test-paint.R` repaints each spec by the plugin's documented
rules and compares it with the colours ggplot2 built. The
camera comes from the `protein_view()` rotation, whose rows are the page's x, y
and toward-the-viewer axes in structure coordinates.

## Checking against the plugin

```sh
Rscript tools/specs.R /tmp/specs                 # docs figures: ggplot PNGs and specs
node tools/check-specs.mjs /tmp/specs            # the plugin's schema, and its own checks
node tools/check-specs.mjs /tmp/specs --shots    # and screenshot each in JBrowse Web
```

`PROTEIN3D` names the plugin checkout whose schema is read and whose checks are
bundled, by default `~/src/jb2plugins/jbrowse-plugin-protein3d`; it needs its
`pnpm install`. The `check-*.json` specs are of plots the plugin once refused or
drew otherwise, and no figure's. `--shots` opens jbrowse.org's
`code/jb2/main` with UCSC hg38's config, which loads the plugin from the store,
and fails on a page error or on any notice the view shows, such as a spec member
the launch ignored. The 3D figures in docs/rendering.md and docs/mapping.md are those screenshots.

## The cartoon

`geom_backbone()` draws in three steps, each in a file of `R/`:

- `cartoon.R`: `run_pieces()` cuts each run of residues into pieces along
  Mol\*'s spline, each with its kind (tube, helix or strand) and the ribbon's
  direction across it at both ends. `StatBackbone` returns these, in
  angstroms, and a nucleotide's stick and plate (`plate_pieces()`).
- `scene.R`: `cartoon_scene()` builds the polygons that face the viewer,
  which are a tube's and helix's strips, a strand's box, a base's plates, and
  a fin behind each edge where a surface turns out of sight. The fins are the
  outline.
- `visibility.R`: `visible_order()` ray-casts those polygons into a coarse
  image, drops the hidden ones, cuts two that pass through each other along
  the line they meet on, and returns the rest in the order to paint them.

The last two run in `makeContent()`, when the plot is drawn, because the
outline's width and the image's pixels are in mm of the page. The tests call
`cartoon_polygons()` in `geoms.R`, which runs both for a page of a given
scale. [docs/hidden-surfaces.md](docs/hidden-surfaces.md) describes the method
and cites its sources, and `Rscript tools/hidden-surfaces.R <out dir>` draws
its figure.

`geom_residue()`'s spheres join the cartoon's scene. Each layer's grob holds
its shapes in angstroms, and `share_scene()` in `geoms.R` wraps the `render()` of
the plot's ggplot2 `Layout`, which is handed every layer's grobs, to put them
in one. `sticks.R` makes the pieces of `mark = "stick"`, whose atoms and bonds
`readAtoms()` in `tools/structure.js` reads from the structure's text when such a
plot is built. `spheres.R` cuts the polygons that pass through a sphere, and the
spheres that pass through each other. `render()` is
internal to ggplot2: were it renamed, the spheres would draw over the cartoon,
and `test-spheres.R` would fail.

## Static renders

`pymol_script()` in `R/pymol.R` compiles from the same `protein3d_spec()` the
view reads, plus the colour and alpha of each residue as the last backbone layer
to draw it does (`backbone_residues()`). A structure `superpose()` moved is moved
in the script (`pml_transform()`), and `view_camera()` takes a moved first
structure's camera back to where its file has it, which is where the view loads
it. PyMOL's `set_view` takes the `protein_view()` rotation
as is, column-major, so its camera matches the plot. `protein3d_save()` in
`R/save.R` opens the view through chromote, waits for the plugin's
`protein-view-ready` marker, and calls Mol*'s `viewportScreenshot` helper on the
view's `molstarPluginContext`.

The gallery (docs/gallery.md) is `Rscript tools/gallery.R <dir>`, then
`python3 tools/to-webp.py <dir>`. It needs PyMOL; a scratch venv with
`uv pip install pymol-open-source` is enough, named by
`options(ggprotein3d.pymol = ...)`.

The PKM and MET figures are `tools/demo-pkm.R` and `tools/demo-met.R`, and
docs/showcase.md's are `tools/showcase-*.R`, each run as
`Rscript tools/<script> <dir>` and then
`python3 tools/to-webp.py <dir> man/figures/showcase` (`man/figures` for the
two demos). `showcase-mode.R` writes `mode-anim.webp` itself, to be copied there.
Each prints the numbers its section quotes, so update the two
together. The PDB, GTEx and UniProt data are fetched live, so the KRAS counts
grow with the PDB.
