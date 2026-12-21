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

That matches p2s_mapper's `Entity` (see its `extractStructureSequences.ts`). A
mapping rule change belongs in p2s_mapper; bump the pin and rebundle.

## The spec compiler

`protein3d_spec()` in `R/spec.R` builds the plot with `ggplot_build()` and reads
each layer by its geom class. Residue layers carry a `site` aesthetic, `A:248`
or a ligand's component id, so the built data names each mark's site. The
camera comes from the `protein_view()` rotation, whose rows are the page's x, y
and toward-the-viewer axes in structure coordinates.

## Checking against the plugin

```sh
Rscript tools/specs.R /tmp/specs                 # README figures: ggplot PNGs and specs
node tools/check-specs.mjs /tmp/specs            # validate against ProteinViewLaunch.schema.json
node tools/check-specs.mjs /tmp/specs --shots    # and screenshot each in JBrowse Web
```

`PROTEIN3D` names the plugin checkout whose schema is read, by default
`~/src/jb2plugins/jbrowse-plugin-protein3d`. `--shots` opens jbrowse.org's
`code/jb2/main` with UCSC hg38's config, which loads the plugin from the store,
and fails on a page error or on any notice the view shows, such as a spec member
the launch ignored. The README's 3D figures are those screenshots.

## Static renders

`pymol_script()` in `R/pymol.R` compiles from the same `protein3d_spec()` the
view reads, plus each residue's colour from the backbone layer's scale
(`residue_colours()`). PyMOL's `set_view` takes the `protein_view()` rotation
as is, column-major, so its camera matches the plot. `protein3d_save()` in
`R/save.R` opens the view through chromote, waits for the plugin's
`protein-view-ready` marker, and calls Mol*'s `viewportScreenshot` helper on the
view's `molstarPluginContext`.

The README gallery is `Rscript tools/gallery.R <dir>`, then
`python3 tools/to-webp.py <dir>`. It needs PyMOL; a scratch venv with
`uv pip install pymol-open-source` is enough, named by
`options(ggprotein3d.pymol = ...)`.
