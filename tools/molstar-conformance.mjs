// Holds tools/structure.js to Mol*'s own reading of each structure, so a
// residue ggprotein3d names is the residue the protein3d plugin draws.
//
// For every file in tests/conformance, and for synthetic PDB files built
// below around the rules Mol* applies to PDB files, it reads the structure
// twice: with readStructure(), and with Mol* (the version the plugin ships,
// pinned in package.json) through p2s_mapper's extractEntities(), the
// function the plugin itself numbers residues with. Then it compares:
// - each polymer entity's sequence, label_seq_ids and nucleic-acid flag,
//   entities matched by their chains (Mol* gives a PDB file's ligands entity
//   ids of their own, so ids are not compared there)
// - each observed polymer residue's label_seq_id, by chain, author number
//   and insertion code, over the first model
//   node tools/molstar-conformance.mjs
import fs from 'node:fs'
import path from 'node:path'
import zlib from 'node:zlib'
import { fileURLToPath } from 'node:url'

import { CIF } from 'molstar/lib/mol-io/reader/cif.js'
import { parsePDB } from 'molstar/lib/mol-io/reader/pdb/parser.js'
import { trajectoryFromMmCIF } from 'molstar/lib/mol-model-formats/structure/mmcif.js'
import { trajectoryFromPDB } from 'molstar/lib/mol-model-formats/structure/pdb.js'
import { Task } from 'molstar/lib/mol-task/index.js'
import { extractEntities } from 'p2s_mapper'

import { readStructure } from './structure.js'

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const dir = path.join(root, 'tests/conformance')

async function molstarModel(text) {
  const isCif = /^data_/m.test(text.slice(0, 2000))
  let trajectory
  if (isCif) {
    const parsed = await CIF.parse(text).run()
    if (parsed.isError) throw new Error(parsed.message)
    trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0]).run()
  } else {
    const parsed = await parsePDB(text).run()
    if (parsed.isError) throw new Error(parsed.message)
    trajectory = await trajectoryFromPDB(parsed.result).run()
  }
  return Task.resolveInContext(trajectory.getFrameAtIndex(0))
}

// chain|auth_seq_id|ins_code -> label_seq_id, for each polymer residue Mol*
// reads in the model
function molstarResidues(model) {
  const h = model.atomicHierarchy
  const out = new Map()
  const { entities } = model
  for (let r = 0; r < h.residues._rowCount; r++) {
    const atom = h.residueAtomSegments.offsets[r]
    const c = h.chainAtomSegments.index[atom]
    const entityId = h.chains.label_entity_id.value(c)
    const type = entities.data.type.value(entities.getEntityIndex(entityId))
    if (type !== 'polymer') continue
    const key = [
      h.chains.auth_asym_id.value(c),
      h.residues.auth_seq_id.value(r),
      h.residues.pdbx_PDB_ins_code.value(r),
    ].join('|')
    out.set(key, h.residues.label_seq_id.value(r))
  }
  return out
}

function ourResidues(s) {
  const r = s.residues
  const out = new Map()
  r.chain.forEach((chain, i) => {
    if (r.polymer[i]) {
      out.set([chain, r.authSeqId[i], r.insCode[i]].join('|'), r.labelSeqId[i])
    }
  })
  return out
}

const sameChains = (a, b) => [...a].sort().join(',') === [...b].sort().join(',')

async function compare(name, text) {
  const problems = []
  const ours = readStructure(text)
  const model = await molstarModel(text)
  const theirs = extractEntities({ obj: { data: model } }) ?? []
  for (const e of theirs) {
    const o = ours.entities.find(x => sameChains(x.chains, e.chains))
    const label = `entity ${e.entityId} (${e.chains.join(',') || 'no chain'})`
    if (!o) {
      problems.push(`${label}: Mol* has it, readStructure has no entity of those chains`)
      continue
    }
    if (o.seq !== e.seq) {
      problems.push(`${label}: sequence differs\n    Mol*: ${e.seq}\n    ours: ${o.seq}`)
    }
    if (o.seqIds.join(',') !== e.seqIds.join(',')) {
      problems.push(`${label}: label_seq_ids differ, Mol* ${e.seqIds.slice(0, 8).join(',')}... ours ${o.seqIds.slice(0, 8).join(',')}...`)
    }
    if (Boolean(o.nucleicAcid) !== Boolean(e.nucleicAcid)) {
      problems.push(`${label}: nucleic acid Mol* ${Boolean(e.nucleicAcid)}, ours ${Boolean(o.nucleicAcid)}`)
    }
  }
  for (const o of ours.entities) {
    if (!theirs.some(e => sameChains(o.chains, e.chains))) {
      problems.push(`entity ${o.entityId} (${o.chains.join(',')}): readStructure has it, Mol* has no polymer entity of those chains`)
    }
  }
  const mr = molstarResidues(model)
  const or = ourResidues(ours)
  let shown = 0
  for (const [key, label] of mr) {
    const mine = or.get(key)
    if (mine !== label && shown++ < 5) {
      problems.push(`residue ${key}: label_seq_id Mol* ${label}, ours ${mine ?? 'not a polymer residue'}`)
    }
  }
  for (const key of or.keys()) {
    if (!mr.has(key) && shown++ < 5) {
      problems.push(`residue ${key}: a polymer residue to readStructure only`)
    }
  }
  console.log(`${problems.length ? 'FAIL' : 'ok  '} ${name} (${theirs.length} polymer entities, ${mr.size} residues)`)
  for (const p of problems) console.log(`  ${p}`)
  return problems.length === 0
}

// Synthetic PDB files, one per rule Mol* applies to a PDB file
function atom(serial, name, comp, chain, num, ins = ' ', record = 'ATOM  ') {
  const x = (serial * 1.5).toFixed(3)
  return `${record}${String(serial).padStart(5)} ${name.padEnd(4)} ${comp.padStart(3)} ${chain}${String(num).padStart(4)}${ins}   ${x.padStart(8)}${'0.000'.padStart(8)}${'0.000'.padStart(8)}  1.00 20.00           C`
}
const residues = (chain, list, record) =>
  list.map(([comp, num, ins], i) => atom(i + 1, 'CA', comp, chain, num, ins ?? ' ', record))
const seqres = (chain, comps) =>
  `SEQRES   1 ${chain} ${String(comps.length).padStart(4)}  ${comps.join(' ')}`
const pdb = lines => `${lines.join('\n')}\nEND\n`

const synthetic = {
  'no SEQRES, numbered from 94 with a gap': pdb(residues('A', [
    ['SER', 94], ['SER', 95], ['VAL', 96], ['PRO', 120], ['GLN', 121],
  ])),
  'SEQRES longer than the observed residues': pdb([
    seqres('A', ['MET', 'GLY', 'ALA', 'SER', 'LYS', 'VAL', 'PRO']),
    ...residues('A', [['ALA', 10], ['SER', 11], ['VAL', 13], ['PRO', 14]]),
  ]),
  'insertion codes, no SEQRES': pdb(residues('A', [
    ['GLY', 10], ['ALA', 10, 'A'], ['ALA', 10, 'B'], ['SER', 11],
  ])),
  'a blank chain id': pdb(residues(' ', [['MET', 1], ['GLY', 2], ['ALA', 3]])),
  'a modified residue in a HETATM record, with SEQRES': pdb([
    seqres('A', ['GLY', 'TPO', 'SER']),
    atom(1, 'CA', 'GLY', 'A', 1),
    atom(2, 'N', 'TPO', 'A', 2, ' ', 'HETATM'),
    atom(3, 'CA', 'TPO', 'A', 2, ' ', 'HETATM'),
    atom(4, 'C', 'TPO', 'A', 2, ' ', 'HETATM'),
    atom(5, 'CA', 'SER', 'A', 3),
  ]),
  'MSE as an ATOM record, no SEQRES': pdb([
    atom(1, 'CA', 'GLY', 'A', 1),
    atom(2, 'N', 'MSE', 'A', 2),
    atom(3, 'CA', 'MSE', 'A', 2),
    atom(4, 'C', 'MSE', 'A', 2),
  ]),
  'two chains of one sequence': pdb([
    ...residues('A', [['GLY', 1], ['ALA', 2]]),
    ...residues('B', [['GLY', 1], ['ALA', 2]]),
  ]),
}

let ok = true
for (const [name, text] of Object.entries(synthetic)) {
  ok = (await compare(`synthetic: ${name}`, text)) && ok
}
for (const f of fs.readdirSync(dir).sort()) {
  const raw = fs.readFileSync(path.join(dir, f))
  const text = (f.endsWith('.gz') ? zlib.gunzipSync(raw) : raw).toString('utf8')
  ok = (await compare(f, text)) && ok
}
for (const f of ['1TUP.cif.gz', 'AF-P04637-F1.cif.gz']) {
  const text = zlib.gunzipSync(fs.readFileSync(path.join(root, 'inst/extdata', f))).toString('utf8')
  ok = (await compare(`inst/extdata/${f}`, text)) && ok
}
process.exit(ok ? 0 : 1)
