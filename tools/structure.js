// Reads an mmCIF or PDB file into what ggprotein3d needs: each polymer
// entity's sequence, numbered as Mol* numbers it, and one point per residue.
//
// Numbering follows the rules p2s_mapper's Entity documents, so a position R
// computes addresses the same residue in the protein3d plugin's Mol* view:
// - mmCIF: an entity's sequence is entity_poly_seq, every residue observed or
//   not, and seqIds are its label_seq_id
// - PDB: Mol* builds the sequence from the observed residues, and label_seq_id
//   is the author number, so seqIds are auth_seq_id
//
// A residue's secondary structure is the file's own record of it, 'H' in a
// helix, 'E' in a strand and 'C' elsewhere, and hasSs says whether the file
// records any. A polyproline or left-handed helix is no coil a cartoon
// draws, so it stays 'C'.
//
// A residue's point is its CA (a nucleotide's C4'), or the centroid of its
// atoms when that atom is missing; a ligand's point is its centroid. Only the
// first model is read, and of alternate locations only the first.
//
// A polymer residue's guide atom (gx, gy, gz) is the atom PyMOL and Mol*
// orient its cartoon by: an amino acid's carbonyl O, which a ribbon's face
// turns toward, and a nucleotide's N1 (purine) or N3 (pyrimidine), the far
// end of the rung drawn from its C4' across the base pair. It is null where
// the residue lacks that atom.
//
// A nucleotide is told by its atoms as well as its name, a C4' and no CA, so
// the modified bases of a tRNA are nucleotides with no table of them.

const THREE_TO_ONE = {
  ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E',
  GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F',
  PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', SEC: 'U',
  PYL: 'O', MSE: 'M', ASX: 'B', GLX: 'Z',
  // common modified residues, as their parents
  TPO: 'T', SEP: 'S', PTR: 'Y', MLY: 'K', M3L: 'K', HYP: 'P', CSO: 'C',
  CME: 'C', KCX: 'K', LLP: 'K', PCA: 'E', CSD: 'C', OCS: 'C',
  DA: 'A', DC: 'C', DG: 'G', DT: 'T', DU: 'U', DI: 'I',
  A: 'A', C: 'C', G: 'G', U: 'U', T: 'T', I: 'I',
}
const NUCLEOTIDES = new Set(['DA', 'DC', 'DG', 'DT', 'DU', 'DI', 'A', 'C', 'G', 'U', 'I'])
// with the names molecular dynamics programs give it
const WATER = new Set([
  'HOH', 'WAT', 'DOD', 'H2O', 'D3O', 'SOL', 'TIP', 'TIP3', 'TIP4', 'TP3', 'SPC',
])
// Ligands with a nucleotide's backbone atoms, which are a chain's residues
// only where SEQRES lists them
const MONONUCLEOTIDES = new Set([
  'FMN', 'NCN', 'FNS', 'FMA', 'ATP', 'ADP', 'AMP', 'GTP', 'GDP', 'GMP',
])

// A PDB file names no modified residue's parent, so Mol* reads every residue
// but the standard amino acids and nucleotides as X, MSE included; an mmCIF
// file's canonical sequence names them
const STANDARD = new Set([
  'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU',
  'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
  ...NUCLEOTIDES,
])
function pdbOneLetter(comp) {
  return STANDARD.has(comp) ? oneLetter(comp) : 'X'
}

function oneLetter(comp) {
  return THREE_TO_ONE[comp] ?? 'X'
}

const missing = v => v === undefined || v === '.' || v === '?'

// Tokens of a CIF file, quotes and semicolon text fields resolved
function* cifTokens(text) {
  const lines = text.split(/\r?\n/)
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i]
    if (line.startsWith(';')) {
      const parts = [line.slice(1)]
      while (++i < lines.length && !lines[i].startsWith(';')) {
        parts.push(lines[i])
      }
      yield { value: parts.join('\n').trim(), quoted: true }
      continue
    }
    let j = 0
    const n = line.length
    while (j < n) {
      const c = line[j]
      if (c === ' ' || c === '\t') {
        j++
      } else if (c === '#') {
        break
      } else if (c === "'" || c === '"') {
        let k = j + 1
        while (k < n && !(line[k] === c && (k + 1 === n || /\s/.test(line[k + 1])))) {
          k++
        }
        yield { value: line.slice(j + 1, k), quoted: true }
        j = k + 1
      } else {
        let k = j
        while (k < n && line[k] !== ' ' && line[k] !== '\t') {
          k++
        }
        yield { value: line.slice(j, k), quoted: false }
        j = k
      }
    }
  }
}

// The categories of a CIF file's first data block, each a table of columns
function parseCif(text) {
  const cats = {}
  const column = name => {
    const dot = name.indexOf('.')
    const cat = name.slice(1, dot)
    const field = name.slice(dot + 1)
    cats[cat] ??= {}
    cats[cat][field] ??= []
    return cats[cat][field]
  }
  const tokens = cifTokens(text)
  let blocks = 0
  let pending = tokens.next()
  const keyword = t => !t.quoted && (t.value.startsWith('_') || t.value === 'loop_' || t.value.startsWith('data_'))
  while (!pending.done) {
    const t = pending.value
    if (!t.quoted && t.value.startsWith('data_')) {
      if (++blocks > 1) {
        break
      }
      pending = tokens.next()
    } else if (!t.quoted && t.value === 'loop_') {
      const cols = []
      pending = tokens.next()
      while (!pending.done && !pending.value.quoted && pending.value.value.startsWith('_')) {
        cols.push(column(pending.value.value))
        pending = tokens.next()
      }
      let k = 0
      while (!pending.done && !keyword(pending.value)) {
        cols[k % cols.length].push(pending.value.value)
        k++
        pending = tokens.next()
      }
    } else if (!t.quoted && t.value.startsWith('_')) {
      const col = column(t.value)
      pending = tokens.next()
      if (!pending.done) {
        col.push(pending.value.value)
        pending = tokens.next()
      }
    } else {
      pending = tokens.next()
    }
  }
  return cats
}

function residueTable() {
  return {
    chain: [], labelAsym: [], entity: [], labelSeqId: [], authSeqId: [],
    insCode: [], compId: [], aa: [], x: [], y: [], z: [], gx: [], gy: [], gz: [],
    b: [], polymer: [], nucleotide: [], ss: [],
  }
}

function isNucleotide(compId, hasAtom) {
  return NUCLEOTIDES.has(compId) || (hasAtom("C4'") && !hasAtom('CA'))
}

// Whether an entity is a nucleic acid: most of its observed residues are
function mostlyNucleotides(residues, idx) {
  return idx.filter(i => residues.nucleotide[i]).length > idx.length / 2
}

// Groups atoms into residues, one point each, and `members`, each residue's
// atoms
function collectResidues(atoms) {
  const byKey = new Map()
  for (const a of atoms) {
    let r = byKey.get(a.key)
    if (!r) {
      r = { ...a, atoms: [] }
      byKey.set(a.key, r)
    }
    r.atoms.push(a)
  }
  const out = residueTable()
  const members = []
  for (const r of byKey.values()) {
    members.push(r.atoms)
    const named = name => r.atoms.find(a => a.atom === name)
    const nucleic = r.polymer && isNucleotide(r.compId, name => named(name) !== undefined)
    const anchor = r.polymer ? named(nucleic ? "C4'" : 'CA') : undefined
    const pts = anchor ? [anchor] : r.atoms
    const mean = f => pts.reduce((s, a) => s + a[f], 0) / pts.length
    // the atom Mol* draws a cartoon through, whose B-factor colours it there
    const trace =
      (nucleic
        ? (named("O3'") ?? named('O3*') ?? named('P'))
        : named('CA')) ?? r.atoms[0]
    // a purine is the base with an N9
    const guide = r.polymer
      ? named(!nucleic ? 'O' : named('N9') ? 'N1' : 'N3')
      : undefined
    out.chain.push(r.chain)
    out.labelAsym.push(r.labelAsym)
    out.entity.push(r.entity)
    out.labelSeqId.push(r.labelSeqId)
    out.authSeqId.push(r.authSeqId)
    out.insCode.push(r.insCode)
    out.compId.push(r.compId)
    out.aa.push(oneLetter(r.compId))
    out.x.push(mean('x'))
    out.y.push(mean('y'))
    out.z.push(mean('z'))
    out.gx.push(guide ? guide.x : null)
    out.gy.push(guide ? guide.y : null)
    out.gz.push(guide ? guide.z : null)
    out.b.push(trace.b)
    out.polymer.push(r.polymer)
    out.nucleotide.push(nucleic)
    out.ss.push('C')
  }
  return { residues: out, members }
}

// Marks the residues of each range, which names a chain by `chainOf` and
// its ends by `numberOf`
function markRanges(residues, ranges, chainOf, numberOf) {
  const byChain = new Map()
  for (const r of ranges) {
    byChain.set(r.chain, [...(byChain.get(r.chain) ?? []), r])
  }
  residues.polymer.forEach((polymer, i) => {
    const n = numberOf(i)
    const hit = polymer && byChain.get(chainOf(i))?.find(r => n >= r.start && n <= r.end)
    if (hit) {
      residues.ss[i] = hit.ss
    }
  })
  return ranges.length > 0
}

// PDB helix classes 1, 3 and 5: right-handed alpha, pi and 3-10
const COILED = new Set(['1', '3', '5'])

function cifRanges(cats) {
  const ranges = []
  // ranges by author numbers alone, which some programs write, are left to
  // the trace
  const conf = cats.struct_conf?.beg_label_asym_id ? cats.struct_conf : undefined
  conf?.conf_type_id?.forEach((type, i) => {
    const helixClass = conf.pdbx_PDB_helix_class?.[i]
    const ss = type.startsWith('STRN')
      ? 'E'
      : type === 'HELX_P'
        ? missing(helixClass) || COILED.has(helixClass) ? 'H' : undefined
        : /^HELX_RH_(AL|3T|PI)_P$/.test(type) ? 'H' : undefined
    if (ss) {
      ranges.push({
        chain: conf.beg_label_asym_id[i],
        start: Number(conf.beg_label_seq_id[i]),
        end: Number(conf.end_label_seq_id[i]),
        ss,
      })
    }
  })
  const sheet = cats.struct_sheet_range
  sheet?.beg_label_asym_id?.forEach((chain, i) => {
    ranges.push({
      chain,
      start: Number(sheet.beg_label_seq_id[i]),
      end: Number(sheet.end_label_seq_id[i]),
      ss: 'E',
    })
  })
  return ranges
}

function readCif(text) {
  const cats = parseCif(text)
  const site = cats.atom_site
  if (!site?.Cartn_x) {
    throw new Error('the file has no atom_site coordinates')
  }
  const get = (f, i) => site[f]?.[i]
  const firstModel = get('pdbx_PDB_model_num', 0)
  const atoms = []
  const altSeen = new Map()
  for (let i = 0; i < site.Cartn_x.length; i++) {
    if (firstModel !== undefined && get('pdbx_PDB_model_num', i) !== firstModel) {
      continue
    }
    const compId = get('label_comp_id', i) ?? get('auth_comp_id', i)
    if (WATER.has(compId)) {
      continue
    }
    // a file without the label columns is read by its author ones, as Mol*
    // reads it
    const labelAsym = get('label_asym_id', i) ?? get('auth_asym_id', i)
    const seq = site.label_seq_id || get('group_PDB', i) === 'HETATM'
      ? get('label_seq_id', i)
      : get('auth_seq_id', i)
    const polymer = !missing(seq)
    const authSeqId = Number(get('auth_seq_id', i) ?? seq)
    const insCode = missing(get('pdbx_PDB_ins_code', i)) ? '' : get('pdbx_PDB_ins_code', i)
    const key = polymer
      ? `${labelAsym}|${seq}`
      : `${labelAsym}|${authSeqId}${insCode}|${compId}`
    const alt = get('label_alt_id', i)
    if (!missing(alt)) {
      const first = altSeen.get(key) ?? alt
      altSeen.set(key, first)
      if (alt !== first) {
        continue
      }
    }
    atoms.push({
      key,
      chain: missing(get('auth_asym_id', i)) ? labelAsym : get('auth_asym_id', i),
      labelAsym,
      // with no entities named, each chain is one
      entity: get('label_entity_id', i) ?? labelAsym,
      labelSeqId: polymer ? Number(seq) : null,
      authSeqId,
      insCode,
      compId,
      atom: get('label_atom_id', i) ?? get('auth_atom_id', i),
      element: get('type_symbol', i),
      x: Number(site.Cartn_x[i]),
      y: Number(site.Cartn_y[i]),
      z: Number(site.Cartn_z[i]),
      b: Number(get('B_iso_or_equiv', i) ?? NaN),
      polymer,
    })
  }
  const { residues, members } = collectResidues(atoms)
  const hasSs = markRanges(residues, cifRanges(cats), i => residues.labelAsym[i], i => residues.labelSeqId[i])

  const poly = cats.entity_poly ?? {}
  const polySeq = cats.entity_poly_seq ?? {}
  const ids = poly.entity_id ?? [...new Set(residues.entity.filter((e, i) => residues.polymer[i]))]
  const uniProt = uniProtReferences(cats)
  const entities = ids.map((entityId, k) => {
    const seqIds = []
    const letters = []
    const seen = new Set()
    if (polySeq.entity_id) {
      polySeq.entity_id.forEach((e, i) => {
        const num = Number(polySeq.num[i])
        if (e === entityId && !seen.has(num)) {
          seen.add(num)
          seqIds.push(num)
          letters.push(oneLetter(polySeq.mon_id[i]))
        }
      })
    } else {
      residues.entity.forEach((e, i) => {
        const num = residues.labelSeqId[i]
        if (e === entityId && residues.polymer[i] && !seen.has(num)) {
          seen.add(num)
          seqIds.push(num)
          letters.push(oneLetter(residues.compId[i]))
        }
      })
    }
    // the file's own sequence names a modified residue's parent
    const canonical = poly.pdbx_seq_one_letter_code_can?.[k]?.replace(/\s/g, '')
    const seq = letters
      .map((c, i) => (c === 'X' && canonical?.length === letters.length ? canonical[i] : c))
      .join('')
    const idx = residues.entity.flatMap((e, i) => (e === entityId && residues.polymer[i] ? [i] : []))
    const letterOf = new Map(seqIds.map((id, i) => [id, seq[i]]))
    idx.forEach(i => {
      if (residues.aa[i] === 'X') {
        residues.aa[i] = letterOf.get(residues.labelSeqId[i]) ?? 'X'
      }
    })
    const strands = poly.pdbx_strand_id?.[k]
    const chains = missing(strands)
      ? [...new Set(idx.map(i => residues.chain[i]))]
      : strands.split(',').map(s => s.trim())
    const type = poly.type?.[k]
    const ref = uniProt[entityId]
    return {
      entityId,
      seq,
      seqIds,
      chains,
      nucleicAcid: missing(type)
        ? mostlyNucleotides(residues, idx)
        : /nucleotide|peptide nucleic acid/i.test(type),
      ...(ref && ref.end - ref.start + 1 === letters.length
        ? { uniProt: { accession: ref.accession, start: ref.start } }
        : {}),
    }
  })
  const title = cats.struct?.title?.[0] ?? cats.entry?.id?.[0] ?? ''
  return {
    format: 'mmcif',
    models: new Set(site.pdbx_PDB_model_num).size || 1,
    id: cats.entry?.id?.[0] ?? '',
    title: missing(title) ? '' : title,
    // a ModelCIF file states its B-factor column holds pLDDT
    plddt: Boolean(cats.ma_qa_metric_local || cats.ma_qa_metric_global),
    hasSs,
    entities,
    residues,
    members,
  }
}

function uniProtReferences(cats) {
  const ref = cats.ma_target_ref_db_details
  const out = {}
  if (!ref?.target_entity_id) {
    return out
  }
  ref.target_entity_id.forEach((e, i) => {
    if (ref.db_name?.[i] === 'UNP' || ref.db_name?.[i] === 'UniProt') {
      out[e] = {
        accession: ref.db_accession[i],
        start: Number(ref.seq_db_align_begin?.[i]),
        end: Number(ref.seq_db_align_end?.[i]),
      }
    }
  })
  return out
}

// The 1-based SEQRES position of each observed residue, -1 for one the
// alignment leaves out. This is Mol*'s alignment (its align() in
// mol-model/sequence/alignment), scores and ties alike, so an unobserved loop
// is skipped where Mol* skips it: 5 for a match, -3 for a mismatch, 11 to open
// a gap and 1 for each residue more. Only two rows of scores are kept, and for
// each cell the steps that reach it.
const GAP_OPEN = -11
const GAP_EXTEND = -1
const FROM_DIAGONAL = 1
const FROM_V = 2
const V_EXTENDS = 4
const H_EXTENDS = 8
function alignToSeqres(seqres, observed) {
  const n = observed.length
  const m = seqres.length
  const steps = Array.from({ length: n + 1 }, () => new Uint8Array(m + 1))
  let above = new Float64Array(m + 1).fill(GAP_OPEN)
  above[0] = 0
  let row = new Float64Array(m + 1)
  // v is a gap in SEQRES, h one in what is observed
  const v = new Float64Array(m + 1).fill(-Infinity)
  for (let i = 1; i <= n; i++) {
    row[0] = GAP_OPEN
    let h = -Infinity
    for (let j = 1; j <= m; j++) {
      const vExtends = v[j] + GAP_EXTEND
      const hExtends = h + GAP_EXTEND
      v[j] = Math.max(above[j] + GAP_OPEN, vExtends)
      h = Math.max(row[j - 1] + GAP_OPEN, hExtends)
      const diagonal = above[j - 1] + (observed[i - 1] === seqres[j - 1] ? 5 : -3)
      row[j] = Math.max(diagonal, v[j], h)
      steps[i][j] =
        (row[j] === diagonal ? FROM_DIAGONAL : 0) |
        (row[j] === v[j] ? FROM_V : 0) |
        (v[j] === vExtends ? V_EXTENDS : 0) |
        (h === hExtends ? H_EXTENDS : 0)
    }
    ;[above, row] = [row, above]
  }
  const out = new Array(n).fill(-1)
  let i = n
  let j = m
  let state = 'S'
  while (i > 0 && j > 0) {
    const step = steps[i][j]
    if (state === 'S') {
      if (step & FROM_DIAGONAL) {
        out[--i] = j--
      } else {
        state = step & FROM_V ? 'V' : 'H'
      }
    } else if (state === 'V') {
      state = step & V_EXTENDS ? 'V' : 'S'
      i--
    } else {
      state = step & H_EXTENDS ? 'H' : 'S'
      j--
    }
  }
  return out
}

const ELEMENTS = new Set((
  'H D HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN FE CO NI CU ZN GA GE AS SE BR ' +
  'KR RB SR Y ZR NB MO TC RU RH PD AG CD IN SN SB TE I XE CS BA LA CE PR ND SM EU GD TB DY HO ER TM ' +
  'YB LU HF TA W RE OS IR PT AU HG TL PB BI TH U'
).split(' '))
// Two-letter elements no other atom's name starts with, as CA and CD do the
// names of carbons, HG a hydrogen's and NA a heme nitrogen's
const PLAIN_NAMES = new Set(['CL', 'BR', 'SE', 'FE', 'MG', 'ZN', 'MN', 'CU'])
// A PDB atom's element: its own columns', where they hold one, which an old
// file's serial number there is not. Else by its name, whose letters may start
// in any column: an ion's is its component's
function pdbElement(column, name, compId) {
  if (ELEMENTS.has(column)) {
    return column
  }
  const letters = name.replace(/^\d+/, '')
  const two = /^[A-Z]{2}/.exec(letters)?.[0]
  return two && (PLAIN_NAMES.has(two) || (compId === two && ELEMENTS.has(two))) ? two : (letters[0] ?? '')
}

function readPdb(text) {
  const atoms = []
  const seqres = new Map()
  const ranges = []
  let models = 0
  const altSeen = new Map()
  // every residue of each chain in the file's order, waters and ligands too,
  // as Mol* aligns them to SEQRES
  const observed = new Map()
  // how many atoms were read when each chain last had a TER record
  const lastTer = new Map()
  let prev = ''
  let prevComp = ''
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('SEQRES')) {
      const chain = line.slice(11, 12)
      const comps = line.slice(19).trim().split(/\s+/).filter(Boolean)
      seqres.set(chain, [...(seqres.get(chain) ?? []), ...comps])
      continue
    }
    // a chain id as the atoms give it, a blank one the space it is
    if (line.startsWith('HELIX ')) {
      const helixClass = line.slice(38, 40).trim()
      if (!helixClass || COILED.has(helixClass)) {
        ranges.push({ chain: line.slice(19, 20), start: Number(line.slice(21, 25)), end: Number(line.slice(33, 37)), ss: 'H' })
      }
      continue
    }
    if (line.startsWith('SHEET ')) {
      ranges.push({ chain: line.slice(21, 22), start: Number(line.slice(22, 26)), end: Number(line.slice(33, 37)), ss: 'E' })
      continue
    }
    if (line.startsWith('MODEL')) {
      models++
    }
    if (line.startsWith('ENDMDL') && models >= 1) {
      break
    }
    if (line.startsWith('TER') && atoms.length) {
      lastTer.set(atoms[atoms.length - 1].chain, atoms.length)
      continue
    }
    const record = line.slice(0, 6)
    if (record !== 'ATOM  ' && record !== 'HETATM') {
      continue
    }
    // four letters wide, as molecular dynamics programs write TIP3
    const compId = line.slice(17, 21).trim()
    // Mol* keeps a blank chain id as the space it is
    const chain = line.slice(21, 22)
    const authSeqId = Number(line.slice(22, 26))
    const insCode = line.slice(26, 27).trim()
    // Two components in turn under one number are one residue modelled both
    // ways, and the first is read. A ligand elsewhere in the file may share a
    // residue's number, and stays its own
    const number = `${chain}|${authSeqId}${insCode}`
    const starts = number !== prev
    if (starts) {
      prev = number
      prevComp = compId
    }
    const key = `${number}|${prevComp}`
    if (starts) {
      if (!observed.has(chain)) {
        observed.set(chain, [])
      }
      observed.get(chain).push({ key, compId })
    }
    if (WATER.has(compId) || compId !== prevComp) {
      continue
    }
    const alt = line.slice(16, 17).trim()
    if (alt) {
      const first = altSeen.get(key) ?? alt
      altSeen.set(key, first)
      if (alt !== first) {
        continue
      }
    }
    atoms.push({
      key,
      chain,
      labelAsym: chain,
      entity: null,
      labelSeqId: null,
      authSeqId,
      insCode,
      compId,
      hetatm: record === 'HETATM',
      atom: line.slice(12, 16).trim(),
      element: pdbElement(line.slice(76, 78).trim().toUpperCase(), line.slice(12, 16).trim().toUpperCase(), compId),
      x: Number(line.slice(30, 38)),
      y: Number(line.slice(38, 46)),
      z: Number(line.slice(46, 54)),
      b: Number(line.slice(60, 66)),
      polymer: false,
    })
  }
  if (!atoms.length) {
    throw new Error('the file has no ATOM or HETATM records')
  }
  const byRes = new Map()
  atoms.forEach((a, i) => {
    const r = byRes.get(a.key) ?? { ...a, names: new Set(), first: i }
    r.names.add(a.atom)
    byRes.set(a.key, r)
  })
  // A residue is the chain's own when SEQRES lists it or it has a backbone,
  // which a modified residue such as TPO in a HETATM record has, and an ion
  // or lipid in an ATOM record has not. A HETATM one after the TER that ends
  // its chain is a ligand, though it may be an amino acid
  const isPolymer = r => {
    const has = name => r.names.has(name)
    if (seqres.get(r.chain)?.includes(r.compId)) {
      return true
    }
    if (MONONUCLEOTIDES.has(r.compId)) {
      return false
    }
    return (has('N') && has('CA') && has('C')) ||
      (has('P') && has("C4'")) ||
      (!r.hetatm && (r.compId in THREE_TO_ONE || has("C4'") || (has('CA') && r.compId !== 'CA')))
  }
  const lastAtom = new Map()
  for (const r of byRes.values()) {
    r.polymer = isPolymer(r)
    if (r.polymer && !r.hetatm) {
      lastAtom.set(r.chain, r.first)
    }
  }
  for (const r of byRes.values()) {
    const ended = lastTer.get(r.chain)
    if (r.hetatm && r.first >= ended && ended > (lastAtom.get(r.chain) ?? -1)) {
      r.polymer = false
    }
  }
  for (const a of atoms) {
    a.polymer = byRes.get(a.key).polymer
  }
  const { residues, members } = collectResidues(atoms)
  // collectResidues() keeps the order residues first appear in
  const keys = [...byRes.keys()]
  const hasSs = markRanges(residues, ranges, i => residues.chain[i], i => residues.authSeqId[i])

  // label_seq_id as Mol* numbers a PDB file: against SEQRES where it has
  // one, linearly from 1 when any residue has an insertion code, else the
  // author number
  const linear = seqres.size > 0 || residues.insCode.some(c => c !== '')
  const chains = [...new Set(residues.chain.filter((c, i) => residues.polymer[i]))]
  const entities = chains.map((chain, k) => {
    const idx = residues.chain.flatMap((c, i) => (c === chain && residues.polymer[i] ? [i] : []))
    const full = seqres.get(chain)
    let seqIds
    let comps
    if (full?.length) {
      const all = observed.get(chain)
      const pos = alignToSeqres(full, all.map(r => r.compId))
      const posOf = new Map(all.map((r, n) => [r.key, pos[n]]))
      let last = 0
      idx.forEach(i => {
        const at = posOf.get(keys[i])
        last = at > 0 ? at : last + 1
        residues.labelSeqId[i] = last
      })
      comps = full
      seqIds = full.map((_, n) => n + 1)
    } else {
      idx.forEach((i, n) => {
        residues.labelSeqId[i] = linear ? n + 1 : residues.authSeqId[i]
      })
      comps = idx.map(i => residues.compId[i])
      seqIds = idx.map(i => residues.labelSeqId[i])
    }
    // one entity per chain, as Mol* makes a PDB file's entities
    const entityId = String(k + 1)
    idx.forEach(i => {
      residues.entity[i] = entityId
    })
    return {
      entityId,
      seq: comps.map(pdbOneLetter).join(''),
      seqIds,
      chains: [chain],
      nucleicAcid: mostlyNucleotides(residues, idx),
    }
  })
  const header = text.match(/^HEADER.{56}(\w{4})/m)
  return {
    format: 'pdb',
    models: text.match(/^MODEL /gm)?.length ?? 1,
    id: header?.[1] ?? '',
    title: '',
    plddt: false,
    hasSs,
    entities,
    residues,
    members,
  }
}

// An mmCIF file opens with its data block, past any comments
export function readStructure(text) {
  const body = text.replace(/^\ufeff/, '')
  return /^\s*(#[^\n]*\n\s*)*(data_|loop_|_)/i.test(body) ? readCif(body) : readPdb(body)
}

// Covalent radii, angstroms (Cordero 2008), of the elements ligands are made
// of, and one for any other, a metal's
const RADIUS = {
  B: 0.84, C: 0.76, N: 0.71, O: 0.66, F: 0.57, SI: 1.11, P: 1.07, S: 1.05,
  CL: 1.02, SE: 1.2, BR: 1.2, I: 1.39, MG: 1.41, CA: 1.76, MN: 1.39, FE: 1.32,
  CO: 1.26, NI: 1.24, CU: 1.32, ZN: 1.22,
}
const OTHER_RADIUS = 1.4
// Two atoms closer than their radii and this much more are bonded
const BOND_SLACK = 0.4
// and no farther apart than this, the side of the cells they are sought in
const LONGEST_BOND = 2.7

// The atoms of a file's residues and the bonds between them, for sticks:
// `residue` is the 0-based row of readStructure()'s table each atom is of, and
// a bond joins atoms `from` and `to`. Few files list their bonds, so they are
// read off the distances. Hydrogens are left out
export function readAtoms(text) {
  const { members } = readStructure(text)
  const out = { residue: [], atom: [], element: [], x: [], y: [], z: [] }
  members.forEach((atoms, i) => {
    for (const a of atoms) {
      const element = (missing(a.element) ? a.atom.replace(/\d/g, '')[0] ?? '' : a.element).toUpperCase()
      if (element !== 'H' && element !== 'D') {
        out.residue.push(i)
        out.atom.push(a.atom)
        out.element.push(element)
        out.x.push(a.x)
        out.y.push(a.y)
        out.z.push(a.z)
      }
    }
  })
  const cell = v => Math.floor(v / LONGEST_BOND)
  const cells = new Map()
  const from = []
  const to = []
  for (let i = 0; i < out.x.length; i++) {
    const [cx, cy, cz] = [cell(out.x[i]), cell(out.y[i]), cell(out.z[i])]
    const radius = RADIUS[out.element[i]] ?? OTHER_RADIUS
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        for (let dz = -1; dz <= 1; dz++) {
          for (const j of cells.get(`${cx + dx},${cy + dy},${cz + dz}`) ?? []) {
            const d = Math.hypot(out.x[i] - out.x[j], out.y[i] - out.y[j], out.z[i] - out.z[j])
            const reach = radius + (RADIUS[out.element[j]] ?? OTHER_RADIUS) + BOND_SLACK
            if (d > 0.4 && d < Math.min(reach, LONGEST_BOND)) {
              from.push(j)
              to.push(i)
            }
          }
        }
      }
    }
    const key = `${cx},${cy},${cz}`
    if (!cells.has(key)) {
      cells.set(key, [])
    }
    cells.get(key).push(i)
  }
  return { atoms: out, bonds: { from, to } }
}
