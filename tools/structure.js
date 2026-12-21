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
const PURINES = new Set(['DA', 'DG', 'DI', 'A', 'G', 'I'])
const WATER = new Set(['HOH', 'WAT', 'DOD', 'H2O'])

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
    insCode: [], compId: [], x: [], y: [], z: [], gx: [], gy: [], gz: [], b: [],
    polymer: [], ss: [],
  }
}

// Groups atoms into residues, one point each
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
  for (const r of byKey.values()) {
    const nucleic = NUCLEOTIDES.has(r.compId)
    const anchor = r.polymer
      ? r.atoms.find(a => a.atom === (nucleic ? "C4'" : 'CA'))
      : undefined
    const pts = anchor ? [anchor] : r.atoms
    const mean = f => pts.reduce((s, a) => s + a[f], 0) / pts.length
    const ca = r.atoms.find(a => a.atom === 'CA') ?? r.atoms[0]
    const guideName = !r.polymer ? undefined
      : !nucleic ? 'O'
      : PURINES.has(r.compId) ? 'N1' : 'N3'
    const guide = guideName && r.atoms.find(a => a.atom === guideName)
    out.chain.push(r.chain)
    out.labelAsym.push(r.labelAsym)
    out.entity.push(r.entity)
    out.labelSeqId.push(r.labelSeqId)
    out.authSeqId.push(r.authSeqId)
    out.insCode.push(r.insCode)
    out.compId.push(r.compId)
    out.x.push(mean('x'))
    out.y.push(mean('y'))
    out.z.push(mean('z'))
    out.gx.push(guide ? guide.x : null)
    out.gy.push(guide ? guide.y : null)
    out.gz.push(guide ? guide.z : null)
    out.b.push(ca.b)
    out.polymer.push(r.polymer)
    out.ss.push('C')
  }
  return out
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
  const conf = cats.struct_conf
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
    const labelAsym = get('label_asym_id', i)
    const seq = get('label_seq_id', i)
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
      entity: get('label_entity_id', i),
      labelSeqId: polymer ? Number(seq) : null,
      authSeqId,
      insCode,
      compId,
      atom: get('label_atom_id', i) ?? get('auth_atom_id', i),
      x: Number(site.Cartn_x[i]),
      y: Number(site.Cartn_y[i]),
      z: Number(site.Cartn_z[i]),
      b: Number(get('B_iso_or_equiv', i) ?? NaN),
      polymer,
    })
  }
  const residues = collectResidues(atoms)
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
    const strands = poly.pdbx_strand_id?.[k]
    const chains = strands
      ? strands.split(',').map(s => s.trim())
      : [...new Set(residues.chain.filter((c, i) => residues.entity[i] === entityId))]
    const type = poly.type?.[k] ?? ''
    const ref = uniProt[entityId]
    return {
      entityId,
      seq: letters.join(''),
      seqIds,
      chains,
      nucleicAcid: type
        ? /nucleotide/i.test(type)
        : residues.compId.some((c, i) => residues.entity[i] === entityId && NUCLEOTIDES.has(c)),
      ...(ref && ref.end - ref.start + 1 === letters.length
        ? { uniProt: { accession: ref.accession, start: ref.start } }
        : {}),
    }
  })
  const title = cats.struct?.title?.[0] ?? cats.entry?.id?.[0] ?? ''
  return {
    format: 'mmcif',
    id: cats.entry?.id?.[0] ?? '',
    title: missing(title) ? '' : title,
    // a ModelCIF file states its B-factor column holds pLDDT
    plddt: Boolean(cats.ma_qa_metric_local || cats.ma_qa_metric_global),
    hasSs,
    entities,
    residues,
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

// The 1-based SEQRES position of each observed residue, by a global
// alignment of component ids as Mol* aligns them (identity scoring), -1 for
// one the alignment leaves out
function alignToSeqres(seqres, observed) {
  const n = observed.length
  const m = seqres.length
  const score = Array.from({ length: n + 1 }, () => new Int32Array(m + 1))
  for (let i = 1; i <= n; i++) score[i][0] = -i
  // gaps at either end of the SEQRES side are free: a model rarely starts at
  // the construct's first residue
  for (let i = 1; i <= n; i++) {
    for (let j = 1; j <= m; j++) {
      const match = score[i - 1][j - 1] + (observed[i - 1] === seqres[j - 1] ? 2 : -1)
      score[i][j] = Math.max(match, score[i - 1][j] - 2, score[i][j - 1] - (i === n ? 0 : 1))
    }
  }
  const out = new Array(n).fill(-1)
  let i = n
  let j = 0
  for (let k = 1; k <= m; k++) if (score[n][k] > score[n][j]) j = k
  while (i > 0 && j > 0) {
    const match = score[i - 1][j - 1] + (observed[i - 1] === seqres[j - 1] ? 2 : -1)
    if (score[i][j] === match) {
      out[--i] = j--
    } else if (score[i][j] === score[i - 1][j] - 2) {
      i--
    } else {
      j--
    }
  }
  return out
}

function readPdb(text) {
  const atoms = []
  const seqres = new Map()
  const ranges = []
  let models = 0
  const altSeen = new Map()
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith('SEQRES')) {
      const chain = line.slice(11, 12).trim()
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
    const record = line.slice(0, 6)
    if (record !== 'ATOM  ' && record !== 'HETATM') {
      continue
    }
    const compId = line.slice(17, 20).trim()
    if (WATER.has(compId)) {
      continue
    }
    // Mol* keeps a blank chain id as the space it is
    const chain = line.slice(21, 22)
    const authSeqId = Number(line.slice(22, 26))
    const insCode = line.slice(26, 27).trim()
    const key = `${chain}|${authSeqId}${insCode}|${compId}`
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
  // A residue is polymer when it is an ATOM record, or a HETATM one with a
  // backbone (a modified residue such as TPO or MSE), or one SEQRES lists
  const byRes = new Map()
  for (const a of atoms) {
    const r = byRes.get(a.key) ?? { hetatm: a.hetatm, names: new Set(), chain: a.chain, compId: a.compId }
    r.names.add(a.atom)
    byRes.set(a.key, r)
  }
  for (const a of atoms) {
    const r = byRes.get(a.key)
    a.polymer = !r.hetatm ||
      (r.names.has('N') && r.names.has('CA') && r.names.has('C')) ||
      (r.names.has('P') && r.names.has("C4'")) ||
      (seqres.get(r.chain)?.includes(r.compId) ?? false)
  }
  const residues = collectResidues(atoms)
  const hasSs = markRanges(residues, ranges, i => residues.chain[i], i => residues.authSeqId[i])

  // label_seq_id as Mol* numbers a PDB file: against SEQRES where it has
  // one, linearly from 1 when any residue has an insertion code, else the
  // author number
  const linear = seqres.size > 0 || residues.insCode.some(c => c !== '')
  const chains = [...new Set(residues.chain.filter((c, i) => residues.polymer[i]))]
  const entities = chains.map((chain, k) => {
    const idx = residues.chain.flatMap((c, i) => (c === chain && residues.polymer[i] ? [i] : []))
    const observed = idx.map(i => residues.compId[i])
    const full = seqres.get(chain)
    let seqIds
    let comps
    if (full?.length) {
      const pos = alignToSeqres(full, observed)
      let last = 0
      idx.forEach((i, n) => {
        last = pos[n] > 0 ? pos[n] : last + 1
        residues.labelSeqId[i] = last
      })
      comps = full
      seqIds = full.map((_, n) => n + 1)
    } else {
      idx.forEach((i, n) => {
        residues.labelSeqId[i] = linear ? n + 1 : residues.authSeqId[i]
      })
      comps = observed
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
      nucleicAcid: comps.every(c => NUCLEOTIDES.has(c)),
    }
  })
  const header = text.match(/^HEADER.{56}(\w{4})/m)
  return {
    format: 'pdb',
    id: header?.[1] ?? '',
    title: '',
    plddt: false,
    hasSs,
    entities,
    residues,
  }
}

export function readStructure(text) {
  return /^(data_|#|loop_|_)/m.test(text.trimStart().slice(0, 200)) &&
    !/^(ATOM  |HETATM|HEADER)/m.test(text.slice(0, 2000))
    ? readCif(text)
    : readPdb(text)
}
