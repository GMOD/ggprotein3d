// The functions R calls: plain JSON in, plain JSON out, every table columnar
// so jsonlite reads it straight into a data frame. Positions here are 0-based,
// as g2p_mapper and p2s_mapper number them; R adds 1 on the way out.
import {
  alignTranscriptToEntity,
  alignmentQuality,
  chooseMappedEntity,
  describeAlignmentQuality,
  isLowSimilarity,
  makeCoordinateMapper,
  parseAlphaFoldModels,
  pickAlphaFoldModel,
  structureAlignedSeq,
  transcriptAlignedSeq,
} from 'p2s_mapper'
import { genomeToTranscriptSeqMapping } from 'g2p_mapper'

import { readAtoms, readStructure } from './structure.js'

function json(fn) {
  return (...args) => JSON.stringify(fn(...args.map(a => JSON.parse(a))))
}

function described(selection, index) {
  if (!selection) {
    return null
  }
  const { alignment } = selection
  const quality = alignmentQuality(alignment)
  const { maps } = makeCoordinateMapper(alignment)
  const transcript = []
  const structure = []
  for (const [t, s] of Object.entries(maps.transcriptSeqToStructureSeqPosition)) {
    transcript.push(Number(t))
    structure.push(s)
  }
  return {
    index,
    quality,
    description: describeAlignmentQuality(quality),
    lowSimilarity: isLowSimilarity(quality),
    transcriptAligned: transcriptAlignedSeq(alignment),
    structureAligned: structureAlignedSeq(alignment),
    pairs: { transcript, structure },
  }
}

globalThis.ggprotein3d = {
  readStructure: json(({ text }) => {
    const { members, ...structure } = readStructure(text)
    return structure
  }),

  // every atom, and the bonds between them, which only sticks need
  readAtoms: json(({ text }) => readAtoms(text)),

  // the polymer entity of a structure the protein is, by p2s_mapper's rules
  chooseEntity: json(({ protein, entities, algorithm }) => {
    const picked = chooseMappedEntity(protein, entities, algorithm)
    return picked ? described(picked, picked.index) : null
  }),

  // a chain the caller chose, aligned without the choice
  alignEntity: json(({ protein, seq, algorithm }) =>
    described(alignTranscriptToEntity(protein, seq, algorithm), 0),
  ),

  // the file of the model to open of those AlphaFold DB's prediction API lists
  alphaFoldUrl: json(({ listing }) =>
    pickAlphaFoldModel(parseAlphaFoldModels(JSON.parse(listing)))?.url ?? null,
  ),

  // each codon of a transcript, by protein position, in transcription order
  codons: json(({ feature, partialCodon }) => {
    const { p2gCodon } = genomeToTranscriptSeqMapping(
      feature,
      { partialCodon },
    )
    const protein = []
    const base = []
    const genome = []
    for (const [p, positions] of Object.entries(p2gCodon)) {
      // a counted partial first codon holds the codon's last bases
      const offset = Number(p) === 0 ? 3 - positions.length : 0
      positions.forEach((g, i) => {
        protein.push(Number(p))
        base.push(i + offset)
        genome.push(g)
      })
    }
    return { protein, base, genome }
  }),
}
