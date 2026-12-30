// ggprotein3d bundle: g2p_mapper 2.3.2, p2s_mapper 3.10.0. Built by tools/bundle.sh; do not edit.
(() => {
  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/mappings.js
  var transcriptAlignedSeq = (pa) => pa.alns[0].seq;
  var structureAlignedSeq = (pa) => pa.alns[1].seq;
  var alignmentLength = (pa) => transcriptAlignedSeq(pa).length;
  function pairwiseAlignmentProblem(pa) {
    const transcript = transcriptAlignedSeq(pa);
    const structure = structureAlignedSeq(pa);
    if (transcript.length === 0 || structure.length === 0) {
      return "The aligned sequences must not be empty";
    }
    if (transcript.length !== structure.length) {
      return `The two aligned sequences must be the same length (got ${transcript.length} and ${structure.length})`;
    }
    return void 0;
  }
  function structureSeqVsTranscriptSeqMap(pairwiseAlignment) {
    const problem = pairwiseAlignmentProblem(pairwiseAlignment);
    if (problem) {
      throw new Error(problem);
    }
    const structureSeq = structureAlignedSeq(pairwiseAlignment);
    const transcriptSeq = transcriptAlignedSeq(pairwiseAlignment);
    let j = 0;
    let k = 0;
    const structureSeqToTranscriptSeqPosition = {};
    const transcriptSeqToStructureSeqPosition = {};
    for (let i = 0; i < structureSeq.length; i++) {
      const inStructure = structureSeq[i] !== "-";
      const inTranscript = transcriptSeq[i] !== "-";
      if (inStructure && inTranscript) {
        structureSeqToTranscriptSeqPosition[j] = k;
        transcriptSeqToStructureSeqPosition[k] = j;
      }
      if (inStructure) {
        j++;
      }
      if (inTranscript) {
        k++;
      }
    }
    return {
      structureSeqToTranscriptSeqPosition,
      transcriptSeqToStructureSeqPosition
    };
  }
  function seqPositionToAlignmentMap(seq) {
    const map = {};
    for (let i = 0, j = 0; i < seq.length; i++) {
      if (seq[i] !== "-") {
        map[j] = i;
        j++;
      }
    }
    return map;
  }
  function structurePositionToAlignmentMap(pairwiseAlignment) {
    return seqPositionToAlignmentMap(structureAlignedSeq(pairwiseAlignment));
  }
  function transcriptPositionToAlignmentMap(pairwiseAlignment) {
    return seqPositionToAlignmentMap(transcriptAlignedSeq(pairwiseAlignment));
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/pairwiseAlignment.js
  var AMINO_ACIDS = ["A", "R", "N", "D", "C", "Q", "E", "G", "H", "I", "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V", "B", "Z", "X", "*"];
  var BLOSUM62_RAW = [
    //  A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   B   Z   X   *
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4],
    // A
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4],
    // R
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1, -4],
    // N
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    // D
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4],
    // C
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4],
    // Q
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    // E
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -4],
    // G
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4],
    // H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4],
    // I
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4],
    // L
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4],
    // K
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4],
    // M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4],
    // F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2, -4],
    // P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0, -4],
    // S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0, -4],
    // T
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2, -4],
    // W
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1, -4],
    // Y
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1, -4],
    // V
    [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1, -4],
    // B
    [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4],
    // Z
    [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1, -4],
    // X
    [-4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, 1]
    // *
  ];
  var UNKNOWN_PAIR_SCORE = -4;
  var N_AA = AMINO_ACIDS.length;
  var charCodeToRow = new Int8Array(128).fill(-1);
  for (let i = 0; i < N_AA; i++) {
    const aa = AMINO_ACIDS[i];
    charCodeToRow[aa.charCodeAt(0)] = i;
    charCodeToRow[aa.toLowerCase().charCodeAt(0)] = i;
  }
  var BLOSUM62 = new Int8Array(N_AA * N_AA);
  for (let i = 0; i < N_AA; i++) {
    for (let j = 0; j < N_AA; j++) {
      BLOSUM62[i * N_AA + j] = BLOSUM62_RAW[i][j];
    }
  }
  var rowOf = (c) => {
    const code = c.charCodeAt(0);
    return code < 128 ? charCodeToRow[code] : -1;
  };
  function getScore(a, b) {
    const i = rowOf(a);
    const j = rowOf(b);
    return i < 0 || j < 0 ? UNKNOWN_PAIR_SCORE : BLOSUM62[i * N_AA + j];
  }
  var GAP_OPEN = -10;
  var GAP_EXTEND = -0.5;
  var MAX_ALIGNMENT_CELLS = 4e7;
  function alignmentTooLarge(len1, len2) {
    return (len1 + 1) * (len2 + 1) > MAX_ALIGNMENT_CELLS;
  }
  function assertAlignable(len1, len2) {
    if (alignmentTooLarge(len1, len2)) {
      throw new Error(`Sequences too long to align (${len1} x ${len2} residues exceeds the ${MAX_ALIGNMENT_CELLS} cell limit)`);
    }
  }
  var FROM_M = 0;
  var FROM_IX = 1;
  var FROM_IY = 2;
  var FROM_NONE = 3;
  var M_SHIFT = 0;
  var IX_SHIFT = 2;
  var IY_SHIFT = 4;
  var readPointer = (trace, at, shift) => trace[at] >> shift & 3;
  function fillMatrices(seq1, seq2, gapOpen, gapExtend, local) {
    const m = seq1.length;
    const n = seq2.length;
    assertAlignable(m, n);
    const width = n + 1;
    const trace = new Uint8Array((m + 1) * width);
    let prevM = new Float32Array(width);
    let prevIx = new Float32Array(width).fill(-Infinity);
    let prevIy = new Float32Array(width).fill(-Infinity);
    let curM = new Float32Array(width);
    let curIx = new Float32Array(width);
    let curIy = new Float32Array(width);
    if (!local) {
      prevM.fill(-Infinity);
      prevM[0] = 0;
      for (let j = 1; j <= n; j++) {
        prevIy[j] = gapOpen + (j - 1) * gapExtend;
      }
    }
    let bestScore = local ? 0 : -Infinity;
    let bestI = 0;
    let bestJ = 0;
    let bestMatrix = FROM_M;
    const cols = new Int8Array(n);
    for (let j = 0; j < n; j++) {
      cols[j] = rowOf(seq2[j]);
    }
    for (let i = 1; i <= m; i++) {
      curM[0] = local ? 0 : -Infinity;
      curIx[0] = local ? -Infinity : gapOpen + (i - 1) * gapExtend;
      curIy[0] = -Infinity;
      const rowBase = i * width;
      const scoreRow = rowOf(seq1[i - 1]);
      const scoreBase = scoreRow * N_AA;
      for (let j = 1; j <= n; j++) {
        const col = cols[j - 1];
        const matchScore = scoreRow < 0 || col < 0 ? UNKNOWN_PAIR_SCORE : BLOSUM62[scoreBase + col];
        const dM = prevM[j - 1];
        const dIx = prevIx[j - 1];
        const dIy = prevIy[j - 1];
        const bestDiag = Math.max(dM, dIx, dIy);
        const diagFrom = bestDiag === dM ? FROM_M : bestDiag === dIx ? FROM_IX : FROM_IY;
        const mScore = bestDiag + matchScore;
        const restart = local && mScore <= 0;
        curM[j] = restart ? 0 : mScore;
        const openIx = prevM[j] + gapOpen;
        const extendIx = prevIx[j] + gapExtend;
        curIx[j] = Math.max(openIx, extendIx);
        const openIy = curM[j - 1] + gapOpen;
        const extendIy = curIy[j - 1] + gapExtend;
        curIy[j] = Math.max(openIy, extendIy);
        trace[rowBase + j] = (restart ? FROM_NONE : diagFrom) << M_SHIFT | (openIx >= extendIx ? FROM_M : FROM_IX) << IX_SHIFT | (openIy >= extendIy ? FROM_M : FROM_IY) << IY_SHIFT;
        if (local) {
          const cellMax = Math.max(curM[j], curIx[j], curIy[j]);
          if (cellMax > bestScore) {
            bestScore = cellMax;
            bestI = i;
            bestJ = j;
            bestMatrix = cellMax === curM[j] ? FROM_M : cellMax === curIx[j] ? FROM_IX : FROM_IY;
          }
        }
      }
      ;
      [prevM, curM] = [curM, prevM];
      [prevIx, curIx] = [curIx, prevIx];
      [prevIy, curIy] = [curIy, prevIy];
    }
    if (local) {
      return {
        trace,
        width,
        score: bestScore,
        startI: bestI,
        startJ: bestJ,
        startMatrix: bestMatrix
      };
    }
    const finalM = prevM[n];
    const finalIx = prevIx[n];
    const finalIy = prevIy[n];
    const score = Math.max(finalM, finalIx, finalIy);
    return {
      trace,
      width,
      score,
      startI: m,
      startJ: n,
      startMatrix: score === finalM ? FROM_M : score === finalIx ? FROM_IX : FROM_IY
    };
  }
  function traceback(seq1, seq2, filled) {
    const { trace, width, startI, startJ, score } = filled;
    const out1 = [];
    const out2 = [];
    for (let k = seq1.length; k > startI; k--) {
      out1.push(seq1[k - 1]);
      out2.push("-");
    }
    for (let k = seq2.length; k > startJ; k--) {
      out1.push("-");
      out2.push(seq2[k - 1]);
    }
    let i = startI;
    let j = startJ;
    let matrix = filled.startMatrix;
    while (i > 0 && j > 0) {
      const at = i * width + j;
      if (matrix === FROM_M) {
        const next = readPointer(trace, at, M_SHIFT);
        if (next === FROM_NONE) {
          break;
        }
        out1.push(seq1[i - 1]);
        out2.push(seq2[j - 1]);
        matrix = next;
        i--;
        j--;
      } else if (matrix === FROM_IX) {
        out1.push(seq1[i - 1]);
        out2.push("-");
        matrix = readPointer(trace, at, IX_SHIFT);
        i--;
      } else {
        out1.push("-");
        out2.push(seq2[j - 1]);
        matrix = readPointer(trace, at, IY_SHIFT);
        j--;
      }
    }
    while (i > 0) {
      out1.push(seq1[i - 1]);
      out2.push("-");
      i--;
    }
    while (j > 0) {
      out1.push("-");
      out2.push(seq2[j - 1]);
      j--;
    }
    return {
      alignedSeq1: out1.reverse().join(""),
      alignedSeq2: out2.reverse().join(""),
      score
    };
  }
  function needlemanWunsch(seq1, seq2, gapOpen = GAP_OPEN, gapExtend = GAP_EXTEND) {
    return traceback(seq1, seq2, fillMatrices(seq1, seq2, gapOpen, gapExtend, false));
  }
  function smithWaterman(seq1, seq2, gapOpen = GAP_OPEN, gapExtend = GAP_EXTEND) {
    return traceback(seq1, seq2, fillMatrices(seq1, seq2, gapOpen, gapExtend, true));
  }
  function buildConsensus(alignedSeq1, alignedSeq2) {
    const chars = [];
    for (let i = 0; i < alignedSeq1.length; i++) {
      const a = alignedSeq1[i];
      const b = alignedSeq2[i];
      if (a !== "-" && b !== "-" && a.toUpperCase() === b.toUpperCase()) {
        chars.push("|");
      } else if (a !== "-" && b !== "-" && getScore(a, b) > 0) {
        chars.push(":");
      } else {
        chars.push(" ");
      }
    }
    return chars.join("");
  }
  function containedAlignment(transcript, structure, algorithm) {
    const transcriptLonger = transcript.length >= structure.length;
    const [longer, shorter] = transcriptLonger ? [transcript, structure] : [structure, transcript];
    const at = shorter ? longer.indexOf(shorter) : -1;
    if (at === -1) {
      return void 0;
    }
    const after = longer.length - at - shorter.length;
    const padded = "-".repeat(at) + shorter + "-".repeat(after);
    const [row1, row2] = transcriptLonger ? [longer, padded] : [padded, longer];
    const endGap = (length) => length > 0 ? GAP_OPEN + (length - 1) * GAP_EXTEND : 0;
    return {
      alignment: {
        consensus: buildConsensus(row1, row2),
        alns: [
          { id: "a", seq: row1 },
          { id: "b", seq: row2 }
        ]
      },
      score: selfScore(shorter) + (algorithm === "smith_waterman" ? 0 : endGap(at) + endGap(after))
    };
  }
  function selfScore(seq) {
    let score = 0;
    for (const c of seq) {
      score += getScore(c, c);
    }
    return score;
  }
  function scoredAlignment(transcript, structure, algorithm) {
    const { alignedSeq1, alignedSeq2, score } = algorithm === "smith_waterman" ? smithWaterman(transcript, structure) : needlemanWunsch(transcript, structure);
    return {
      alignment: {
        consensus: buildConsensus(alignedSeq1, alignedSeq2),
        alns: [
          { id: "a", seq: alignedSeq1 },
          { id: "b", seq: alignedSeq2 }
        ]
      },
      score
    };
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/alignmentQuality.js
  var LOW_IDENTITY_OVER_SHORTER = 0.3;
  var SHORT_ALIGNMENT_RESIDUES = 20;
  var SHORT_ALIGNMENT_IDENTITY = 0.8;
  var MIN_IDENTICAL_RESIDUES = 5;
  function alignmentQuality(pa) {
    const t = transcriptAlignedSeq(pa);
    const s = structureAlignedSeq(pa);
    let aligned = 0;
    let identical = 0;
    let transcriptLength = 0;
    let structureLength = 0;
    let transcriptStart = 0;
    let transcriptEnd = 0;
    for (let i = 0; i < alignmentLength(pa); i++) {
      const a = t[i];
      const b = s[i];
      const ta = a !== "-";
      const sb = b !== "-";
      if (ta) {
        transcriptLength++;
      }
      if (sb) {
        structureLength++;
      }
      if (ta && sb) {
        aligned++;
        transcriptStart = transcriptStart || transcriptLength;
        transcriptEnd = transcriptLength;
        if (a.toUpperCase() === b.toUpperCase()) {
          identical++;
        }
      }
    }
    const shorter = Math.min(transcriptLength, structureLength);
    return {
      aligned,
      identical,
      transcriptLength,
      structureLength,
      identity: aligned ? identical / aligned : 0,
      identityOverShorter: shorter ? identical / shorter : 0,
      structureCoverage: structureLength ? aligned / structureLength : 0,
      transcriptStart,
      transcriptEnd
    };
  }
  function isLowSimilarity(q) {
    const floor = q.identical < SHORT_ALIGNMENT_RESIDUES ? SHORT_ALIGNMENT_IDENTITY : LOW_IDENTITY_OVER_SHORTER;
    return q.identical < MIN_IDENTICAL_RESIDUES || q.identityOverShorter < floor;
  }
  function describeAlignmentQuality(q) {
    if (q.aligned === 0) {
      return "no residues aligned";
    }
    return `${Math.round(q.identity * 100)}% identity over ${q.aligned} of ${q.structureLength} structure residues`;
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/stripStopCodon.js
  function stripStopCodon(seq) {
    return seq.replace(/\*+$/, "");
  }
  function sameProtein(a, b) {
    const protein = stripStopCodon(a);
    return protein.length > 0 && protein === stripStopCodon(b);
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/invertMap.js
  function invertMap(arg) {
    return Object.fromEntries(Object.entries(arg).map(([a, b]) => [b, +a]));
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/coordinates.js
  function makeCoordinateMapper(pairwiseAlignment) {
    const { structureSeqToTranscriptSeqPosition, transcriptSeqToStructureSeqPosition } = structureSeqVsTranscriptSeqMap(pairwiseAlignment);
    const s2aln = structurePositionToAlignmentMap(pairwiseAlignment);
    const t2aln = transcriptPositionToAlignmentMap(pairwiseAlignment);
    const aln2s = invertMap(s2aln);
    const aln2t = invertMap(t2aln);
    return {
      structureToTranscript: (p) => structureSeqToTranscriptSeqPosition[p],
      transcriptToStructure: (p) => transcriptSeqToStructureSeqPosition[p],
      structureToAlignment: (p) => s2aln[p],
      alignmentToStructure: (c) => aln2s[c],
      transcriptToAlignment: (p) => t2aln[p],
      alignmentToTranscript: (c) => aln2t[c],
      maps: {
        structureSeqToTranscriptSeqPosition,
        transcriptSeqToStructureSeqPosition,
        structurePositionToAlignmentMap: s2aln,
        transcriptPositionToAlignmentMap: t2aln,
        alignmentToStructurePosition: aln2s,
        alignmentToTranscriptPosition: aln2t
      }
    };
  }

  // node_modules/.pnpm/g2p_mapper@2.3.2/node_modules/g2p_mapper/esm/index.js
  function codingParts(feature, partialCodon = "counted") {
    const strand = feature.strand;
    const refName = feature.refName;
    if (strand !== -1 && strand !== 1) {
      throw new Error(`Invalid strand value: ${strand}. Expected 1 or -1.`);
    }
    const knownStrand = strand;
    if (!refName) {
      throw new Error("refName is required");
    }
    const uniqueCds = /* @__PURE__ */ new Map();
    for (const f of feature.subfeatures ?? []) {
      if (f.type === "CDS" && f.start < f.end) {
        const key = `${f.start}-${f.end}`;
        if (!uniqueCds.has(key)) {
          uniqueCds.set(key, f);
        }
      }
    }
    const cds = [...uniqueCds.values()].sort((a, b) => knownStrand * (a.start - b.start));
    const phase = cds[0]?.phase ?? 0;
    const lead = phase > 0 && partialCodon === "counted" ? phase - 3 : phase;
    return { cds, strand: knownStrand, refName, lead };
  }
  function genomeToTranscriptSeqMapping(feature, { partialCodon } = {}) {
    const { cds, strand, refName, lead } = codingParts(feature, partialCodon);
    const g2p = {};
    const p2g = {};
    const p2gCodon = {};
    let cdsPos = 0;
    let lastProteinPos = -1;
    for (const f of cds) {
      const length = f.end - f.start;
      for (let i = 0; i < length; i++) {
        const genomePos = strand === 1 ? f.start + i : f.end - 1 - i;
        const codingPos = cdsPos++ - lead;
        if (codingPos < 0) {
          continue;
        }
        const proteinPos = Math.floor(codingPos / 3);
        g2p[genomePos] = proteinPos;
        if (proteinPos !== lastProteinPos) {
          p2g[proteinPos] = genomePos;
          p2gCodon[proteinPos] = [genomePos];
          lastProteinPos = proteinPos;
        } else {
          p2gCodon[proteinPos].push(genomePos);
        }
      }
    }
    return { g2p, p2g, p2gCodon, refName, strand };
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/chooseMappedEntity.js
  var EXPLAINED_PSEUDOCOUNT = 5;
  function explainedFraction(matches, transcriptLength, entityLength) {
    return matches / (Math.min(transcriptLength, entityLength) + EXPLAINED_PSEUDOCOUNT);
  }
  function exactAlignment(protein) {
    return {
      alignment: {
        consensus: "|".repeat(protein.length),
        alns: [
          { id: "a", seq: protein },
          { id: "b", seq: protein }
        ]
      },
      matches: protein.length,
      explained: explainedFraction(protein.length, protein.length, protein.length),
      score: selfScore(protein)
    };
  }
  function alignTranscriptToEntity(transcript, entitySeq, algorithm) {
    const t = stripStopCodon(transcript);
    const s = stripStopCodon(entitySeq);
    if (sameProtein(t, s)) {
      return exactAlignment(t);
    }
    if (!t || !s) {
      return void 0;
    }
    const aligned = alignmentTooLarge(t.length, s.length) ? containedAlignment(t, s, algorithm) : scoredAlignment(t, s, algorithm);
    if (!aligned) {
      return void 0;
    }
    const { alignment, score } = aligned;
    const matches = alignmentQuality(alignment).identical;
    return {
      alignment,
      matches,
      explained: explainedFraction(matches, t.length, s.length),
      score
    };
  }
  function chooseMappedEntity(transcript, entities, algorithm) {
    const t = stripStopCodon(transcript);
    if (!t) {
      return void 0;
    }
    const candidates = entities.map((e) => typeof e === "string" ? { seq: stripStopCodon(e) } : { ...e, seq: stripStopCodon(e.seq) });
    const exactIndex = candidates.findIndex((c) => !c.nucleicAcid && sameProtein(t, c.seq));
    if (exactIndex !== -1) {
      return { index: exactIndex, ...exactAlignment(t) };
    }
    const bySeq = /* @__PURE__ */ new Map();
    let best;
    for (let index = 0; index < candidates.length; index++) {
      const { seq, nucleicAcid } = candidates[index];
      if (nucleicAcid) {
        continue;
      }
      if (!bySeq.has(seq)) {
        bySeq.set(seq, alignTranscriptToEntity(t, seq, algorithm));
      }
      const scored = bySeq.get(seq);
      if (scored && (!best || scored.explained > best.explained)) {
        best = { index, ...scored };
      }
    }
    return best;
  }

  // node_modules/.pnpm/p2s_mapper@3.10.0/node_modules/p2s_mapper/esm/alphaFoldModels.js
  function isPredictionEntry(value) {
    return typeof value === "object" && value !== null;
  }
  function parseAlphaFoldModels(json2) {
    return (Array.isArray(json2) ? json2 : []).flatMap((e) => isPredictionEntry(e) && typeof e.uniprotAccession === "string" && typeof e.cifUrl === "string" && typeof e.sequence === "string" ? [
      {
        accession: e.uniprotAccession,
        entity: typeof e.modelEntityId === "string" ? e.modelEntityId : void 0,
        url: e.cifUrl,
        confidenceUrl: typeof e.plddtDocUrl === "string" ? e.plddtDocUrl : void 0,
        meanPlddt: typeof e.globalMetricValue === "number" ? e.globalMetricValue : void 0,
        alphaMissenseUrl: typeof e.amAnnotationsUrl === "string" ? e.amAnnotationsUrl : void 0,
        sequence: e.sequence,
        start: typeof e.uniprotStart === "number" ? e.uniprotStart : void 0,
        end: typeof e.uniprotEnd === "number" ? e.uniprotEnd : void 0
      }
    ] : []);
  }
  function pickAlphaFoldModel(models, isoformSequences) {
    const translations = new Set(Object.values(isoformSequences ?? {}).map((v) => stripStopCodon(v.seq)));
    const canonicalFirst = [...models].sort((a, b) => Number(a.accession.includes("-")) - Number(b.accession.includes("-")) || b.sequence.length - a.sequence.length);
    return canonicalFirst.find((m) => translations.has(m.sequence)) ?? canonicalFirst[0];
  }

  // tools/structure.js
  var THREE_TO_ONE = {
    ALA: "A",
    ARG: "R",
    ASN: "N",
    ASP: "D",
    CYS: "C",
    GLN: "Q",
    GLU: "E",
    GLY: "G",
    HIS: "H",
    ILE: "I",
    LEU: "L",
    LYS: "K",
    MET: "M",
    PHE: "F",
    PRO: "P",
    SER: "S",
    THR: "T",
    TRP: "W",
    TYR: "Y",
    VAL: "V",
    SEC: "U",
    PYL: "O",
    MSE: "M",
    ASX: "B",
    GLX: "Z",
    // common modified residues, as their parents
    TPO: "T",
    SEP: "S",
    PTR: "Y",
    MLY: "K",
    M3L: "K",
    HYP: "P",
    CSO: "C",
    CME: "C",
    KCX: "K",
    LLP: "K",
    PCA: "E",
    CSD: "C",
    OCS: "C",
    DA: "A",
    DC: "C",
    DG: "G",
    DT: "T",
    DU: "U",
    DI: "I",
    A: "A",
    C: "C",
    G: "G",
    U: "U",
    T: "T",
    I: "I"
  };
  var NUCLEOTIDES = /* @__PURE__ */ new Set(["DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I"]);
  var WATER = /* @__PURE__ */ new Set([
    "HOH",
    "WAT",
    "DOD",
    "H2O",
    "D3O",
    "SOL",
    "TIP",
    "TIP3",
    "TIP4",
    "TP3",
    "SPC"
  ]);
  var MONONUCLEOTIDES = /* @__PURE__ */ new Set([
    "FMN",
    "NCN",
    "FNS",
    "FMA",
    "ATP",
    "ADP",
    "AMP",
    "GTP",
    "GDP",
    "GMP"
  ]);
  var STANDARD = /* @__PURE__ */ new Set([
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
    ...NUCLEOTIDES
  ]);
  function pdbOneLetter(comp) {
    return STANDARD.has(comp) ? oneLetter(comp) : "X";
  }
  function oneLetter(comp) {
    return THREE_TO_ONE[comp] ?? "X";
  }
  var missing = (v) => v === void 0 || v === "." || v === "?";
  function* cifTokens(text) {
    const lines = text.split(/\r?\n/);
    for (let i = 0; i < lines.length; i++) {
      const line = lines[i];
      if (line.startsWith(";")) {
        const parts = [line.slice(1)];
        while (++i < lines.length && !lines[i].startsWith(";")) {
          parts.push(lines[i]);
        }
        yield { value: parts.join("\n").trim(), quoted: true };
        continue;
      }
      let j = 0;
      const n = line.length;
      while (j < n) {
        const c = line[j];
        if (c === " " || c === "	") {
          j++;
        } else if (c === "#") {
          break;
        } else if (c === "'" || c === '"') {
          let k = j + 1;
          while (k < n && !(line[k] === c && (k + 1 === n || /\s/.test(line[k + 1])))) {
            k++;
          }
          yield { value: line.slice(j + 1, k), quoted: true };
          j = k + 1;
        } else {
          let k = j;
          while (k < n && line[k] !== " " && line[k] !== "	") {
            k++;
          }
          yield { value: line.slice(j, k), quoted: false };
          j = k;
        }
      }
    }
  }
  function parseCif(text) {
    const cats = {};
    const column = (name) => {
      var _a;
      const dot = name.indexOf(".");
      const cat = name.slice(1, dot);
      const field = name.slice(dot + 1);
      cats[cat] ?? (cats[cat] = {});
      (_a = cats[cat])[field] ?? (_a[field] = []);
      return cats[cat][field];
    };
    const tokens = cifTokens(text);
    let blocks = 0;
    let pending = tokens.next();
    const keyword = (t) => !t.quoted && (t.value.startsWith("_") || t.value === "loop_" || t.value.startsWith("data_"));
    while (!pending.done) {
      const t = pending.value;
      if (!t.quoted && t.value.startsWith("data_")) {
        if (++blocks > 1) {
          break;
        }
        pending = tokens.next();
      } else if (!t.quoted && t.value === "loop_") {
        const cols = [];
        pending = tokens.next();
        while (!pending.done && !pending.value.quoted && pending.value.value.startsWith("_")) {
          cols.push(column(pending.value.value));
          pending = tokens.next();
        }
        let k = 0;
        while (!pending.done && !keyword(pending.value)) {
          cols[k % cols.length].push(pending.value.value);
          k++;
          pending = tokens.next();
        }
      } else if (!t.quoted && t.value.startsWith("_")) {
        const col = column(t.value);
        pending = tokens.next();
        if (!pending.done) {
          col.push(pending.value.value);
          pending = tokens.next();
        }
      } else {
        pending = tokens.next();
      }
    }
    return cats;
  }
  function residueTable() {
    return {
      chain: [],
      labelAsym: [],
      entity: [],
      labelSeqId: [],
      authSeqId: [],
      insCode: [],
      compId: [],
      aa: [],
      x: [],
      y: [],
      z: [],
      gx: [],
      gy: [],
      gz: [],
      b: [],
      polymer: [],
      nucleotide: [],
      ss: []
    };
  }
  function isNucleotide(compId, hasAtom) {
    return NUCLEOTIDES.has(compId) || hasAtom("C4'") && !hasAtom("CA");
  }
  function mostlyNucleotides(residues, idx) {
    return idx.filter((i) => residues.nucleotide[i]).length > idx.length / 2;
  }
  function collectResidues(atoms) {
    const byKey = /* @__PURE__ */ new Map();
    for (const a of atoms) {
      let r = byKey.get(a.key);
      if (!r) {
        r = { ...a, atoms: [] };
        byKey.set(a.key, r);
      }
      r.atoms.push(a);
    }
    const out = residueTable();
    const members = [];
    for (const r of byKey.values()) {
      members.push(r.atoms);
      const named = (name) => r.atoms.find((a) => a.atom === name);
      const nucleic = r.polymer && isNucleotide(r.compId, (name) => named(name) !== void 0);
      const anchor = r.polymer ? named(nucleic ? "C4'" : "CA") : void 0;
      const pts = anchor ? [anchor] : r.atoms;
      const mean = (f) => pts.reduce((s, a) => s + a[f], 0) / pts.length;
      const trace = (nucleic ? named("O3'") ?? named("O3*") ?? named("P") : named("CA")) ?? r.atoms[0];
      const guide = r.polymer ? named(!nucleic ? "O" : named("N9") ? "N1" : "N3") : void 0;
      out.chain.push(r.chain);
      out.labelAsym.push(r.labelAsym);
      out.entity.push(r.entity);
      out.labelSeqId.push(r.labelSeqId);
      out.authSeqId.push(r.authSeqId);
      out.insCode.push(r.insCode);
      out.compId.push(r.compId);
      out.aa.push(oneLetter(r.compId));
      out.x.push(mean("x"));
      out.y.push(mean("y"));
      out.z.push(mean("z"));
      out.gx.push(guide ? guide.x : null);
      out.gy.push(guide ? guide.y : null);
      out.gz.push(guide ? guide.z : null);
      out.b.push(trace.b);
      out.polymer.push(r.polymer);
      out.nucleotide.push(nucleic);
      out.ss.push("C");
    }
    return { residues: out, members };
  }
  function markRanges(residues, ranges, chainOf, numberOf) {
    const byChain = /* @__PURE__ */ new Map();
    for (const r of ranges) {
      byChain.set(r.chain, [...byChain.get(r.chain) ?? [], r]);
    }
    residues.polymer.forEach((polymer, i) => {
      const n = numberOf(i);
      const hit = polymer && byChain.get(chainOf(i))?.find((r) => n >= r.start && n <= r.end);
      if (hit) {
        residues.ss[i] = hit.ss;
      }
    });
    return ranges.length > 0;
  }
  var COILED = /* @__PURE__ */ new Set(["1", "3", "5"]);
  function cifRanges(cats) {
    const ranges = [];
    const conf = cats.struct_conf?.beg_label_asym_id ? cats.struct_conf : void 0;
    conf?.conf_type_id?.forEach((type, i) => {
      const helixClass = conf.pdbx_PDB_helix_class?.[i];
      const ss = type.startsWith("STRN") ? "E" : type === "HELX_P" ? missing(helixClass) || COILED.has(helixClass) ? "H" : void 0 : /^HELX_RH_(AL|3T|PI)_P$/.test(type) ? "H" : void 0;
      if (ss) {
        ranges.push({
          chain: conf.beg_label_asym_id[i],
          start: Number(conf.beg_label_seq_id[i]),
          end: Number(conf.end_label_seq_id[i]),
          ss
        });
      }
    });
    const sheet = cats.struct_sheet_range;
    sheet?.beg_label_asym_id?.forEach((chain, i) => {
      ranges.push({
        chain,
        start: Number(sheet.beg_label_seq_id[i]),
        end: Number(sheet.end_label_seq_id[i]),
        ss: "E"
      });
    });
    return ranges;
  }
  function readCif(text) {
    const cats = parseCif(text);
    const site = cats.atom_site;
    if (!site?.Cartn_x) {
      throw new Error("the file has no atom_site coordinates");
    }
    const get = (f, i) => site[f]?.[i];
    const firstModel = get("pdbx_PDB_model_num", 0);
    const atoms = [];
    const altSeen = /* @__PURE__ */ new Map();
    for (let i = 0; i < site.Cartn_x.length; i++) {
      if (firstModel !== void 0 && get("pdbx_PDB_model_num", i) !== firstModel) {
        continue;
      }
      const compId = get("label_comp_id", i) ?? get("auth_comp_id", i);
      if (WATER.has(compId)) {
        continue;
      }
      const labelAsym = get("label_asym_id", i) ?? get("auth_asym_id", i);
      const seq = site.label_seq_id || get("group_PDB", i) === "HETATM" ? get("label_seq_id", i) : get("auth_seq_id", i);
      const polymer = !missing(seq);
      const authSeqId = Number(get("auth_seq_id", i) ?? seq);
      const insCode = missing(get("pdbx_PDB_ins_code", i)) ? "" : get("pdbx_PDB_ins_code", i);
      const key = polymer ? `${labelAsym}|${seq}` : `${labelAsym}|${authSeqId}${insCode}|${compId}`;
      const alt = get("label_alt_id", i);
      if (!missing(alt)) {
        const first = altSeen.get(key) ?? alt;
        altSeen.set(key, first);
        if (alt !== first) {
          continue;
        }
      }
      atoms.push({
        key,
        chain: missing(get("auth_asym_id", i)) ? labelAsym : get("auth_asym_id", i),
        labelAsym,
        // with no entities named, each chain is one
        entity: get("label_entity_id", i) ?? labelAsym,
        labelSeqId: polymer ? Number(seq) : null,
        authSeqId,
        insCode,
        compId,
        atom: get("label_atom_id", i) ?? get("auth_atom_id", i),
        element: get("type_symbol", i),
        x: Number(site.Cartn_x[i]),
        y: Number(site.Cartn_y[i]),
        z: Number(site.Cartn_z[i]),
        b: Number(get("B_iso_or_equiv", i) ?? NaN),
        polymer
      });
    }
    const { residues, members } = collectResidues(atoms);
    const hasSs = markRanges(residues, cifRanges(cats), (i) => residues.labelAsym[i], (i) => residues.labelSeqId[i]);
    const poly = cats.entity_poly ?? {};
    const polySeq = cats.entity_poly_seq ?? {};
    const ids = poly.entity_id ?? [...new Set(residues.entity.filter((e, i) => residues.polymer[i]))];
    const uniProt = uniProtReferences(cats);
    const entities = ids.map((entityId, k) => {
      const seqIds = [];
      const letters = [];
      const seen = /* @__PURE__ */ new Set();
      if (polySeq.entity_id) {
        polySeq.entity_id.forEach((e, i) => {
          const num = Number(polySeq.num[i]);
          if (e === entityId && !seen.has(num)) {
            seen.add(num);
            seqIds.push(num);
            letters.push(oneLetter(polySeq.mon_id[i]));
          }
        });
      } else {
        residues.entity.forEach((e, i) => {
          const num = residues.labelSeqId[i];
          if (e === entityId && residues.polymer[i] && !seen.has(num)) {
            seen.add(num);
            seqIds.push(num);
            letters.push(oneLetter(residues.compId[i]));
          }
        });
      }
      const canonical = poly.pdbx_seq_one_letter_code_can?.[k]?.replace(/\s/g, "");
      const seq = letters.map((c, i) => c === "X" && canonical?.length === letters.length ? canonical[i] : c).join("");
      const idx = residues.entity.flatMap((e, i) => e === entityId && residues.polymer[i] ? [i] : []);
      const letterOf = new Map(seqIds.map((id, i) => [id, seq[i]]));
      idx.forEach((i) => {
        if (residues.aa[i] === "X") {
          residues.aa[i] = letterOf.get(residues.labelSeqId[i]) ?? "X";
        }
      });
      const strands = poly.pdbx_strand_id?.[k];
      const chains = missing(strands) ? [...new Set(idx.map((i) => residues.chain[i]))] : strands.split(",").map((s) => s.trim());
      const type = poly.type?.[k];
      const ref = uniProt[entityId];
      return {
        entityId,
        seq,
        seqIds,
        chains,
        nucleicAcid: missing(type) ? mostlyNucleotides(residues, idx) : /nucleotide|peptide nucleic acid/i.test(type),
        ...ref && ref.end - ref.start + 1 === letters.length ? { uniProt: { accession: ref.accession, start: ref.start } } : {}
      };
    });
    const title = cats.struct?.title?.[0] ?? cats.entry?.id?.[0] ?? "";
    return {
      format: "mmcif",
      models: new Set(site.pdbx_PDB_model_num).size || 1,
      id: cats.entry?.id?.[0] ?? "",
      title: missing(title) ? "" : title,
      // a ModelCIF file states its B-factor column holds pLDDT
      plddt: Boolean(cats.ma_qa_metric_local || cats.ma_qa_metric_global),
      hasSs,
      entities,
      residues,
      members
    };
  }
  function uniProtReferences(cats) {
    const ref = cats.ma_target_ref_db_details;
    const out = {};
    if (!ref?.target_entity_id) {
      return out;
    }
    ref.target_entity_id.forEach((e, i) => {
      if (ref.db_name?.[i] === "UNP" || ref.db_name?.[i] === "UniProt") {
        out[e] = {
          accession: ref.db_accession[i],
          start: Number(ref.seq_db_align_begin?.[i]),
          end: Number(ref.seq_db_align_end?.[i])
        };
      }
    });
    return out;
  }
  var GAP_OPEN2 = -11;
  var GAP_EXTEND2 = -1;
  var FROM_DIAGONAL = 1;
  var FROM_V = 2;
  var V_EXTENDS = 4;
  var H_EXTENDS = 8;
  function alignToSeqres(seqres, observed) {
    const n = observed.length;
    const m = seqres.length;
    const steps = Array.from({ length: n + 1 }, () => new Uint8Array(m + 1));
    let above = new Float64Array(m + 1).fill(GAP_OPEN2);
    above[0] = 0;
    let row = new Float64Array(m + 1);
    const v = new Float64Array(m + 1).fill(-Infinity);
    for (let i2 = 1; i2 <= n; i2++) {
      row[0] = GAP_OPEN2;
      let h = -Infinity;
      for (let j2 = 1; j2 <= m; j2++) {
        const vExtends = v[j2] + GAP_EXTEND2;
        const hExtends = h + GAP_EXTEND2;
        v[j2] = Math.max(above[j2] + GAP_OPEN2, vExtends);
        h = Math.max(row[j2 - 1] + GAP_OPEN2, hExtends);
        const diagonal = above[j2 - 1] + (observed[i2 - 1] === seqres[j2 - 1] ? 5 : -3);
        row[j2] = Math.max(diagonal, v[j2], h);
        steps[i2][j2] = (row[j2] === diagonal ? FROM_DIAGONAL : 0) | (row[j2] === v[j2] ? FROM_V : 0) | (v[j2] === vExtends ? V_EXTENDS : 0) | (h === hExtends ? H_EXTENDS : 0);
      }
      ;
      [above, row] = [row, above];
    }
    const out = new Array(n).fill(-1);
    let i = n;
    let j = m;
    let state = "S";
    while (i > 0 && j > 0) {
      const step = steps[i][j];
      if (state === "S") {
        if (step & FROM_DIAGONAL) {
          out[--i] = j--;
        } else {
          state = step & FROM_V ? "V" : "H";
        }
      } else if (state === "V") {
        state = step & V_EXTENDS ? "V" : "S";
        i--;
      } else {
        state = step & H_EXTENDS ? "H" : "S";
        j--;
      }
    }
    return out;
  }
  var ELEMENTS = new Set("H D HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN FE CO NI CU ZN GA GE AS SE BR KR RB SR Y ZR NB MO TC RU RH PD AG CD IN SN SB TE I XE CS BA LA CE PR ND SM EU GD TB DY HO ER TM YB LU HF TA W RE OS IR PT AU HG TL PB BI TH U".split(" "));
  var PLAIN_NAMES = /* @__PURE__ */ new Set(["CL", "BR", "SE", "FE", "MG", "ZN", "MN", "CU"]);
  function pdbElement(column, name, compId) {
    if (ELEMENTS.has(column)) {
      return column;
    }
    const letters = name.replace(/^\d+/, "");
    const two = /^[A-Z]{2}/.exec(letters)?.[0];
    return two && (PLAIN_NAMES.has(two) || compId === two && ELEMENTS.has(two)) ? two : letters[0] ?? "";
  }
  function readPdb(text) {
    const atoms = [];
    const seqres = /* @__PURE__ */ new Map();
    const ranges = [];
    let models = 0;
    const altSeen = /* @__PURE__ */ new Map();
    const observed = /* @__PURE__ */ new Map();
    const lastTer = /* @__PURE__ */ new Map();
    let prev = "";
    let prevComp = "";
    for (const line of text.split(/\r?\n/)) {
      if (line.startsWith("SEQRES")) {
        const chain2 = line.slice(11, 12);
        const comps = line.slice(19).trim().split(/\s+/).filter(Boolean);
        seqres.set(chain2, [...seqres.get(chain2) ?? [], ...comps]);
        continue;
      }
      if (line.startsWith("HELIX ")) {
        const helixClass = line.slice(38, 40).trim();
        if (!helixClass || COILED.has(helixClass)) {
          ranges.push({ chain: line.slice(19, 20), start: Number(line.slice(21, 25)), end: Number(line.slice(33, 37)), ss: "H" });
        }
        continue;
      }
      if (line.startsWith("SHEET ")) {
        ranges.push({ chain: line.slice(21, 22), start: Number(line.slice(22, 26)), end: Number(line.slice(33, 37)), ss: "E" });
        continue;
      }
      if (line.startsWith("MODEL")) {
        models++;
      }
      if (line.startsWith("ENDMDL") && models >= 1) {
        break;
      }
      if (line.startsWith("TER") && atoms.length) {
        lastTer.set(atoms[atoms.length - 1].chain, atoms.length);
        continue;
      }
      const record = line.slice(0, 6);
      if (record !== "ATOM  " && record !== "HETATM") {
        continue;
      }
      const compId = line.slice(17, 21).trim();
      const chain = line.slice(21, 22);
      const authSeqId = Number(line.slice(22, 26));
      const insCode = line.slice(26, 27).trim();
      const number = `${chain}|${authSeqId}${insCode}`;
      const starts = number !== prev;
      if (starts) {
        prev = number;
        prevComp = compId;
      }
      const key = `${number}|${prevComp}`;
      if (starts) {
        if (!observed.has(chain)) {
          observed.set(chain, []);
        }
        observed.get(chain).push({ key, compId });
      }
      if (WATER.has(compId) || compId !== prevComp) {
        continue;
      }
      const alt = line.slice(16, 17).trim();
      if (alt) {
        const first = altSeen.get(key) ?? alt;
        altSeen.set(key, first);
        if (alt !== first) {
          continue;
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
        hetatm: record === "HETATM",
        atom: line.slice(12, 16).trim(),
        element: pdbElement(line.slice(76, 78).trim().toUpperCase(), line.slice(12, 16).trim().toUpperCase(), compId),
        x: Number(line.slice(30, 38)),
        y: Number(line.slice(38, 46)),
        z: Number(line.slice(46, 54)),
        b: Number(line.slice(60, 66)),
        polymer: false
      });
    }
    if (!atoms.length) {
      throw new Error("the file has no ATOM or HETATM records");
    }
    const byRes = /* @__PURE__ */ new Map();
    atoms.forEach((a, i) => {
      const r = byRes.get(a.key) ?? { ...a, names: /* @__PURE__ */ new Set(), first: i };
      r.names.add(a.atom);
      byRes.set(a.key, r);
    });
    const isPolymer = (r) => {
      const has = (name) => r.names.has(name);
      if (seqres.get(r.chain)?.includes(r.compId)) {
        return true;
      }
      if (MONONUCLEOTIDES.has(r.compId)) {
        return false;
      }
      return has("N") && has("CA") && has("C") || has("P") && has("C4'") || !r.hetatm && (r.compId in THREE_TO_ONE || has("C4'") || has("CA") && r.compId !== "CA");
    };
    const lastAtom = /* @__PURE__ */ new Map();
    for (const r of byRes.values()) {
      r.polymer = isPolymer(r);
      if (r.polymer && !r.hetatm) {
        lastAtom.set(r.chain, r.first);
      }
    }
    for (const r of byRes.values()) {
      const ended = lastTer.get(r.chain);
      if (r.hetatm && r.first >= ended && ended > (lastAtom.get(r.chain) ?? -1)) {
        r.polymer = false;
      }
    }
    for (const a of atoms) {
      a.polymer = byRes.get(a.key).polymer;
    }
    const { residues, members } = collectResidues(atoms);
    const keys = [...byRes.keys()];
    const hasSs = markRanges(residues, ranges, (i) => residues.chain[i], (i) => residues.authSeqId[i]);
    const linear = seqres.size > 0 || residues.insCode.some((c) => c !== "");
    const chains = [...new Set(residues.chain.filter((c, i) => residues.polymer[i]))];
    const entities = chains.map((chain, k) => {
      const idx = residues.chain.flatMap((c, i) => c === chain && residues.polymer[i] ? [i] : []);
      const full = seqres.get(chain);
      let seqIds;
      let comps;
      if (full?.length) {
        const all = observed.get(chain);
        const pos = alignToSeqres(full, all.map((r) => r.compId));
        const posOf = new Map(all.map((r, n) => [r.key, pos[n]]));
        let last = 0;
        idx.forEach((i) => {
          const at = posOf.get(keys[i]);
          last = at > 0 ? at : last + 1;
          residues.labelSeqId[i] = last;
        });
        comps = full;
        seqIds = full.map((_, n) => n + 1);
      } else {
        idx.forEach((i, n) => {
          residues.labelSeqId[i] = linear ? n + 1 : residues.authSeqId[i];
        });
        comps = idx.map((i) => residues.compId[i]);
        seqIds = idx.map((i) => residues.labelSeqId[i]);
      }
      const entityId = String(k + 1);
      idx.forEach((i) => {
        residues.entity[i] = entityId;
      });
      return {
        entityId,
        seq: comps.map(pdbOneLetter).join(""),
        seqIds,
        chains: [chain],
        nucleicAcid: mostlyNucleotides(residues, idx)
      };
    });
    const header = text.match(/^HEADER.{56}(\w{4})/m);
    return {
      format: "pdb",
      models: text.match(/^MODEL /gm)?.length ?? 1,
      id: header?.[1] ?? "",
      title: "",
      plddt: false,
      hasSs,
      entities,
      residues,
      members
    };
  }
  function readStructure(text) {
    const body = text.replace(/^\ufeff/, "");
    return /^\s*(#[^\n]*\n\s*)*(data_|loop_|_)/i.test(body) ? readCif(body) : readPdb(body);
  }
  var RADIUS = {
    B: 0.84,
    C: 0.76,
    N: 0.71,
    O: 0.66,
    F: 0.57,
    SI: 1.11,
    P: 1.07,
    S: 1.05,
    CL: 1.02,
    SE: 1.2,
    BR: 1.2,
    I: 1.39,
    MG: 1.41,
    CA: 1.76,
    MN: 1.39,
    FE: 1.32,
    CO: 1.26,
    NI: 1.24,
    CU: 1.32,
    ZN: 1.22
  };
  var OTHER_RADIUS = 1.4;
  var BOND_SLACK = 0.4;
  var LONGEST_BOND = 2.7;
  function readAtoms(text) {
    const { members } = readStructure(text);
    const out = { residue: [], atom: [], element: [], x: [], y: [], z: [] };
    members.forEach((atoms, i) => {
      for (const a of atoms) {
        const element = (missing(a.element) ? a.atom.replace(/\d/g, "")[0] ?? "" : a.element).toUpperCase();
        if (element !== "H" && element !== "D") {
          out.residue.push(i);
          out.atom.push(a.atom);
          out.element.push(element);
          out.x.push(a.x);
          out.y.push(a.y);
          out.z.push(a.z);
        }
      }
    });
    const cell = (v) => Math.floor(v / LONGEST_BOND);
    const cells = /* @__PURE__ */ new Map();
    const from = [];
    const to = [];
    for (let i = 0; i < out.x.length; i++) {
      const [cx, cy, cz] = [cell(out.x[i]), cell(out.y[i]), cell(out.z[i])];
      const radius = RADIUS[out.element[i]] ?? OTHER_RADIUS;
      for (let dx = -1; dx <= 1; dx++) {
        for (let dy = -1; dy <= 1; dy++) {
          for (let dz = -1; dz <= 1; dz++) {
            for (const j of cells.get(`${cx + dx},${cy + dy},${cz + dz}`) ?? []) {
              const d = Math.hypot(out.x[i] - out.x[j], out.y[i] - out.y[j], out.z[i] - out.z[j]);
              const reach = radius + (RADIUS[out.element[j]] ?? OTHER_RADIUS) + BOND_SLACK;
              if (d > 0.4 && d < Math.min(reach, LONGEST_BOND)) {
                from.push(j);
                to.push(i);
              }
            }
          }
        }
      }
      const key = `${cx},${cy},${cz}`;
      if (!cells.has(key)) {
        cells.set(key, []);
      }
      cells.get(key).push(i);
    }
    return { atoms: out, bonds: { from, to } };
  }

  // tools/bridge.js
  function json(fn) {
    return (...args) => JSON.stringify(fn(...args.map((a) => JSON.parse(a))));
  }
  function described(selection, index) {
    if (!selection) {
      return null;
    }
    const { alignment } = selection;
    const quality = alignmentQuality(alignment);
    const { maps } = makeCoordinateMapper(alignment);
    const transcript = [];
    const structure = [];
    for (const [t, s] of Object.entries(maps.transcriptSeqToStructureSeqPosition)) {
      transcript.push(Number(t));
      structure.push(s);
    }
    return {
      index,
      quality,
      description: describeAlignmentQuality(quality),
      lowSimilarity: isLowSimilarity(quality),
      transcriptAligned: transcriptAlignedSeq(alignment),
      structureAligned: structureAlignedSeq(alignment),
      pairs: { transcript, structure }
    };
  }
  globalThis.ggprotein3d = {
    readStructure: json(({ text }) => {
      const { members, ...structure } = readStructure(text);
      return structure;
    }),
    // every atom, and the bonds between them, which only sticks need
    readAtoms: json(({ text }) => readAtoms(text)),
    // the polymer entity of a structure the protein is, by p2s_mapper's rules
    chooseEntity: json(({ protein, entities, algorithm }) => {
      const picked = chooseMappedEntity(protein, entities, algorithm);
      return picked ? described(picked, picked.index) : null;
    }),
    // a chain the caller chose, aligned without the choice
    alignEntity: json(
      ({ protein, seq, algorithm }) => described(alignTranscriptToEntity(protein, seq, algorithm), 0)
    ),
    // the file of the model to open of those AlphaFold DB's prediction API lists
    alphaFoldUrl: json(
      ({ listing }) => pickAlphaFoldModel(parseAlphaFoldModels(JSON.parse(listing)))?.url ?? null
    ),
    // each codon of a transcript, by protein position, in transcription order
    codons: json(({ feature, partialCodon }) => {
      const { p2gCodon } = genomeToTranscriptSeqMapping(
        feature,
        { partialCodon }
      );
      const protein = [];
      const base = [];
      const genome = [];
      for (const [p, positions] of Object.entries(p2gCodon)) {
        const offset = Number(p) === 0 ? 3 - positions.length : 0;
        positions.forEach((g, i) => {
          protein.push(Number(p));
          base.push(i + offset);
          genome.push(g);
        });
      }
      return { protein, base, genome };
    })
  };
})();
