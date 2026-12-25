// Sequence motif counting, in the browser.
// Mirrors the Week 2 MotifsL.sh workflow: a list of motifs and a FASTA file in,
// per-record counts and positions out. Supports IUPAC ambiguity codes in motifs.

const IUPAC = {
  A: 'A', C: 'C', G: 'G', T: 'T', U: 'T',
  R: '[AG]', Y: '[CT]', S: '[GC]', W: '[AT]', K: '[GT]', M: '[AC]',
  B: '[CGT]', D: '[AGT]', H: '[ACT]', V: '[ACG]', N: '[ACGT]',
}

const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C', N: 'N', R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K', B: 'V', V: 'B', D: 'H', H: 'D' }

export function parseFasta(text) {
  const records = []
  let current = null
  for (const rawLine of String(text).split(/\r?\n/)) {
    const line = rawLine.trim()
    if (!line) continue
    if (line.startsWith('>')) {
      current = { id: line.slice(1).split(/\s+/)[0] || `record_${records.length + 1}`, description: line.slice(1), sequence: '' }
      records.push(current)
    } else {
      if (!current) {
        current = { id: 'record_1', description: 'record_1', sequence: '' }
        records.push(current)
      }
      current.sequence += line.replace(/[\s\d]/g, '').toUpperCase()
    }
  }
  return records.filter((r) => r.sequence.length > 0)
}

export function parseMotifs(text) {
  const seen = new Set()
  const out = []
  for (const token of String(text).split(/[\s,;]+/)) {
    const m = token.trim().toUpperCase().replace(/U/g, 'T')
    if (!m) continue
    if (!/^[ACGTRYSWKMBDHVN]+$/.test(m)) throw new Error(`"${token}" is not a valid motif. Use A, C, G, T or IUPAC codes (R, Y, S, W, K, M, B, D, H, V, N).`)
    if (!seen.has(m)) { seen.add(m); out.push(m) }
  }
  if (out.length === 0) throw new Error('Enter at least one motif.')
  return out
}

export function reverseComplement(motif) {
  return motif.split('').reverse().map((c) => COMPLEMENT[c] ?? c).join('')
}

export function motifToRegex(motif) {
  return new RegExp(`(?=(${motif.split('').map((c) => IUPAC[c] ?? c).join('')}))`, 'g')
}

// Overlapping matches with 1-based positions.
export function findMotif(sequence, motif) {
  const re = motifToRegex(motif)
  const positions = []
  let m
  while ((m = re.exec(sequence)) !== null) {
    positions.push(m.index + 1)
    re.lastIndex = m.index + 1 // zero-width lookahead: advance by hand or exec() loops forever
  }
  return positions
}

export function gcContent(sequence) {
  if (!sequence.length) return 0
  const gc = (sequence.match(/[GC]/g) || []).length
  return gc / sequence.length
}

/**
 * Count motifs in each record.
 * Returns { motifs, records: [{ id, length, gc, counts: { [motif]: { count, positions, revCount, revPositions } } }], totals }
 */
export function analyze(records, motifs, { bothStrands = false } = {}) {
  const totals = Object.fromEntries(motifs.map((m) => [m, 0]))
  const rows = records.map((r) => {
    const counts = {}
    for (const motif of motifs) {
      const positions = findMotif(r.sequence, motif)
      const entry = { count: positions.length, positions, revCount: 0, revPositions: [] }
      if (bothStrands) {
        const rc = reverseComplement(motif)
        if (rc !== motif) {
          entry.revPositions = findMotif(r.sequence, rc)
          entry.revCount = entry.revPositions.length
        }
      }
      totals[motif] += entry.count + entry.revCount
      counts[motif] = entry
    }
    return { id: r.id, description: r.description, length: r.sequence.length, gc: gcContent(r.sequence), counts }
  })
  return { motifs, records: rows, totals }
}

export function toCsv(result) {
  const head = ['record', 'length', 'gc_fraction', ...result.motifs.map((m) => `${m}_count`), ...result.motifs.map((m) => `${m}_positions`)]
  const lines = [head.join(',')]
  for (const r of result.records) {
    const counts = result.motifs.map((m) => r.counts[m].count + r.counts[m].revCount)
    const pos = result.motifs.map((m) => `"${[...r.counts[m].positions, ...r.counts[m].revPositions.map((p) => `-${p}`)].join(' ')}"`)
    lines.push([r.id, r.length, r.gc.toFixed(4), ...counts, ...pos].join(','))
  }
  return lines.join('\n')
}

// Per-record FASTA export, one file's worth of text per record (as MotifsL.sh wrote individual files).
export function splitFasta(records) {
  return records.map((r) => ({ name: `${r.id}.fasta`, text: `>${r.description}\n${r.sequence.match(/.{1,70}/g).join('\n')}\n` }))
}
