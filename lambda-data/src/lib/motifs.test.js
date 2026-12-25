import { describe, it, expect } from 'vitest'
import { parseFasta, parseMotifs, findMotif, reverseComplement, analyze, toCsv, gcContent } from './motifs.js'

const fasta = `>seq1 first record
ATGCGATATAGCGC
ATATAT
>seq2
ggggcccc`

describe('parseFasta', () => {
  it('joins lines, upper-cases and keeps ids', () => {
    const r = parseFasta(fasta)
    expect(r).toHaveLength(2)
    expect(r[0].id).toBe('seq1')
    expect(r[0].sequence).toBe('ATGCGATATAGCGCATATAT')
    expect(r[1].sequence).toBe('GGGGCCCC')
  })
  it('accepts a bare sequence without a header', () => {
    expect(parseFasta('acgt')[0].sequence).toBe('ACGT')
  })
})

describe('parseMotifs', () => {
  it('splits on whitespace and commas, dedupes, validates', () => {
    expect(parseMotifs('ata, GCGC\nata')).toEqual(['ATA', 'GCGC'])
    expect(() => parseMotifs('AXG')).toThrow(/not a valid motif/)
    expect(() => parseMotifs('')).toThrow(/at least one/)
  })
})

describe('findMotif', () => {
  it('finds overlapping matches with 1-based positions', () => {
    expect(findMotif('ATATAT', 'ATA')).toEqual([1, 3])
  })
  it('expands IUPAC codes', () => {
    expect(findMotif('ACGTTCGA', 'YCG')).toEqual([5])
    expect(findMotif('TCGCCG', 'YCG')).toEqual([1, 4])
    expect(findMotif('AAGGTT', 'NN')).toHaveLength(5)
  })
})

describe('reverseComplement', () => {
  it('reverses and complements including ambiguity codes', () => {
    expect(reverseComplement('ATGC')).toBe('GCAT')
    expect(reverseComplement('RY')).toBe('RY')
    expect(reverseComplement('AAN')).toBe('NTT')
  })
})

describe('analyze and toCsv', () => {
  it('counts per record, both strands, and renders CSV', () => {
    const records = parseFasta(fasta)
    const result = analyze(records, ['ATA', 'GGGG'], { bothStrands: true })
    expect(result.records[0].counts.ATA.count).toBe(4)
    expect(result.records[1].counts.GGGG.count).toBe(1)
    expect(result.records[1].counts.GGGG.revCount).toBe(1) // CCCC on the reverse strand
    expect(result.totals.GGGG).toBe(2)
    const csv = toCsv(result)
    expect(csv.split('\n')[0]).toBe('record,length,gc_fraction,ATA_count,GGGG_count,ATA_positions,GGGG_positions')
    expect(csv.split('\n')[2]).toContain('seq2,8,1.0000,0,2')
  })
  it('computes GC content', () => {
    expect(gcContent('GGCC')).toBe(1)
    expect(gcContent('ATGC')).toBe(0.5)
  })
})
