import Papa from 'papaparse'

const DATE_RE = /^(\d{4}-\d{2}(-\d{2})?|\d{4}-W\d{2}|\d{1,2}\/\d{1,2}\/\d{2,4}|[A-Za-z]{3,9} \d{4})$/

export function toNumber(v) {
  if (v == null) return NaN
  const s = String(v).trim().replace(/[$,%\s]/g, '')
  if (s === '') return NaN
  return Number(s)
}

export function looksLikeDate(v) {
  const s = String(v ?? '').trim()
  if (!s) return false
  return DATE_RE.test(s) || (!/^-?[\d.,$]+$/.test(s) && !Number.isNaN(Date.parse(s)))
}

function share(rows, field, test) {
  const vals = rows.map((r) => r[field]).filter((v) => v != null && String(v).trim() !== '')
  if (!vals.length) return 0
  return vals.filter(test).length / vals.length
}

// Parse a CSV with a header row into { labels, values, labelField, valueField, columns }.
export function parseSeries(text, { valueField } = {}) {
  const res = Papa.parse(String(text ?? ''), { header: true, skipEmptyLines: 'greedy' })
  const columns = (res.meta.fields || []).filter((f) => f && f.trim() !== '')
  const rows = res.data
  if (!columns.length || !rows.length) throw new Error('Could not read any rows. The file needs a header row and at least 6 data rows.')

  const labelField = columns.find((f) => share(rows, f, looksLikeDate) >= 0.8) ?? columns[0]
  const numericCols = columns.filter((f) => f !== labelField && share(rows, f, (v) => Number.isFinite(toNumber(v))) >= 0.8)
  let chosen = valueField && columns.includes(valueField) ? valueField : numericCols[0]
  if (!chosen && columns.length === 1 && share(rows, columns[0], (v) => Number.isFinite(toNumber(v))) >= 0.8) chosen = columns[0]
  if (!chosen) throw new Error('No numeric column found. Add a column of numbers to forecast.')

  const labels = [], values = []
  rows.forEach((r, i) => {
    const v = toNumber(r[chosen])
    if (!Number.isFinite(v)) return
    labels.push(labelField === chosen ? String(i + 1) : String(r[labelField] ?? i + 1).trim())
    values.push(v)
  })
  if (values.length < 6) throw new Error(`Only ${values.length} numeric rows found in "${chosen}". At least 6 are needed.`)
  return { labels, values, labelField, valueField: chosen, columns: numericCols.length ? numericCols : [chosen] }
}

// Continue a label sequence h steps if the labels are regularly spaced dates; else t+1, t+2, ...
export function nextLabels(labels, h) {
  const fallback = Array.from({ length: h }, (_, i) => `t+${i + 1}`)
  if (labels.length < 2) return fallback
  const dates = labels.map((l) => Date.parse(/^\d{4}-\d{2}$/.test(l) ? `${l}-01` : l))
  if (dates.some((d) => Number.isNaN(d))) return fallback
  const diffs = []
  for (let i = 1; i < dates.length; i++) diffs.push((dates[i] - dates[i - 1]) / 86400000)
  const med = diffs.slice().sort((a, b) => a - b)[Math.floor(diffs.length / 2)]
  const regular = diffs.every((d) => Math.abs(d - med) <= Math.max(3, med * 0.15))
  if (!regular) return fallback
  const last = new Date(dates[dates.length - 1])
  const monthly = /^\d{4}-\d{2}$/.test(labels[0])
  const out = []
  for (let i = 1; i <= h; i++) {
    const d = new Date(last)
    if (med >= 28 && med <= 31) d.setUTCMonth(d.getUTCMonth() + i)
    else if (med >= 89 && med <= 92) d.setUTCMonth(d.getUTCMonth() + 3 * i)
    else if (med >= 365 && med <= 366) d.setUTCFullYear(d.getUTCFullYear() + i)
    else d.setUTCDate(d.getUTCDate() + Math.round(med) * i)
    const iso = d.toISOString().slice(0, 10)
    out.push(monthly ? iso.slice(0, 7) : iso)
  }
  return out
}
