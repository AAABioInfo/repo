// Status chip: colour + icon glyph + label, never colour alone.
const map = {
  good: { cls: 'chip--good', icon: '✓', label: 'Good' },
  warning: { cls: 'chip--warning', icon: '!', label: 'Warning' },
  serious: { cls: 'chip--serious', icon: '!!', label: 'Serious' },
  critical: { cls: 'chip--critical', icon: '✕', label: 'Critical' },
  succeeded: { cls: 'chip--good', icon: '✓', label: 'Succeeded' },
  running: { cls: 'chip--info', icon: '◌', label: 'Running' },
  queued: { cls: 'chip--info', icon: '…', label: 'Queued' },
  failed: { cls: 'chip--critical', icon: '✕', label: 'Failed' },
  open: { cls: 'chip--serious', icon: '●', label: 'Open' },
  acknowledged: { cls: 'chip--warning', icon: '◐', label: 'Acknowledged' },
  resolved: { cls: 'chip--good', icon: '✓', label: 'Resolved' },
  production: { cls: 'chip--good', icon: '●', label: 'Production' },
  staging: { cls: 'chip--info', icon: '◐', label: 'Staging' },
  archived: { cls: 'chip--neutral', icon: '○', label: 'Archived' },
  PDF: { cls: 'chip--neutral', icon: '▤', label: 'PDF' },
  XLSX: { cls: 'chip--neutral', icon: '▦', label: 'XLSX' },
}

export const chipMap = map

export default function Chip({ kind, label }) {
  const m = map[kind] ?? { cls: 'chip--neutral', icon: '·', label: kind }
  return (
    <span className={`chip ${m.cls}`}>
      <span className="chip__icon" aria-hidden="true">{m.icon}</span>
      {label ?? m.label}
    </span>
  )
}
