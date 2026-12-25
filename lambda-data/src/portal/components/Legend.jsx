// Simple legend: swatch + name in text ink.
export default function Legend({ items }) {
  return (
    <div className="legend" aria-label="Legend">
      {items.map((it) => (
        <span key={it.label}><i style={{ background: it.color, height: it.dashed ? 0 : 3, borderTop: it.dashed ? `2px dashed ${it.color}` : undefined }} />{it.label}</span>
      ))}
    </div>
  )
}
