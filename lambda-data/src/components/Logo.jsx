export default function Logo({ size = 34 }) {
  return (
    <svg width={size} height={size} viewBox="0 0 34 34" aria-hidden="true">
      <rect width="34" height="34" rx="9" fill="var(--coral)" />
      <path d="M9 7 L22 27 M16 17.5 L9.5 27" stroke="var(--ink)" strokeWidth="4" strokeLinecap="round" fill="none" />
    </svg>
  )
}
