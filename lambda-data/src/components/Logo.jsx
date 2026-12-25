// The Lambda-Data mark: seafoam ring, gold honeycomb, seafoam lambda.
// Drawn as SVG so it stays crisp at any size; the honeycomb carries a light-to-deep gold gradient like the original artwork.
import { useId } from 'react'

export default function Logo({ size = 34, title }) {
  // Unique ids so several logos on one page don't share pattern/mask definitions.
  const id = `ld${useId().replace(/:/g, '')}`
  return (
    <svg width={size} height={size} viewBox="0 0 1000 1000" role={title ? 'img' : undefined} aria-hidden={title ? undefined : 'true'} aria-label={title}>
      <defs>
        <pattern id={`${id}-honey`} width="78" height="135" patternUnits="userSpaceOnUse">
          <path d="M39 0 L78 22.5 L78 67.5 L39 90 L0 67.5 L0 22.5 Z M39 90 L39 135" fill="none" stroke="#fff" strokeWidth="3.5" />
        </pattern>
        <mask id={`${id}-mask`}>
          <rect width="1000" height="1000" fill={`url(#${id}-honey)`} />
        </mask>
        <linearGradient id={`${id}-gold`} x1="0" y1="0" x2="1" y2="0.4">
          <stop offset="0" stopColor="#E6D38F" />
          <stop offset="1" stopColor="#C4A24A" />
        </linearGradient>
        <clipPath id={`${id}-disc`}><circle cx="500" cy="500" r="438" /></clipPath>
      </defs>
      <circle cx="500" cy="500" r="438" fill="#FFFFFF" />
      <g clipPath={`url(#${id}-disc)`}>
        <rect width="1000" height="1000" fill={`url(#${id}-gold)`} mask={`url(#${id}-mask)`} />
      </g>
      <circle cx="500" cy="500" r="452" fill="none" stroke="#6FAE92" strokeWidth="30" />
      <path d="M367 248 H415 C462 248 488 276 510 330 L676 712 C694 752 716 760 762 760" fill="none" stroke="#6FAE92" strokeWidth="60" strokeLinejoin="round" />
      <path d="M349 764 L393 764 L560 442 L514 428 Z" fill="#6FAE92" />
    </svg>
  )
}
