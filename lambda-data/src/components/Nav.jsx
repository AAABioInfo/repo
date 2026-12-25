import { Link } from 'react-router-dom'
import Logo from './Logo.jsx'
import { brand, navLinks } from '../data/site.js'

export default function Nav() {
  return (
    <nav className="col nav" aria-label="Main">
      <Link to="/" className="brand">
        <Logo size={40} />
        {brand.name}
      </Link>
      <div className="nav__links">
        {navLinks.map((l) => (
          <a key={l.href} href={l.href}>{l.label}</a>
        ))}
        <Link to="/demo">Live demo</Link>
        <Link to="/portal">Client portal</Link>
        <a href="#contact" className="btn btn--paper btn--sm">Book a consultation</a>
      </div>
    </nav>
  )
}
