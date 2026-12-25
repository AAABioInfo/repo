import { Link, NavLink } from 'react-router-dom'
import Logo from './Logo.jsx'
import { brand } from '../data/site.js'

// Dark top bar shared by the demo and labs pages.
export default function ToolBar() {
  return (
    <div className="band band--ink">
      <div className="col topbar">
        <Link to="/" className="brand"><Logo size={40} />{brand.name}</Link>
        <div className="topbar__links">
          <NavLink to="/demo" className={({ isActive }) => (isActive ? 'is-active' : undefined)}>Forecast demo</NavLink>
          <NavLink to="/labs/motifs" className={({ isActive }) => (isActive ? 'is-active' : undefined)}>Motif lab</NavLink>
          <Link to="/portal">Client portal</Link>
          <Link to="/#contact" className="btn btn--paper btn--sm">Talk to us</Link>
        </div>
      </div>
    </div>
  )
}
