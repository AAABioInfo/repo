import { Link, NavLink, Outlet, useNavigate } from 'react-router-dom'
import Logo from '../components/Logo.jsx'
import { useAuth } from './auth.jsx'
import './portal.css'

const engagement = [
  { to: '/portal', label: 'Dashboard', end: true },
  { to: '/portal/runs', label: 'Model runs' },
  { to: '/portal/alerts', label: 'Data quality' },
  { to: '/portal/reports', label: 'Reports' },
]
const internal = [
  { to: '/portal/pipelines', label: 'Pipelines' },
  { to: '/portal/models', label: 'Model registry' },
]

function Item({ to, label, end }) {
  return (
    <NavLink to={to} end={end} className={({ isActive }) => (isActive ? 'is-active' : undefined)}>
      {label}
    </NavLink>
  )
}

export default function PortalLayout() {
  const { user, signOut } = useAuth()
  const navigate = useNavigate()

  function handleSignOut() {
    signOut()
    navigate('/portal/login', { replace: true })
  }

  return (
    <div className="portal">
      <aside className="portal__side">
        <Link to="/" className="brand brand--sm"><Logo size={22} />Lambda-Data</Link>
        <nav className="portal__nav" aria-label="Portal">
          <span className="portal__group">Engagement</span>
          {engagement.map((i) => <Item key={i.to} {...i} />)}
          {user?.role === 'admin' && (
            <>
              <span className="portal__group">Internal</span>
              {internal.map((i) => <Item key={i.to} {...i} />)}
            </>
          )}
        </nav>
        <div className="portal__user">
          <span><strong>{user?.name}</strong></span>
          <span>{user?.org} · {user?.role}</span>
          <div className="row" style={{ marginTop: 6 }}>
            <button type="button" className="btn btn--ghost btn--sm" onClick={handleSignOut}>Sign out</button>
          </div>
          <Link to="/" style={{ color: 'var(--muted-on-ink)', marginTop: 4 }}>← Back to lambda-data.com</Link>
        </div>
      </aside>
      <main className="portal__main">
        <Outlet />
      </main>
    </div>
  )
}
