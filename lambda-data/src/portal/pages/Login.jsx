import { useState } from 'react'
import { Link, useLocation, useNavigate } from 'react-router-dom'
import Logo from '../../components/Logo.jsx'
import { useAuth, demoAccounts } from '../auth.jsx'

export default function Login() {
  const { signIn } = useAuth()
  const navigate = useNavigate()
  const loc = useLocation()
  const from = loc.state?.from && loc.state.from !== '/portal/login' ? loc.state.from : '/portal'
  const [email, setEmail] = useState('')
  const [password, setPassword] = useState('')

  function go(preset) {
    signIn(email, preset)
    navigate(from, { replace: true })
  }

  function handleSubmit(e) {
    e.preventDefault()
    go(null)
  }

  return (
    <div className="login">
      <form className="login__card" onSubmit={handleSubmit}>
        <Link to="/" className="brand brand--sm" style={{ alignSelf: 'flex-start' }}><Logo size={22} />Lambda-Data</Link>
        <h1 style={{ fontSize: 28, fontWeight: 800 }}>Client portal</h1>
        <p className="login__hint">Demo build: any password is accepted. Pick a demo account below or sign in with any email.</p>
        <div className="field">
          <label htmlFor="login-email">Email</label>
          <input id="login-email" type="email" autoComplete="username" value={email} onChange={(e) => setEmail(e.target.value)} placeholder={demoAccounts.client.email} />
        </div>
        <div className="field">
          <label htmlFor="login-password">Password</label>
          <input id="login-password" type="password" autoComplete="current-password" value={password} onChange={(e) => setPassword(e.target.value)} />
        </div>
        <button type="submit" className="btn btn--coral">Sign in</button>
        <div style={{ borderTop: '1px solid var(--ink-line)', paddingTop: 16, display: 'flex', flexDirection: 'column', gap: 10 }}>
          <span className="login__hint">Or jump straight in</span>
          <button type="button" className="btn btn--paper btn--sm" onClick={() => go('client')}>Sign in as demo client ({demoAccounts.client.name})</button>
          <button type="button" className="btn btn--ghost btn--sm" onClick={() => go('admin')}>Sign in as Lambda-Data admin ({demoAccounts.admin.name})</button>
        </div>
      </form>
    </div>
  )
}
