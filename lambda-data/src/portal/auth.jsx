import { createContext, useContext, useState } from 'react'
import { Navigate, useLocation } from 'react-router-dom'

const AuthContext = createContext(null)
const KEY = 'lambda-portal-session'

export const demoAccounts = {
  client: { email: 'priya@northwind-outfitters.example', name: 'Priya Natarajan', role: 'client', org: 'Northwind Outfitters' },
  admin: { email: 'aldo@lambda-data.com', name: 'Aldo Amaya', role: 'admin', org: 'Lambda-Data' },
}

function load() {
  try {
    const raw = sessionStorage.getItem(KEY)
    return raw ? JSON.parse(raw) : null
  } catch {
    return null
  }
}

function save(user) {
  try {
    if (user) sessionStorage.setItem(KEY, JSON.stringify(user))
    else sessionStorage.removeItem(KEY)
  } catch {
    /* storage unavailable: session lives in memory only */
  }
}

export function AuthProvider({ children }) {
  const [user, setUser] = useState(load)

  // signIn(email) resolves a demo account; any password is accepted.
  const signIn = (email, preset) => {
    let account = preset ? demoAccounts[preset] : null
    if (!account) {
      const lower = (email || '').toLowerCase()
      account = Object.values(demoAccounts).find((a) => a.email === lower)
        || { email: lower || demoAccounts.client.email, name: lower ? lower.split('@')[0] : demoAccounts.client.name, role: 'client', org: demoAccounts.client.org }
    }
    setUser(account)
    save(account)
    return account
  }

  const signOut = () => {
    setUser(null)
    save(null)
  }

  return <AuthContext.Provider value={{ user, signIn, signOut }}>{children}</AuthContext.Provider>
}

export function useAuth() {
  return useContext(AuthContext)
}

// Wraps a route. With `role`, also sends users of another role back to the dashboard.
export function RequireAuth({ children, role }) {
  const { user } = useAuth()
  const loc = useLocation()
  if (!user) return <Navigate to="/portal/login" replace state={{ from: loc.pathname }} />
  if (role && user.role !== role) return <Navigate to="/portal" replace />
  return children
}
