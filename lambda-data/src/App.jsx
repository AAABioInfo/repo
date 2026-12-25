import { lazy, Suspense } from 'react'
import { Routes, Route, Navigate } from 'react-router-dom'
import Home from './pages/Home.jsx'
import { AuthProvider, RequireAuth } from './portal/auth.jsx'

// Tools and the portal load on demand so the marketing page stays small.
const Demo = lazy(() => import('./pages/Demo.jsx'))
const MotifLab = lazy(() => import('./pages/MotifLab.jsx'))
const PortalLayout = lazy(() => import('./portal/PortalLayout.jsx'))
const Login = lazy(() => import('./portal/pages/Login.jsx'))
const Dashboard = lazy(() => import('./portal/pages/Dashboard.jsx'))
const Runs = lazy(() => import('./portal/pages/Runs.jsx'))
const Alerts = lazy(() => import('./portal/pages/Alerts.jsx'))
const Reports = lazy(() => import('./portal/pages/Reports.jsx'))
const Pipelines = lazy(() => import('./portal/pages/Pipelines.jsx'))
const Models = lazy(() => import('./portal/pages/Models.jsx'))

function Loading() {
  return <div className="col" style={{ padding: '48px 24px', color: 'var(--muted)' }}>Loading…</div>
}

export default function App() {
  return (
    <AuthProvider>
      <Suspense fallback={<Loading />}>
        <Routes>
          <Route path="/" element={<Home />} />
          <Route path="/demo" element={<Demo />} />
          <Route path="/labs/motifs" element={<MotifLab />} />
          <Route path="/portal/login" element={<Login />} />
          <Route path="/portal" element={<RequireAuth><PortalLayout /></RequireAuth>}>
            <Route index element={<Dashboard />} />
            <Route path="runs" element={<Runs />} />
            <Route path="alerts" element={<Alerts />} />
            <Route path="reports" element={<Reports />} />
            <Route path="pipelines" element={<RequireAuth role="admin"><Pipelines /></RequireAuth>} />
            <Route path="models" element={<RequireAuth role="admin"><Models /></RequireAuth>} />
          </Route>
          <Route path="*" element={<Navigate to="/" replace />} />
        </Routes>
      </Suspense>
    </AuthProvider>
  )
}
