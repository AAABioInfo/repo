# Lambda-Data platform

One React app that carries the public site for lambda-data.com, two public tools, and the client portal.

| Route | What it is |
|---|---|
| `/` | Marketing site: hero, services, products, approach, insights, contact |
| `/demo` | Forecast demo. Drop a CSV, get a seasonal forecast with a confidence band. Runs entirely in the browser. |
| `/labs/motifs` | Motif lab. Count sequence motifs across every record in a FASTA file, with positions and CSV export. |
| `/portal/login` | Portal sign-in. Mock auth with two demo accounts (client and admin). |
| `/portal` | Client dashboard, model runs, data-quality alerts, reports |
| `/portal/pipelines`, `/portal/models` | Internal tools (admin only): pipeline monitor and model registry |

## Run it

```bash
npm install
npm run dev        # http://localhost:5173
npm run build      # static output in dist/
npm run preview    # serve dist/ on http://localhost:4173
npm test           # vitest unit tests (forecast engine, motif engine)
npm run e2e        # Playwright smoke tests against the built app
```

Docker:

```bash
docker build -t lambda-data .
docker run -p 8080:80 lambda-data
```

The image serves `dist/` through nginx with a single-page-app fallback, so deep links such as `/portal/runs` work.

## Where things live

- `src/data/site.js` holds all marketing copy and contact details. Change text here, not in components.
- `src/components/` are the marketing sections. `ToolBar.jsx` is the dark top bar shared by the tools.
- `src/lib/forecast.js` is the forecasting engine (Holt-Winters with a Holt fallback, autocorrelation season detection, residual-based intervals). `src/lib/csv.js` turns a CSV into a series.
- `src/lib/motifs.js` is the motif engine (FASTA parsing, IUPAC codes, overlapping matches, reverse complement, CSV export).
- `src/lib/chartTheme.js` holds the chart palette and shared Recharts props. The categorical palette was checked with a colour-vision validator; coral needs direct labels or a table view wherever it is used.
- `src/portal/` is the portal: `auth.jsx` (mock session), `PortalLayout.jsx` (sidebar shell), `pages/`, and `data/mock.js` with fictional data for an outdoor retailer.
- `src/styles/site.css` holds the design tokens and marketing styles; `src/styles/app.css` holds the portal and tool styles.

## Before launch

- Replace the two placeholder Insights cards in `src/data/site.js` with real articles.
- Point the contact form somewhere: `Contact.jsx` accepts an `onSubmit` prop that receives `{ name, email, message }`.
- Swap the mock auth in `src/portal/auth.jsx` for your identity provider, and the mock data for an API.
- The forecast demo keeps data in the browser by design. If you want a server-side model (Python, larger models, saved runs), the engine's interface in `forecast.js` is the contract to mirror.
