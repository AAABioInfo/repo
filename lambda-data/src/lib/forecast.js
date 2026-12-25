// Pure-JS time-series forecasting: additive Holt-Winters with a Holt linear fallback.
// No dependencies. Everything runs in the browser; nothing leaves the machine.

const Z = { 0.8: 1.2816, 0.9: 1.6449, 0.95: 1.96 }
const GRID = [0.05, 0.2, 0.35, 0.5, 0.65, 0.8, 0.95]

function clean(values) {
  if (!Array.isArray(values) || values.length === 0) throw new Error('No data: the series is empty.')
  const out = values.map(Number)
  if (out.some((v) => !Number.isFinite(v))) throw new Error('The series contains values that are not numbers.')
  return out
}

function mean(a) { return a.reduce((s, v) => s + v, 0) / a.length }

function linearResiduals(y) {
  const n = y.length
  const xm = (n - 1) / 2
  const ym = mean(y)
  let sxy = 0, sxx = 0
  for (let i = 0; i < n; i++) { sxy += (i - xm) * (y[i] - ym); sxx += (i - xm) * (i - xm) }
  const slope = sxx === 0 ? 0 : sxy / sxx
  return y.map((v, i) => v - (ym + slope * (i - xm)))
}

function autocorr(r, lag) {
  const n = r.length
  const m = mean(r)
  let num = 0, den = 0
  for (let i = 0; i < n; i++) den += (r[i] - m) ** 2
  for (let i = lag; i < n; i++) num += (r[i] - m) * (r[i - lag] - m)
  return den === 0 ? 0 : num / den
}

// Returns the dominant seasonal period (2..24) or 1 when nothing beats 0.3 autocorrelation.
export function detectSeason(values) {
  const y = clean(values)
  const n = y.length
  const maxLag = Math.min(24, Math.floor(n / 2))
  if (maxLag < 2) return 1
  const r = linearResiduals(y)
  let best = 1, bestR = 0.3
  for (let lag = 2; lag <= maxLag; lag++) {
    const ac = autocorr(r, lag)
    if (ac > bestR) { bestR = ac; best = lag }
  }
  return best
}

// Holt's linear (double exponential smoothing). Returns fitted one-step values and a forecaster.
function fitHolt(y, alpha, beta) {
  let level = y[0]
  let trend = y.length > 1 ? y[1] - y[0] : 0
  const fitted = new Array(y.length)
  for (let t = 0; t < y.length; t++) {
    fitted[t] = level + trend
    const nl = alpha * y[t] + (1 - alpha) * (level + trend)
    trend = beta * (nl - level) + (1 - beta) * trend
    level = nl
  }
  return { fitted, predict: (h) => level + h * trend }
}

// Additive Holt-Winters (triple exponential smoothing), season length m.
function fitHoltWinters(y, m, alpha, beta, gamma) {
  const n = y.length
  const s1 = y.slice(0, m), s2 = y.slice(m, 2 * m)
  let level = mean(s1)
  let trend = (mean(s2) - mean(s1)) / m
  const S = new Array(n)
  const init = s1.map((v) => v - level)
  const fitted = new Array(n)
  for (let t = 0; t < n; t++) {
    const sPrev = t >= m ? S[t - m] : init[t]
    fitted[t] = level + trend + sPrev
    const nl = alpha * (y[t] - sPrev) + (1 - alpha) * (level + trend)
    trend = beta * (nl - level) + (1 - beta) * trend
    S[t] = gamma * (y[t] - nl) + (1 - gamma) * sPrev
    level = nl
  }
  return { fitted, predict: (h) => level + h * trend + S[n - m + ((h - 1) % m)] }
}

function sse(y, fitted, from) {
  let s = 0
  for (let i = from; i < y.length; i++) s += (y[i] - fitted[i]) ** 2
  return s
}

function bestFit(y, m) {
  const useHW = m > 1 && y.length >= 2 * m
  let best = null
  if (useHW) {
    for (const a of GRID) for (const b of GRID) for (const g of GRID) {
      const fit = fitHoltWinters(y, m, a, b, g)
      const err = sse(y, fit.fitted, m)
      if (!best || err < best.err) best = { ...fit, err, method: 'holt-winters', warm: m }
    }
  } else {
    for (const a of GRID) for (const b of GRID) {
      const fit = fitHolt(y, a, b)
      const err = sse(y, fit.fitted, 1)
      if (!best || err < best.err) best = { ...fit, err, method: 'holt', warm: 1 }
    }
  }
  return best
}

function residualSigma(y, fitted, warm) {
  const res = []
  for (let i = warm; i < y.length; i++) res.push(y[i] - fitted[i])
  if (res.length < 2) return 0
  const m = mean(res)
  return Math.sqrt(res.reduce((s, r) => s + (r - m) ** 2, 0) / (res.length - 1))
}

function score(actual, predicted) {
  let ape = 0, apeN = 0, se = 0, ae = 0
  for (let i = 0; i < actual.length; i++) {
    const e = actual[i] - predicted[i]
    se += e * e; ae += Math.abs(e)
    if (actual[i] !== 0) { ape += Math.abs(e / actual[i]); apeN++ }
  }
  const n = actual.length
  return { mape: apeN ? ape / apeN : null, rmse: Math.sqrt(se / n), mae: ae / n }
}

export function forecast(values, { horizon = 12, seasonLength, level = 0.9 } = {}) {
  const y = clean(values)
  const h = Math.max(1, Math.floor(Number(horizon) || 1))
  const m = Math.max(1, Math.floor(Number(seasonLength) || detectSeason(y)))
  const z = Z[level] ?? Z[0.9]

  // Holdout score: fit on all but the last k points, score those k, then refit on everything.
  const k = Math.max(m, 4)
  let metrics = { mape: null, rmse: null, mae: null }
  if (y.length - k >= 3) {
    const train = y.slice(0, y.length - k)
    const test = y.slice(y.length - k)
    const fit = bestFit(train, m)
    const preds = test.map((_, i) => fit.predict(i + 1))
    metrics = score(test, preds)
  } else {
    const fit = bestFit(y, m)
    metrics = score(y.slice(fit.warm), fit.fitted.slice(fit.warm))
  }

  const fit = bestFit(y, m)
  const sigma = residualSigma(y, fit.fitted, fit.warm)
  const out = []
  for (let step = 1; step <= h; step++) {
    const point = fit.predict(step)
    const half = z * sigma * Math.sqrt(step)
    out.push({ step, point, lower: point - half, upper: point + half })
  }
  return { fitted: fit.fitted, forecast: out, seasonLength: m, method: fit.method, metrics }
}
