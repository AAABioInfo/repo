import { describe, it, expect } from 'vitest'
import { forecast, detectSeason } from './forecast.js'

function seasonalSeries(n, m = 12) {
  const out = []
  for (let t = 0; t < n; t++) {
    const season = 40 * Math.sin((2 * Math.PI * t) / m) + 15 * Math.cos((4 * Math.PI * t) / m)
    const noise = 3 * Math.sin(t * 7.3) // deterministic, small
    out.push(500 + 4 * t + season + noise)
  }
  return out
}

describe('detectSeason', () => {
  it('finds a 12-period season under a trend', () => {
    expect(detectSeason(seasonalSeries(60))).toBe(12)
  })
  it('returns 1 for a plain linear series', () => {
    const y = Array.from({ length: 30 }, (_, i) => 10 + 2 * i)
    expect(detectSeason(y)).toBe(1)
  })
})

describe('forecast', () => {
  it('continues a trend + season pattern with holdout MAPE under 10%', () => {
    const y = seasonalSeries(72)
    const r = forecast(y, { horizon: 12, level: 0.9 })
    expect(r.seasonLength).toBe(12)
    expect(r.method).toBe('holt-winters')
    expect(r.forecast).toHaveLength(12)
    expect(r.metrics.mape).toBeLessThan(0.1)
    // The forecast should track the true continuation of the pattern.
    const truth = seasonalSeries(84).slice(72)
    const mape = truth.reduce((s, v, i) => s + Math.abs((v - r.forecast[i].point) / v), 0) / 12
    expect(mape).toBeLessThan(0.1)
  })

  it('gives near-exact forecasts for a pure linear series', () => {
    const y = Array.from({ length: 40 }, (_, i) => 100 + 3 * i)
    const r = forecast(y, { horizon: 5, seasonLength: 1 })
    expect(r.method).toBe('holt')
    r.forecast.forEach((f, i) => {
      expect(Math.abs(f.point - (100 + 3 * (40 + i)))).toBeLessThan(0.5)
    })
    expect(r.metrics.mape).toBeLessThan(0.01)
  })

  it('keeps lower <= point <= upper and narrow bands on a constant series', () => {
    const y = new Array(30).fill(250)
    const r = forecast(y, { horizon: 6, seasonLength: 1, level: 0.95 })
    r.forecast.forEach((f) => {
      expect(f.lower).toBeLessThanOrEqual(f.point)
      expect(f.point).toBeLessThanOrEqual(f.upper)
      expect(f.upper - f.lower).toBeLessThan(1)
      expect(Math.abs(f.point - 250)).toBeLessThan(0.01)
    })
  })

  it('throws a plain error on empty or bad input', () => {
    expect(() => forecast([])).toThrow(/empty/)
    expect(() => forecast([1, 2, 'x'])).toThrow(/not numbers/)
    expect(() => detectSeason([])).toThrow()
  })
})
