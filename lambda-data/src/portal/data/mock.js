// Fictional engagement data for the demo client "Northwind Outfitters", an outdoor retailer.
// Every figure here is invented for the demo build.

export const org = {
  name: 'Northwind Outfitters',
  lastRefresh: '2026-12-24T03:12:00Z',
}

// 18 months of revenue (USD) and orders by channel, July 2025 to December 2026, December peaks.
const monthlyBase = [
  ['2025-07-01', 412, 318, 196, 5120, 3980, 410],
  ['2025-08-01', 438, 331, 203, 5410, 4120, 422],
  ['2025-09-01', 455, 352, 214, 5680, 4390, 441],
  ['2025-10-01', 503, 389, 228, 6230, 4810, 470],
  ['2025-11-01', 612, 471, 252, 7540, 5790, 515],
  ['2025-12-01', 861, 702, 281, 10420, 8520, 571],
  ['2026-01-01', 398, 296, 188, 4950, 3700, 392],
  ['2026-02-01', 381, 284, 181, 4760, 3560, 378],
  ['2026-03-01', 427, 322, 205, 5300, 4010, 427],
  ['2026-04-01', 466, 348, 219, 5780, 4320, 452],
  ['2026-05-01', 498, 371, 231, 6180, 4590, 478],
  ['2026-06-01', 534, 403, 242, 6610, 4980, 498],
  ['2026-07-01', 461, 349, 221, 5720, 4360, 458],
  ['2026-08-01', 489, 364, 229, 6040, 4530, 471],
  ['2026-09-01', 512, 386, 238, 6360, 4810, 489],
  ['2026-10-01', 571, 428, 255, 7060, 5320, 523],
  ['2026-11-01', 694, 519, 279, 8540, 6410, 569],
  ['2026-12-01', 942, 768, 304, 11380, 9330, 622],
]

export const monthly = monthlyBase.map(([month, web, retail, wholesale, webOrders, retailOrders, wholesaleOrders]) => ({
  month,
  web: web * 1000,
  retail: retail * 1000,
  wholesale: wholesale * 1000,
  webOrders,
  retailOrders,
  wholesaleOrders,
  revenue: (web + retail + wholesale) * 1000,
  orders: webOrders + retailOrders + wholesaleOrders,
}))

export const channels = [
  { key: 'web', label: 'Web' },
  { key: 'retail', label: 'Retail' },
  { key: 'wholesale', label: 'Wholesale' },
]

// 12 weeks of weekly unit demand, actual vs forecast, with the forecast interval.
const weeklyBase = [
  ['2026-10-05', 18420, 18110, 1210],
  ['2026-10-12', 18960, 18640, 1230],
  ['2026-10-19', 19310, 19280, 1260],
  ['2026-10-26', 20140, 19750, 1290],
  ['2026-11-02', 21050, 20620, 1320],
  ['2026-11-09', 22380, 21900, 1360],
  ['2026-11-16', 23740, 23410, 1410],
  ['2026-11-23', 27960, 26880, 1480],
  ['2026-11-30', 29120, 28740, 1520],
  ['2026-12-07', 30410, 29930, 1560],
  ['2026-12-14', 31880, 31240, 1600],
  ['2026-12-21', 33120, 32610, 1650],
]

export const weekly = weeklyBase.map(([week, actual, forecast, halfWidth]) => ({
  week,
  actual,
  forecast,
  lower: forecast - halfWidth,
  upper: forecast + halfWidth,
  band: [forecast - halfWidth, forecast + halfWidth],
  error: actual - forecast,
  ape: Math.abs(actual - forecast) / actual,
}))

export const weeklyMape = weekly.reduce((s, w) => s + w.ape, 0) / weekly.length

export const kpis = [
  { label: 'Revenue, Dec 2026', value: 2014000, kind: 'usd', delta: (2014000 - 1844000) / 1844000, vs: 'vs Dec 2025' },
  { label: 'Orders, Dec 2026', value: 21332, kind: 'int', delta: (21332 - 19511) / 19511, vs: 'vs Dec 2025' },
  { label: 'Forecast MAPE, 12 wk', value: weeklyMape, kind: 'pct', delta: -0.006, vs: 'vs prior 12 wk', lowerIsBetter: true },
  { label: 'Open data alerts', value: 4, kind: 'int', delta: -2, kindDelta: 'abs', vs: 'vs last week', lowerIsBetter: true },
]

export const runs = [
  { id: 'run-0114', model: 'demand-weekly', version: 'v3.2.0', type: 'demand', trainedAt: '2026-12-23T02:10:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.021, rows: 1840210, minutes: 14, triggeredBy: 'schedule' },
  { id: 'run-0113', model: 'churn-b2b', version: 'v1.7.1', type: 'churn', trainedAt: '2026-12-22T02:05:00Z', status: 'succeeded', metricName: 'AUC', metric: 0.894, rows: 212440, minutes: 9, triggeredBy: 'schedule' },
  { id: 'run-0112', model: 'price-elasticity', version: 'v2.0.0', type: 'pricing', trainedAt: '2026-12-21T16:42:00Z', status: 'running', metricName: 'MAPE', metric: null, rows: 964300, minutes: null, triggeredBy: 'A. Amaya' },
  { id: 'run-0111', model: 'demand-weekly', version: 'v3.1.4', type: 'demand', trainedAt: '2026-12-16T02:10:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.024, rows: 1821900, minutes: 15, triggeredBy: 'schedule' },
  { id: 'run-0110', model: 'returns-risk', version: 'v0.9.3', type: 'returns', trainedAt: '2026-12-15T11:20:00Z', status: 'failed', metricName: 'AUC', metric: null, rows: 0, minutes: 2, triggeredBy: 'P. Natarajan' },
  { id: 'run-0109', model: 'churn-b2b', version: 'v1.7.0', type: 'churn', trainedAt: '2026-12-15T02:05:00Z', status: 'succeeded', metricName: 'AUC', metric: 0.887, rows: 211980, minutes: 9, triggeredBy: 'schedule' },
  { id: 'run-0108', model: 'demand-weekly', version: 'v3.1.3', type: 'demand', trainedAt: '2026-12-09T02:10:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.026, rows: 1803400, minutes: 15, triggeredBy: 'schedule' },
  { id: 'run-0107', model: 'price-elasticity', version: 'v1.9.2', type: 'pricing', trainedAt: '2026-12-08T09:30:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.048, rows: 951200, minutes: 22, triggeredBy: 'A. Amaya' },
  { id: 'run-0106', model: 'churn-b2b', version: 'v1.6.9', type: 'churn', trainedAt: '2026-12-08T02:05:00Z', status: 'succeeded', metricName: 'AUC', metric: 0.881, rows: 211300, minutes: 8, triggeredBy: 'schedule' },
  { id: 'run-0105', model: 'demand-weekly', version: 'v3.1.2', type: 'demand', trainedAt: '2026-12-02T02:10:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.027, rows: 1786100, minutes: 14, triggeredBy: 'schedule' },
  { id: 'run-0104', model: 'returns-risk', version: 'v0.9.2', type: 'returns', trainedAt: '2026-12-01T14:05:00Z', status: 'succeeded', metricName: 'AUC', metric: 0.812, rows: 388700, minutes: 6, triggeredBy: 'P. Natarajan' },
  { id: 'run-0103', model: 'demand-weekly', version: 'v3.1.1', type: 'demand', trainedAt: '2026-11-25T02:10:00Z', status: 'failed', metricName: 'MAPE', metric: null, rows: 0, minutes: 1, triggeredBy: 'schedule' },
  { id: 'run-0102', model: 'churn-b2b', version: 'v1.6.8', type: 'churn', trainedAt: '2026-11-24T02:05:00Z', status: 'succeeded', metricName: 'AUC', metric: 0.879, rows: 210600, minutes: 8, triggeredBy: 'schedule' },
  { id: 'run-0101', model: 'price-elasticity', version: 'v1.9.1', type: 'pricing', trainedAt: '2026-11-20T10:15:00Z', status: 'succeeded', metricName: 'MAPE', metric: 0.051, rows: 938400, minutes: 21, triggeredBy: 'A. Amaya' },
]

export const alerts = [
  { id: 'dq-231', severity: 'critical', table: 'orders_web', rule: 'Null customer_id above 0.5%', detectedAt: '2026-12-23T03:40:00Z', rows: 1842, status: 'open' },
  { id: 'dq-230', severity: 'serious', table: 'inventory_daily', rule: 'Negative on-hand quantity', detectedAt: '2026-12-23T03:38:00Z', rows: 96, status: 'open' },
  { id: 'dq-229', severity: 'warning', table: 'orders_retail', rule: 'Late-arriving rows past 48h', detectedAt: '2026-12-22T03:41:00Z', rows: 410, status: 'acknowledged' },
  { id: 'dq-228', severity: 'warning', table: 'customers', rule: 'Duplicate email after normalisation', detectedAt: '2026-12-22T03:41:00Z', rows: 57, status: 'open' },
  { id: 'dq-227', severity: 'serious', table: 'orders_wholesale', rule: 'Order total differs from line sum', detectedAt: '2026-12-21T03:39:00Z', rows: 23, status: 'open' },
  { id: 'dq-226', severity: 'good', table: 'products', rule: 'Schema drift check', detectedAt: '2026-12-21T03:37:00Z', rows: 0, status: 'resolved' },
  { id: 'dq-225', severity: 'warning', table: 'returns', rule: 'Return date before order date', detectedAt: '2026-12-19T03:40:00Z', rows: 12, status: 'resolved' },
  { id: 'dq-224', severity: 'critical', table: 'orders_web', rule: 'Daily row count below 60% of 28-day median', detectedAt: '2026-12-17T03:42:00Z', rows: 0, status: 'resolved' },
]

export const reports = [
  { id: 'rep-061', title: 'Weekly demand forecast pack', period: 'Week of 21 Dec 2026', format: 'PDF', generatedAt: '2026-12-22T06:00:00Z', sizeKb: 1840 },
  { id: 'rep-060', title: 'Churn risk list, B2B accounts', period: 'December 2026', format: 'XLSX', generatedAt: '2026-12-20T06:10:00Z', sizeKb: 612 },
  { id: 'rep-059', title: 'Monthly revenue by channel', period: 'November 2026', format: 'PDF', generatedAt: '2026-12-02T06:00:00Z', sizeKb: 2210 },
  { id: 'rep-058', title: 'Price elasticity by category', period: 'Q4 2026 to date', format: 'XLSX', generatedAt: '2026-12-09T15:30:00Z', sizeKb: 948 },
  { id: 'rep-057', title: 'Data quality summary', period: 'Week of 14 Dec 2026', format: 'PDF', generatedAt: '2026-12-15T06:05:00Z', sizeKb: 420 },
  { id: 'rep-056', title: 'Model performance review', period: 'November 2026', format: 'PDF', generatedAt: '2026-12-01T09:00:00Z', sizeKb: 3120 },
]

function history(seed, base, spread) {
  const out = []
  let x = seed
  for (let i = 0; i < 30; i++) {
    x = (x * 9301 + 49297) % 233280
    out.push(Math.round((base + ((x / 233280) - 0.5) * spread) * 10) / 10)
  }
  return out
}

export const pipelines = [
  { id: 'pl-01', name: 'ingest-orders-web', schedule: 'Every hour', lastRun: '2026-12-24T03:00:00Z', nextRun: '2026-12-24T04:00:00Z', status: 'succeeded', minutes: 4.2, rows: 18420, owner: 'A. Amaya', history: history(11, 4.1, 1.6) },
  { id: 'pl-02', name: 'ingest-orders-retail', schedule: 'Every hour', lastRun: '2026-12-24T03:00:00Z', nextRun: '2026-12-24T04:00:00Z', status: 'succeeded', minutes: 3.1, rows: 9760, owner: 'A. Amaya', history: history(23, 3.0, 1.2) },
  { id: 'pl-03', name: 'ingest-wholesale-edi', schedule: 'Daily at 02:00', lastRun: '2026-12-24T02:00:00Z', nextRun: '2026-12-25T02:00:00Z', status: 'warning', minutes: 11.8, rows: 2310, owner: 'Data eng', history: history(37, 8.4, 5.0) },
  { id: 'pl-04', name: 'build-customer-360', schedule: 'Daily at 02:30', lastRun: '2026-12-24T02:30:00Z', nextRun: '2026-12-25T02:30:00Z', status: 'succeeded', minutes: 17.5, rows: 212440, owner: 'Data eng', history: history(41, 17.0, 3.0) },
  { id: 'pl-05', name: 'inventory-snapshot', schedule: 'Daily at 01:00', lastRun: '2026-12-24T01:00:00Z', nextRun: '2026-12-25T01:00:00Z', status: 'failed', minutes: 1.2, rows: 0, owner: 'Data eng', history: history(53, 6.5, 2.0) },
  { id: 'pl-06', name: 'train-demand-weekly', schedule: 'Tuesdays at 02:10', lastRun: '2026-12-23T02:10:00Z', nextRun: '2026-12-30T02:10:00Z', status: 'succeeded', minutes: 14.0, rows: 1840210, owner: 'A. Amaya', history: history(67, 14.5, 2.4) },
  { id: 'pl-07', name: 'publish-dashboards', schedule: 'Daily at 03:10', lastRun: '2026-12-24T03:10:00Z', nextRun: '2026-12-25T03:10:00Z', status: 'succeeded', minutes: 2.4, rows: 48, owner: 'A. Amaya', history: history(79, 2.3, 0.8) },
]

export const registry = [
  { id: 'm-01', name: 'demand-weekly', task: 'Weekly unit demand forecast', framework: 'LightGBM + Holt-Winters', version: 'v3.2.0', stage: 'production', owner: 'A. Amaya', lastTrained: '2026-12-23T02:10:00Z', metricName: 'MAPE', metric: 0.021, endpoint: 'https://api.northwind.example/v1/forecast/demand' },
  { id: 'm-02', name: 'churn-b2b', task: 'B2B account churn, 90 days', framework: 'XGBoost', version: 'v1.7.1', stage: 'production', owner: 'A. Amaya', lastTrained: '2026-12-22T02:05:00Z', metricName: 'AUC', metric: 0.894, endpoint: 'https://api.northwind.example/v1/score/churn' },
  { id: 'm-03', name: 'price-elasticity', task: 'Category price elasticity', framework: 'Bayesian hierarchical (PyMC)', version: 'v1.9.2', stage: 'production', owner: 'A. Amaya', lastTrained: '2026-12-08T09:30:00Z', metricName: 'MAPE', metric: 0.048, endpoint: 'https://api.northwind.example/v1/pricing/elasticity' },
  { id: 'm-04', name: 'price-elasticity', task: 'Category price elasticity', framework: 'Bayesian hierarchical (PyMC)', version: 'v2.0.0', stage: 'staging', owner: 'A. Amaya', lastTrained: '2026-12-21T16:42:00Z', metricName: 'MAPE', metric: 0.044, endpoint: 'https://staging-api.northwind.example/v1/pricing/elasticity' },
  { id: 'm-05', name: 'returns-risk', task: 'Return probability per order', framework: 'scikit-learn logistic', version: 'v0.9.2', stage: 'staging', owner: 'P. Natarajan', lastTrained: '2026-12-01T14:05:00Z', metricName: 'AUC', metric: 0.812, endpoint: 'https://staging-api.northwind.example/v1/score/returns' },
  { id: 'm-06', name: 'store-traffic', task: 'Daily store footfall forecast', framework: 'Prophet', version: 'v1.2.0', stage: 'staging', owner: 'Data eng', lastTrained: '2026-11-28T08:00:00Z', metricName: 'MAPE', metric: 0.072, endpoint: 'https://staging-api.northwind.example/v1/forecast/traffic' },
  { id: 'm-07', name: 'demand-weekly', task: 'Weekly unit demand forecast', framework: 'Holt-Winters', version: 'v2.4.1', stage: 'archived', owner: 'A. Amaya', lastTrained: '2026-06-02T02:10:00Z', metricName: 'MAPE', metric: 0.039, endpoint: null },
  { id: 'm-08', name: 'churn-b2b', task: 'B2B account churn, 90 days', framework: 'Logistic regression', version: 'v1.0.0', stage: 'archived', owner: 'A. Amaya', lastTrained: '2026-03-10T02:05:00Z', metricName: 'AUC', metric: 0.831, endpoint: null },
  { id: 'm-09', name: 'basket-affinity', task: 'Cross-sell recommendations', framework: 'Implicit ALS', version: 'v0.3.0', stage: 'archived', owner: 'Data eng', lastTrained: '2026-05-14T12:00:00Z', metricName: 'Precision@10', metric: 0.19, endpoint: null },
]
