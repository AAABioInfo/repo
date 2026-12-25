import { existsSync } from 'node:fs'
import { defineConfig } from '@playwright/test'

// In the hosted dev container a Chromium binary is preinstalled at this path; elsewhere Playwright uses its own.
const localChromium = '/opt/pw-browsers/chromium'
const launchOptions = existsSync(localChromium) ? { executablePath: localChromium } : {}

export default defineConfig({
  testDir: './e2e',
  timeout: 30_000,
  use: { baseURL: 'http://localhost:4173', viewport: { width: 1280, height: 800 }, launchOptions },
  webServer: { command: 'npm run build && npm run preview -- --port 4173 --strictPort', url: 'http://localhost:4173', reuseExistingServer: true, timeout: 120_000 },
})
