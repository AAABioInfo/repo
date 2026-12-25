import { test, expect } from '@playwright/test'

test('home page renders the hero and sections', async ({ page }) => {
  await page.goto('/')
  await expect(page.getByRole('heading', { level: 1 })).toContainText('Your data has a signal')
  await expect(page.locator('#services')).toBeVisible()
  await expect(page.locator('#contact')).toBeVisible()
  await expect(page.getByRole('link', { name: 'Open the forecast demo' })).toBeVisible()
})

test('contact form shows a confirmation', async ({ page }) => {
  await page.goto('/')
  await page.fill('#c-name', 'Test Person')
  await page.fill('#c-email', 'test@example.com')
  await page.fill('#c-msg', 'Which product line to expand.')
  await page.getByRole('button', { name: 'Request a call' }).click()
  await expect(page.getByRole('status')).toContainText('Thanks')
})

test('forecast demo loads the sample and shows a forecast table', async ({ page }) => {
  await page.goto('/demo')
  await expect(page.getByRole('heading', { level: 1 })).toContainText('Forecast')
  await expect(page.locator('table')).toBeVisible({ timeout: 15_000 })
  const rows = page.locator('table tbody tr')
  await expect(rows.first()).toBeVisible()
  expect(await rows.count()).toBeGreaterThan(3)
})

test('motif lab counts motifs in the sample FASTA', async ({ page }) => {
  await page.goto('/labs/motifs')
  await expect(page.getByRole('heading', { level: 1 })).toContainText('motifs')
  await expect(page.locator('.tile__value').first()).toHaveText('50', { timeout: 15_000 })
  await page.getByRole('button', { name: 'Table' }).click()
  await expect(page.locator('table').first()).toContainText('GGGGG')
})

test('portal requires login then shows the dashboard', async ({ page }) => {
  await page.goto('/portal')
  await expect(page).toHaveURL(/\/portal\/login/)
  await page.getByRole('button', { name: /demo client/i }).click()
  await expect(page).toHaveURL(/\/portal$/)
  await expect(page.locator('.tile').first()).toBeVisible()
  await expect(page.getByRole('link', { name: /model runs/i })).toBeVisible()
})

test('admin sees the internal tools', async ({ page }) => {
  await page.goto('/portal/login')
  await page.getByRole('button', { name: /admin/i }).click()
  await page.getByRole('link', { name: /pipelines/i }).click()
  await expect(page).toHaveURL(/\/portal\/pipelines/)
  await expect(page.locator('table').first()).toBeVisible()
})
