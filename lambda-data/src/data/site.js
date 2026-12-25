// All copy and contact details for the site live here so the frame can swap them without touching components.

export const brand = {
  name: 'Lambda-Data',
  tagline: 'Cloud · Machine learning · AI',
  email: 'data.sci@lambda-data.com',
  phone: '(857) 201-2061',
  phoneHref: 'tel:+18572012061',
  location: 'Boston, MA',
  year: new Date().getFullYear(),
}

export const navLinks = [
  { label: 'Services', href: '#services' },
  { label: 'Approach', href: '#approach' },
  { label: 'Insights', href: '#insights' },
]

export const pipeline = ['Standardize', 'Extract', 'Model', 'Decide', 'Repeat']

export const services = [
  {
    id: 'exploration',
    icon: 'trend',
    title: 'Data exploration & pipelines',
    body: 'We map every data stream you already have, clean and standardize it, and set up extraction that runs itself. You stop arguing about whose spreadsheet is right.',
  },
  {
    id: 'cloud',
    icon: 'cloud',
    title: 'Cloud analytics',
    body: 'Warehouses, dashboards and alerts on AWS, Azure or Google Cloud, in your account, owned by you. Analytics that refresh overnight instead of once a quarter.',
  },
  {
    id: 'modeling',
    icon: 'forecast',
    title: 'Predictive modeling',
    body: 'Demand, churn, pricing, risk. Machine-learning models trained on your history, explained in plain language, and monitored so they stay honest as the world changes.',
  },
  {
    id: 'strategy',
    icon: 'spark',
    title: 'Strategy & AI transformation',
    body: 'A roadmap from where your data is to where your business wants to go, with the AI use cases ranked by payoff, not hype. We stay to help you ship them.',
    dark: true,
  },
]

export const approach = [
  {
    title: 'Expert guidance',
    body: 'Consultants with years across industries, so the first conversation already sounds like your business.',
  },
  {
    title: 'Bespoke, not boilerplate',
    body: 'Tools and models shaped to your data and your systems, integrated with what you already run.',
  },
  {
    title: 'Forward-looking by design',
    body: 'Every dashboard answers "what happened". Ours also answer "what happens next, and what should we do about it".',
  },
  {
    title: 'Partnership approach',
    body: 'Your success is the deliverable. We measure engagements by the decisions they change, not the slides they produce.',
  },
]

// Replace these with real articles before launch. The two posts on the current site are theme placeholders.
export const articles = [
  {
    id: 'strategy-90-days',
    category: 'Strategy',
    date: '[DATE]',
    title: '[Article title: what a data strategy should cover in its first 90 days]',
    summary: '[Two-sentence summary.]',
    href: '#insights',
  },
  {
    id: 'forecast-good-enough',
    category: 'Modeling',
    date: '[DATE]',
    title: '[Article title: when a forecast is good enough to act on]',
    summary: '[Two-sentence summary.]',
    href: '#insights',
  },
]
