import Nav from '../components/Nav.jsx'
import Hero from '../components/Hero.jsx'
import Ticker from '../components/Ticker.jsx'
import Services from '../components/Services.jsx'
import Approach from '../components/Approach.jsx'
import Products from '../components/Products.jsx'
import Insights from '../components/Insights.jsx'
import Contact from '../components/Contact.jsx'
import Footer from '../components/Footer.jsx'

export default function Home() {
  return (
    <>
      <header className="band band--ink">
        <Nav />
        <Hero />
      </header>
      <Ticker />
      <main>
        <Services />
        <Products />
        <Approach />
        <Insights />
        <Contact />
      </main>
      <Footer />
    </>
  )
}
