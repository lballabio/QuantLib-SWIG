"""
 Copyright (C) 2026 Raghav Subbarao

 This file is part of QuantLib, a free-software/open-source library
 for financial quantitative analysts and developers - http://quantlib.org/

 QuantLib is free software: you can redistribute it and/or modify it
 under the terms of the QuantLib license.  You should have received a
 copy of the license along with this program; if not, please email
 <quantlib-dev@lists.sf.net>. The license is also available online at
 <https://www.quantlib.org/license.shtml>.

 This program is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 FOR A PARTICULAR PURPOSE.  See the license for more details.
"""

# Tests of the wrappers of the FX pair market and vol surface of
# ql/experimental/fxslv: conventions, tenor dates, events, trading time,
# FxVarianceSurface and FxPairMarket. Dates, quotes and expected values are
# those of test-suite/fxlocalvol.cpp where it has them.

import gc
import math
import unittest

import QuantLib as ql

TODAY = ql.Date(2, ql.January, 2024)  # a Tuesday
TENORS = [ql.Period(1, ql.Weeks), ql.Period(1, ql.Months), ql.Period(3, ql.Months), ql.Period(6, ql.Months),
          ql.Period(1, ql.Years)]
DELTAS = [0.25, 0.10]
ATMS = [0.0800, 0.0820, 0.0850, 0.0900, 0.0930]
RRS = [[-0.010, -0.020], [-0.012, -0.024], [-0.014, -0.028], [-0.016, -0.031], [-0.017, -0.033]]
BFS = [[0.0035, 0.0075], [0.0040, 0.0085], [0.0045, 0.0095], [0.0050, 0.0105], [0.0055, 0.0115]]

# the pairs the market data covers: (foreign, domestic, spot, foreign rate, domestic rate, delta type);
# EURUSD and GBPUSD quote pips (spot) deltas, USDJPY premium-adjusted ones
PAIRS = {
    "EURUSD": ("EUR", "USD", 1.0850, 0.0400, 0.0525, ql.DeltaVolQuote.Spot),
    "GBPUSD": ("GBP", "USD", 1.2700, 0.0500, 0.0525, ql.DeltaVolQuote.Spot),
    "USDJPY": ("USD", "JPY", 145.00, 0.0525, 0.0010, ql.DeltaVolQuote.PaSpot),
}


def curve(rate, date=TODAY):
    return ql.YieldTermStructureHandle(ql.FlatForward(date, rate, ql.Actual365Fixed()))


def conventions(pair, flyType=ql.FxRrBfQuotes.SmileStrangle):
    foreign, domestic, _, _, _, deltaType = PAIRS[pair]
    return ql.FxPairConventions(foreign, domestic, ql.FxSettleConvention(ql.WeekendsOnly(), 2), ql.FxExpiryCut(10),
                                deltaType, ql.DeltaVolQuote.AtmDeltaNeutral, flyType)


def quotes():
    return ql.FxVolQuotes(TENORS, DELTAS, ATMS, RRS, BFS)


def market(pair, config=None, date=TODAY):
    _, _, spot, rFor, rDom, _ = PAIRS[pair]
    return ql.FxPairMarket(date, conventions(pair), spot, curve(rFor, date), curve(rDom, date), quotes(), [],
                           config or ql.FxVolSurfaceConfig(ql.FxSmileModel.Sabr, ql.FxVolInterpolation.Ncp, 0.2))


class FxConventionsTest(unittest.TestCase):

    def testTenorExpiryDates(self):
        """Cases of testFxTenorExpiryDates."""
        settlement = ql.FxSettleConvention(ql.WeekendsOnly(), 2)
        cases = [(ql.Period(1, ql.Days), ql.Date(3, 1, 2024), ql.Date(5, 1, 2024)),
                 (ql.Period(1, ql.Weeks), ql.Date(9, 1, 2024), ql.Date(11, 1, 2024)),
                 (ql.Period(1, ql.Months), ql.Date(1, 2, 2024), ql.Date(5, 2, 2024)),
                 (ql.Period(3, ql.Months), ql.Date(2, 4, 2024), ql.Date(4, 4, 2024)),
                 (ql.Period(6, ql.Months), ql.Date(2, 7, 2024), ql.Date(4, 7, 2024)),
                 (ql.Period(1, ql.Years), ql.Date(2, 1, 2025), ql.Date(6, 1, 2025))]
        for tenor, expiry, delivery in cases:
            with self.subTest(tenor=str(tenor)):
                self.assertEqual(ql.fxExpiryDate(TODAY, tenor, settlement), expiry)
                self.assertEqual(ql.fxDeliveryDate(TODAY, tenor, settlement), delivery)
        self.assertEqual(list(ql.fxExpiryDates(TODAY, [c[0] for c in cases], settlement)), [c[1] for c in cases])
        eom = ql.Date(27, 2, 2024)
        self.assertEqual(ql.fxDeliveryDate(eom, ql.Period(1, ql.Months), settlement), ql.Date(29, 3, 2024))
        with self.assertRaises(RuntimeError):
            ql.fxExpiryDate(TODAY, ql.Period(0, ql.Days), settlement)

    def testPairConventions(self):
        c = conventions("USDJPY")
        self.assertEqual(c.name(), "USDJPY")
        self.assertEqual(c.deltaType(), ql.DeltaVolQuote.PaSpot)
        self.assertEqual(c.settlement().spotLag(), 2)
        self.assertAlmostEqual(c.cut().timeOfDay(), 10 / 24, places=14)
        self.assertEqual(c.withFlyType(ql.FxRrBfQuotes.MarketStrangle).flyType(), ql.FxRrBfQuotes.MarketStrangle)
        self.assertEqual(c.flyType(), ql.FxRrBfQuotes.SmileStrangle)
        with self.assertRaises(RuntimeError):
            ql.FxPairConventions("EUR", "EUR", ql.FxSettleConvention(ql.WeekendsOnly()), ql.FxExpiryCut(10),
                                 ql.DeltaVolQuote.Spot, ql.DeltaVolQuote.AtmDeltaNeutral, ql.FxRrBfQuotes.SmileStrangle)

    def testLongDatedDeltaConvention(self):
        # premium-adjusted spot delta to 1Y, premium-adjusted forward beyond
        settlement = ql.FxSettleConvention(ql.WeekendsOnly(), 2)
        c = ql.FxPairConventions("USD", "JPY", settlement, ql.FxExpiryCut(10), ql.DeltaVolQuote.PaSpot,
                                 ql.DeltaVolQuote.AtmDeltaNeutral, ql.FxRrBfQuotes.SmileStrangle,
                                 ql.DeltaVolQuote.PaFwd)
        self.assertEqual(c.longDatedDeltaType(), ql.DeltaVolQuote.PaFwd)
        self.assertEqual(c.longDatedAfter(), ql.Period(1, ql.Years))
        oneYear = ql.fxExpiryDate(TODAY, ql.Period(1, ql.Years), settlement)
        self.assertEqual(c.deltaType(TODAY, oneYear), ql.DeltaVolQuote.PaSpot)
        self.assertEqual(c.deltaType(TODAY, oneYear + 1), ql.DeltaVolQuote.PaFwd)
        # one convention throughout unless given
        self.assertEqual(conventions("USDJPY").deltaType(TODAY, oneYear + 1), ql.DeltaVolQuote.PaSpot)
        # premium adjustment does not change with the tenor
        with self.assertRaises(RuntimeError):
            ql.FxPairConventions("USD", "JPY", settlement, ql.FxExpiryCut(10), ql.DeltaVolQuote.PaSpot,
                                 ql.DeltaVolQuote.AtmDeltaNeutral, ql.FxRrBfQuotes.SmileStrangle,
                                 ql.DeltaVolQuote.Fwd)

    def testExpiryCut(self):
        cut = ql.FxExpiryCut(10)
        d = ql.Date(5, 1, 2024)
        self.assertTrue(cut.precedes(d, 9.5 / 24, d))
        self.assertFalse(cut.precedes(d, 10 / 24, d))  # an event at the cut comes after the expiry
        with self.assertRaises(RuntimeError):
            ql.FxExpiryCut(0)

    def testVolQuotes(self):
        q = quotes()
        self.assertEqual(len(q.tenors), 5)
        self.assertEqual(list(q.atms), ATMS)
        self.assertEqual([list(r) for r in q.riskReversals], RRS)
        ql.checkFxVolQuotes(q, "EURUSD")
        bad = ql.FxVolQuotes(TENORS, DELTAS, ATMS[:-1], RRS, BFS)
        with self.assertRaises(RuntimeError):
            ql.checkFxVolQuotes(bad, "EURUSD")


class FxTradingTimeTest(unittest.TestCase):

    def testWeekendsRunSlower(self):
        tt = ql.TradingTimeTermStructure(TODAY, ql.WeekendsOnly(), 0.2)
        friday, monday = ql.Date(5, 1, 2024), ql.Date(8, 1, 2024)
        self.assertAlmostEqual(tt.tradingTime(friday, monday), 1.4 / 365, places=12)  # Fri + 0.2 Sat + 0.2 Sun
        self.assertAlmostEqual(tt.calendarTime(tt.tradingTime(0.5)), 0.5, places=10)

    def testEventsAddTradingTime(self):
        weight = ql.SimpleQuote(2.0)
        jump = ql.JumpTradingTimeEvent(ql.Date(10, 1, 2024), 0.5, ql.QuoteHandle(weight))
        tt = ql.TradingTimeTermStructure(TODAY, ql.WeekendsOnly(), 0.2, [jump])
        plain = ql.TradingTimeTermStructure(TODAY, ql.WeekendsOnly(), 0.2)
        after = ql.Date(11, 1, 2024)
        self.assertAlmostEqual(tt.tradingTime(after) - plain.tradingTime(after), 2.0 / 365, places=12)
        weight.setValue(1.0)  # the clock observes the weight
        self.assertAlmostEqual(tt.tradingTime(after) - plain.tradingTime(after), 1.0 / 365, places=12)
        self.assertEqual(len(tt.events()), 1)

    def testTradingTimeCurveKeepsDiscountFactors(self):
        tt = ql.TradingTimeTermStructureHandle(ql.TradingTimeTermStructure(TODAY))
        usd = curve(0.0525)
        ttCurve = ql.TradingTimeYieldTermStructure(usd, tt)
        for d in (ql.Date(5, 1, 2024), ql.Date(8, 1, 2024), ql.Date(2, 7, 2024)):
            self.assertAlmostEqual(ttCurve.discount(d), usd.discount(d), places=14)
        dc = ql.TradingTimeDayCounter(tt)
        self.assertAlmostEqual(dc.yearFraction(TODAY, ql.Date(8, 1, 2024)), tt.tradingTime(ql.Date(8, 1, 2024)),
                               places=14)


class FxPairMarketTest(unittest.TestCase):

    def setUp(self):
        # the markets are fixed-date; options priced on them need the evaluation date
        ql.Settings.instance().evaluationDate = TODAY

    def tearDown(self):
        ql.Settings.instance().evaluationDate = ql.Date()

    def testEachPairBuildsItsSurface(self):
        """EURUSD and GBPUSD (pips deltas) and USDJPY (premium-adjusted): pillars, forwards and fitted smiles."""
        settlement = ql.FxSettleConvention(ql.WeekendsOnly(), 2)
        for pair, (_, _, spot, rFor, rDom, deltaType) in PAIRS.items():
            with self.subTest(pair=pair):
                m = market(pair)
                self.assertEqual(m.conventions().name(), pair)
                self.assertEqual(list(m.pillars()), list(ql.fxExpiryDates(TODAY, TENORS, settlement)))
                surface = m.volSurface()
                self.assertEqual(surface.smileModel(), ql.FxSmileModel.Sabr)
                self.assertEqual(len(surface.pillarSmileSections()), len(TENORS))
                for i, expiry in enumerate(m.pillars()):
                    section = surface.pillarSmileSection(i)
                    self.assertEqual(section.premiumAdjust(), deltaType == ql.DeltaVolQuote.PaSpot)
                    # the forward from spot date to delivery, the section's too
                    dFor, dDom = m.settlementDiscounts(expiry)
                    self.assertAlmostEqual(m.forward(expiry), spot * dFor / dDom, delta=1e-12 * spot)
                    self.assertAlmostEqual(section.forward(), m.forward(expiry), delta=1e-12 * spot)
                    # SABR (beta = 1) has 3 parameters for 5 quotes: on these quotes it fits
                    # to 7-14bp RMS, missing the 25D butterfly by up to 30bp; limits just above
                    self.assertLess(section.calibrationError(), 15e-4)
                    q = m.expiryQuotes(expiry)
                    self.assertAlmostEqual(q.atm, ATMS[i], delta=15e-4)
                    for j in range(len(DELTAS)):
                        self.assertAlmostEqual(q.riskReversals[j], RRS[i][j], delta=10e-4)
                        self.assertAlmostEqual(q.smileFlies[j], BFS[i][j], delta=35e-4)

    def testSurfaceReproducesItsPillarSmiles(self):
        """At each pillar the surface's vols and quotes are those of the pillar's calibrated smile."""
        for pair in PAIRS:
            for model in (ql.FxSmileModel.Sabr, ql.FxSmileModel.Polynomial):
                m = market(pair, ql.FxVolSurfaceConfig(model))
                surface = m.volSurface()
                for i, expiry in enumerate(m.pillars()):
                    with self.subTest(pair=pair, model=model, pillar=i):
                        section = surface.pillarSmileSection(i)
                        self.assertAlmostEqual(m.expiryQuotes(expiry).atm, section.atmVol(), delta=1e-10)
                        for moneyness in (0.9, 1.0, 1.1):
                            k = moneyness * section.forward()
                            self.assertAlmostEqual(m.marketVol(expiry, k), section.volByStrike(k), delta=1e-10)

    def testCostFlatDynamicsCalibratesShortTenors(self):
        """The flat-dynamics cost model calibrates at every pillar, the 1W and 1M ones included
        (it used to fail there, "root not bracketed", from wrong roots of its quartic)."""
        m = market("EURUSD", ql.FxVolSurfaceConfig(ql.FxSmileModel.CostFlatDynamics))
        for section in m.volSurface().pillarSmileSections():
            self.assertLess(section.calibrationError(), 50e-4)

    def testBlackProcessPricesAtMarketVols(self):
        """As testFxPairMarketTradingTimePreservesPrices: the trading-time Black process reprices calendar-time Black."""
        m = market("EURUSD")
        process = m.blackProcess()
        for expiry in (ql.Date(9, 1, 2024), ql.Date(1, 2, 2024), ql.Date(2, 5, 2024)):
            fwd = m.forward(expiry)
            for moneyness in (0.95, 1.0, 1.05):
                k = moneyness * fwd
                option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call, k), ql.EuropeanExercise(expiry))
                option.setPricingEngine(ql.AnalyticEuropeanEngine(process))
                stdDev = m.marketVol(expiry, k) * math.sqrt(ql.Actual365Fixed().yearFraction(m.asOf(), expiry))
                black = ql.blackFormula(ql.Option.Call, k, fwd, stdDev, m.domesticCurve().discount(expiry))
                self.assertAlmostEqual(option.NPV(), black, delta=1e-10 * black + 1e-14)

    def testLocalVolProcess(self):
        m = market("EURUSD")
        process = m.localVolProcess()
        expiry = ql.Date(2, 4, 2024)
        k = m.forward(expiry)
        option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call, k), ql.EuropeanExercise(expiry))
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, 100, 100, 0, ql.FdmSchemeDesc.Douglas(), True))
        stdDev = m.marketVol(expiry, k) * math.sqrt(ql.Actual365Fixed().yearFraction(m.asOf(), expiry))
        black = ql.blackFormula(ql.Option.Call, k, k, stdDev, m.domesticCurve().discount(expiry))
        self.assertAlmostEqual(option.NPV(), black, delta=0.005 * black)

    def testOtherModelsAndInterpolation(self):
        for model, interpolation in ((ql.FxSmileModel.CostStickyDelta, ql.FxVolInterpolation.Ncp),
                                     (ql.FxSmileModel.Svi, ql.FxVolInterpolation.Clark)):
            with self.subTest(model=model, interpolation=interpolation):
                m = market("USDJPY", ql.FxVolSurfaceConfig(model, interpolation, 0.2))
                self.assertEqual(m.config().model, model)
                self.assertEqual(m.volSurface().smileModel(), model)
                expiry = ql.Date(2, 5, 2024)  # between pillars
                self.assertGreater(m.marketVol(expiry, m.forward(expiry)), 0.0)
        sticky = market("USDJPY", ql.FxVolSurfaceConfig(ql.FxSmileModel.CostStickyDelta))
        section = ql.as_fx_cost_smile_section_sticky_delta(sticky.volSurface().pillarSmileSection(2))
        self.assertIsNotNone(section)
        self.assertEqual(len(section.costs()), 4)

    def testSurfaceInBlackVolHandle(self):
        m = market("EURUSD")
        handle = ql.BlackVolTermStructureHandle(m.volSurface())
        self.assertEqual(handle.referenceDate(), TODAY)
        self.assertGreater(handle.blackVol(0.25, m.spot()), 0.0)

    def testMarketsAreImmutable(self):
        m = market("GBPUSD")
        bumped = m.withSpot(1.30)
        self.assertEqual(m.spot(), 1.27)
        self.assertEqual(bumped.spot(), 1.30)
        q = m.quotes()
        higher = m.withQuotes(ql.FxVolQuotes(q.tenors, q.deltas, [a + 0.01 for a in q.atms], q.riskReversals,
                                             q.butterflies))
        expiry = m.pillars()[2]
        self.assertAlmostEqual(higher.expiryQuotes(expiry).atm - m.expiryQuotes(expiry).atm, 0.01, delta=1e-3)
        self.assertEqual(list(m.quotes().atms), ATMS)

    def testEventsRaiseVarianceAfterTheirDate(self):
        m = market("EURUSD")
        event = ql.FxVolEvent(ql.Date(31, 1, 2024), 0.8, 1.5e-5)
        self.assertEqual(event.variance, 1.5e-5)
        withEvent = m.withEvents([event])
        self.assertEqual(len(withEvent.events()), 1)
        cut = m.conventions().cut()
        self.assertEqual(ql.fxEventVariance([event], TODAY, ql.Date(1, 2, 2024), cut), 1.5e-5)
        self.assertEqual(ql.fxEventVariance([event], TODAY, ql.Date(30, 1, 2024), cut), 0.0)
        self.assertTrue(ql.fxEventPrecedesExpiry(event, ql.Date(1, 2, 2024), cut))
        self.assertEqual(len(ql.fxPendingEvents([event], ql.Date(1, 2, 2024))), 0)

        def totalVariance(mkt, d):
            k = mkt.forward(d)
            return mkt.marketVol(d, k) ** 2 * ql.Actual365Fixed().yearFraction(TODAY, d)

        before, after = ql.Date(30, 1, 2024), ql.Date(1, 2, 2024)
        jumpWith = totalVariance(withEvent, after) - totalVariance(withEvent, before)
        jumpWithout = totalVariance(m, after) - totalVariance(m, before)
        self.assertGreater(jumpWith, jumpWithout + 0.5 * 1.5e-5)

    def testRolledMarketKeepsForwards(self):
        m = market("USDJPY")
        friday = ql.Date(5, 1, 2024)
        rolled = m.rolled(friday)
        self.assertEqual(rolled.asOf(), friday)
        for expiry in (ql.Date(1, 2, 2024), ql.Date(2, 7, 2024)):
            self.assertAlmostEqual(rolled.forward(expiry), m.forward(expiry), delta=1e-10 * m.spot())

    def testSmileSectionFromExpiryQuotes(self):
        m = market("EURUSD")
        expiry = ql.Date(2, 5, 2024)
        q = ql.FxExpiryQuotes(0.088, [-0.015, -0.03], [0.0047, 0.01])
        section = m.smileSection(expiry, q)
        self.assertAlmostEqual(section.forward(), m.forward(expiry), delta=1e-12 * m.spot())
        self.assertAlmostEqual(section.atmVol(), 0.088, delta=1e-3)

    def testLocalSmileSensitivities(self):
        """By default the fit's linear response; refits converge to it."""
        m = market("EURUSD")
        expiry = ql.Date(2, 5, 2024)
        f = m.forward(expiry)
        strikes = [0.95 * f, f, 1.05 * f]
        implicit = m.localSmileSensitivities(expiry, strikes)
        refit = m.localSmileSensitivities(expiry, strikes, 1.0e-4, ql.FxSmileSensitivityMethod.Refit)
        self.assertEqual(len(implicit), 3)
        for a, b in zip(implicit, refit):
            self.assertEqual(a.strike, b.strike)
            self.assertAlmostEqual(a.vol, m.marketVol(expiry, a.strike), places=14)
            self.assertEqual(len(a.riskReversals), len(DELTAS))
            self.assertAlmostEqual(a.atm, b.atm, delta=5e-3)
            for j in range(len(DELTAS)):
                self.assertAlmostEqual(a.riskReversals[j], b.riskReversals[j], delta=5e-3)
                self.assertAlmostEqual(a.butterflies[j], b.butterflies[j], delta=5e-3)
        one = m.localSmileSensitivities(expiry, f)
        self.assertAlmostEqual(one.atm, implicit[1].atm, places=12)
        # the ATM vol moves one for one at the ATM strike, more or less
        self.assertAlmostEqual(one.atm, 1.0, delta=0.05)
        # the flat cost model's closed-form fit has no linear response
        flat = market("EURUSD", ql.FxVolSurfaceConfig(ql.FxSmileModel.CostFlatDynamics))
        with self.assertRaises(RuntimeError):
            flat.localSmileSensitivities(expiry, f)
        flat.localSmileSensitivities(expiry, f, 1.0e-3, ql.FxSmileSensitivityMethod.Refit)

    def testTradingTimeMarket(self):
        m = market("EURUSD")
        tt = m.tradingTime()
        self.assertAlmostEqual(m.tradingTimeDayCounter().yearFraction(TODAY, ql.Date(8, 1, 2024)),
                               tt.tradingTime(ql.Date(8, 1, 2024)), places=14)
        d = ql.Date(2, 7, 2024)
        self.assertAlmostEqual(m.tradingTimeDomesticCurve().discount(d), m.domesticCurve().discount(d), places=14)


class FxMarketChangeTest(unittest.TestCase):
    """Market changes and the surface dynamics' global form (test-suite/fxlocalvol.cpp)."""

    def setUp(self):
        ql.Settings.instance().evaluationDate = TODAY

    def tearDown(self):
        ql.Settings.instance().evaluationDate = ql.Date()

    def testAccessorsOutliveTheirMarket(self):
        # the accessors return copies: what they return stays valid once
        # the market, a temporary here, is gone
        m = market("EURUSD")
        expected = list(m.quotes().atms)
        quotes, conventions, pillars, asOf = m.quotes(), m.conventions(), m.pillars(), m.asOf()
        del m
        gc.collect()
        junk = [market("EURUSD") for _ in range(3)]  # reuse the freed memory
        self.assertEqual(list(quotes.atms), expected)
        self.assertEqual(conventions.name(), "EURUSD")
        self.assertEqual(asOf, TODAY)
        self.assertEqual(len(pillars), len(TENORS))
        del junk
        rolled = ql.FxRollChange().applied(market("EURUSD"), 1.0)
        expectedRolled = list(rolled.quotes().atms)
        for _ in range(20):
            self.assertEqual(list(ql.FxRollChange().applied(market("EURUSD"), 1.0).quotes().atms),
                             expectedRolled)
            self.assertEqual(ql.FxRollChange().applied(market("EURUSD"), 1.0).asOf(),
                             ql.Date(3, ql.January, 2024))

    def testEngineTakesARollDownFromItsOwnMarket(self):
        m = market("EURUSD")
        self.assertTrue(ql.FxRiskEngine(m, []).market().isCopyOf(m))
        self.assertFalse(market("EURUSD").isCopyOf(m))
        ql.FxRiskEngine(m, ql.fxStandardChanges(m, ql.FxStickyDeltaDynamics()))
        with self.assertRaises(RuntimeError):
            ql.FxRiskEngine(market("EURUSD"), ql.fxStandardChanges(m, ql.FxStickyDeltaDynamics()))

    def testChangesMeasureWhatTheyApply(self):
        m = market("EURUSD")
        changes = ql.fxBucketedChanges(m, ql.FxStickyDeltaDynamics())
        self.assertEqual(len(changes), 3 + 5 * len(TENORS) + 2)
        self.assertEqual([c.name() for c in changes[:4]], ["decay", "roll-down", "spot (sticky delta)", "1W ATM"])
        self.assertFalse(changes[0].isDifferentiable())
        self.assertFalse(changes[1].isDifferentiable())
        for c in changes[2:]:
            size = 3.7 * c.step()
            self.assertAlmostEqual(c.measured(m, c.applied(m, size)), size, delta=1e-12)
        roll = ql.FxRollChange()
        self.assertEqual(roll.applied(m, 1.0).asOf(), ql.Date(3, ql.January, 2024))
        self.assertEqual(roll.measured(m, roll.applied(m, 1.0)), 1.0)
        # the decay, then the roll-down from the same market, make the roll
        decayed = ql.FxDecayChange().applied(m, 1.0)
        self.assertEqual(decayed.asOf(), roll.applied(m, 1.0).asOf())
        rollDown = ql.FxRollDownChange(m)
        self.assertEqual(rollDown.measured(decayed, decayed), 1.0)
        walked, rolled, again = rollDown.applied(decayed, 1.0), roll.applied(m, 1.0), m.decayed(decayed.asOf())
        self.assertEqual(list(walked.quotes().atms), list(rolled.quotes().atms))
        self.assertEqual(list(again.quotes().atms), list(decayed.quotes().atms))
        rate = ql.FxRateChange(ql.FxRateChange.Foreign)
        self.assertEqual(rate.curve(), ql.FxRateChange.Foreign)
        self.assertEqual(rate.name(), "foreign rate")
        names = [c.name() for c in ql.fxStandardChanges(m, ql.FxStickyStrikeDynamics())]
        self.assertEqual(names, ["decay", "roll-down", "spot (sticky strike)", "ATM (1M)", "risk reversals (1M)",
                                 "butterflies (1M)", "domestic rate", "foreign rate"])

    def testTenorWeightings(self):
        m = market("EURUSD")
        default, parallel = ql.FxTenorWeighting(), ql.FxTenorWeighting.parallel()
        self.assertEqual((default.reference(), default.exponent()), (ql.Period("1M"), 0.5))
        self.assertAlmostEqual(default.weight(1 / 3), 0.5, delta=1e-14)
        self.assertEqual(ql.fxAtmShift(m).name, "ATM (1M)")
        self.assertEqual(list(ql.fxAtmShift(m, parallel).direction.atms), [1.0] * len(TENORS))
        perYear = ql.fxAtmShift(m, ql.FxTenorWeighting(ql.Period("1Y")))
        self.assertEqual(perYear.name, "ATM (1Y)")
        for a, b in zip(perYear.direction.atms, ql.fxAtmShift(m).direction.atms):
            self.assertAlmostEqual(a, 12 ** 0.5 * b, delta=1e-12)
        with self.assertRaises(RuntimeError):
            ql.FxTenorWeighting(ql.Period("1W"))
        weightings = ql.FxVolQuoteWeightings(parallel, default, ql.FxTenorWeighting(ql.Period("1M"), 0.25))
        del parallel
        # a member read off a temporary is a copy
        self.assertEqual(ql.FxVolQuoteWeightings().atm.name(), "1M")
        names = [c.name() for c in ql.fxStandardChanges(m, ql.FxStickyDeltaDynamics(), weightings)]
        self.assertEqual(names[3:6], ["ATM (parallel)", "risk reversals (1M)", "butterflies (1M, T^-0.25)"])

    def testSurfaceDynamicsMoveTheMarket(self):
        m = market("EURUSD")
        sticky = ql.FxStickyDeltaDynamics()
        self.assertEqual(sticky.name(), "sticky delta")
        moved = sticky.marketAfter(m, 1.1 * m.spot())
        self.assertAlmostEqual(moved.spot(), 1.1 * m.spot(), delta=1e-15)
        self.assertEqual(list(moved.quotes().atms), list(m.quotes().atms))
        # sticky strike holds the vols at fixed strikes, up to SABR's fit: 1% of sticky delta's move
        expiry = m.pillars()[2]
        k, h = 0.98 * m.forward(expiry), 1e-3
        strike = ql.FxStickyStrikeDynamics()
        for x in (h, -h):
            vol = m.marketVol(expiry, k)
            byStrike = strike.marketAfter(m, m.spot() * (1 + x)).marketVol(expiry, k) - vol
            byDelta = sticky.marketAfter(m, m.spot() * (1 + x)).marketVol(expiry, k) - vol
            self.assertGreater(abs(byDelta), 1e-4)
            self.assertLess(abs(byStrike), 0.02 * abs(byDelta))
        spot = ql.FxSpotChange(strike)
        self.assertEqual(spot.name(), "spot (sticky strike)")
        self.assertEqual(spot.dynamics().name(), "sticky strike")


class FxRiskEngineTest(unittest.TestCase):
    """Greeks as derivatives along market changes (test-suite/fxlocalvol.cpp)."""

    def setUp(self):
        ql.Settings.instance().evaluationDate = TODAY

    def tearDown(self):
        ql.Settings.instance().evaluationDate = ql.Date()

    def testAnalyticAgreesWithBumping(self):
        m = market("EURUSD")
        expiry = m.pillars()[4]
        k = m.forward(expiry)
        changes = ql.fxStandardChanges(m, ql.FxStickyDeltaDynamics())
        pricer = ql.FxBlackVanillaPricer(ql.Option.Call, k, expiry, 1.0e6)
        names = [c.name() for c in changes]
        cross = ql.fxVanillaCrossTerms(names)
        self.assertEqual([tuple(p) for p in cross], [(2, 3), (3, 2)])
        a = ql.FxRiskEngine(m, changes).sensitivities(pricer, cross)
        b = ql.FxRiskEngine(m, changes, ql.FxRiskEngine.Bumped).sensitivities(pricer, cross)
        self.assertEqual(list(a.names), names)
        self.assertEqual(a.find("ATM (1M)"), 3)
        self.assertIsNone(a.find("no such change"))
        self.assertAlmostEqual(a.value, pricer.value(m), delta=1e-8 * a.value)
        for i in range(len(changes)):
            self.assertAlmostEqual(a.first[i], b.first[i], delta=1e-4 * abs(b.first[i]) + 1e-3)
        self.assertAlmostEqual(a.second[2][3], b.second[2][3], delta=1e-3 * abs(b.second[2][3]))

        greeks = ql.fxVanillaGreeks(a, m, expiry)
        self.assertAlmostEqual(greeks.vega, 0.01 * a.first[3], delta=1e-12 * abs(greeks.vega))
        self.assertAlmostEqual(greeks.spotDelta, a.first[2] / m.spot(), delta=1e-9 * abs(greeks.spotDelta))
        # held quotes: moving spot and vol commute, so navva is vanna in other units
        self.assertAlmostEqual(greeks.navva, 0.01 * m.spot() * greeks.vanna, delta=1e-3 * abs(greeks.navva))
        # the decay and roll-down are in the changes, so theta is too, split; without them, None
        self.assertEqual(greeks.theta, greeks.thetaDecay + greeks.thetaRollDown)
        self.assertEqual(greeks.thetaDecay, a.first[0])
        self.assertLess(greeks.thetaDecay, 0.0)
        noRoll = ql.FxRiskEngine(m, changes[2:]).sensitivities(pricer)
        self.assertIsNone(ql.fxVanillaGreeks(noRoll, m, expiry).theta)
        self.assertIsNone(ql.fxVanillaGreeks(noRoll, m, expiry).vanna)

    def testLocalVolPricers(self):
        m = market("EURUSD")
        expiry = m.pillars()[4]
        k = m.forward(expiry)
        option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Put, k), ql.EuropeanExercise(expiry))
        black = ql.FxBlackVanillaPricer(option).value(m)
        lv = ql.FxLocalVolVanillaPricer(option, m, 1.0e6, 50, 100).value(m)
        frozen = ql.FxFrozenLocalVolVanillaPricer(option, m, 1.0e6, 50, 100).value(m)
        self.assertAlmostEqual(lv, black, delta=5e-3 * black)
        self.assertAlmostEqual(frozen, black, delta=5e-3 * black)
        changes = [ql.FxSpotChange(ql.FxStickyDeltaDynamics())]
        with self.assertRaises(RuntimeError):
            ql.FxRiskEngine(m, changes, ql.FxRiskEngine.Analytic).sensitivities(
                ql.FxLocalVolVanillaPricer(option, m))


class FxPnlExplainTest(unittest.TestCase):
    """The P&L explain along market changes (test-suite/fxlocalvol.cpp)."""

    def setUp(self):
        ql.Settings.instance().evaluationDate = TODAY

    def tearDown(self):
        ql.Settings.instance().evaluationDate = ql.Date()

    def testExplainAddsUp(self):
        m = market("EURUSD")
        expiry = m.pillars()[4]
        pricer = ql.FxBlackVanillaPricer(ql.Option.Call, m.forward(expiry), expiry, 1.0e6)
        engine = ql.FxRiskEngine(m, ql.fxBucketedChanges(m, ql.FxStickyDeltaDynamics()))
        rolled = ql.FxRollChange().applied(m, 1.0)
        ql.Settings.instance().evaluationDate = rolled.asOf()
        nextMarket = ql.FxSpotChange(ql.FxStickyDeltaDynamics()).applied(rolled, 0.003)
        ql.Settings.instance().evaluationDate = TODAY
        e = ql.fxPnlExplain(engine, pricer, nextMarket)
        self.assertEqual(list(e.names)[:3], ["decay", "roll-down", "spot (sticky delta)"])
        self.assertEqual(e.sizes[0], 1.0)
        self.assertEqual(e.sizes[1], 1.0)
        self.assertAlmostEqual(e.sizes[2], 0.003, delta=1e-12)
        self.assertAlmostEqual(e.explained() + e.residual(), e.total(), delta=1e-8)
        self.assertLess(abs(e.residual()), 0.02 * abs(e.total()))
        self.assertLess(abs(e.unspannedResidual()), 1e-6 * abs(e.total()))
        spotCross = ql.fxSpotCrossTerms(engine)
        self.assertEqual(tuple(spotCross[0]), (2, 3))
        self.assertEqual(ql.Settings.instance().evaluationDate, TODAY)
        # the quotes' lines summed by kind, for display
        byKind = ql.fxPnlExplainByKind(e)
        self.assertEqual(list(byKind.names)[3:6], ["ATM", "risk reversals", "butterflies"])
        self.assertAlmostEqual(byKind.explained(), e.explained(), delta=1e-8)
        self.assertEqual(byKind.total(), e.total())


if __name__ == "__main__":
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
