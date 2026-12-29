"""
 Copyright (C) 2020 Marcin Rybacki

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

import unittest
import QuantLib as ql


EPSILON = 1.e-8

# Hypothetical market data
EUR_ZERO_RATES = [(ql.Period(1, ql.Days), 0.0048),
                  (ql.Period(1, ql.Years), 0.0048),
                  (ql.Period(2, ql.Years), 0.00475),
                  (ql.Period(3, ql.Years), 0.005),
                  (ql.Period(5, ql.Years), 0.0055),
                  (ql.Period(10, ql.Years), 0.007)]

EUR_BEI_SWAP_RATES = [(ql.Period(1, ql.Years), 0.0301),
                      (ql.Period(2, ql.Years), 0.0299),
                      (ql.Period(3, ql.Years), 0.0305),
                      (ql.Period(5, ql.Years), 0.0315),
                      (ql.Period(10, ql.Years), 0.0355)]

# Source:
# https://ec.europa.eu/eurostat/web/products-datasets/-/teicp240.
EU_FIXING_DATA = [(ql.Date(1, ql.April, 2018), 103.11),
                  (ql.Date(1, ql.May, 2018), 103.64),
                  (ql.Date(1, ql.June, 2018), 103.76),
                  (ql.Date(1, ql.July, 2018), 103.41),
                  (ql.Date(1, ql.August, 2018), 103.58)]

CAL = ql.TARGET()

DAY_COUNTER = ql.ActualActual(ql.ActualActual.ISDA)

BDC = ql.ModifiedFollowing

VALUATION_DATE = CAL.adjust(ql.Date(10, ql.September, 2018))

OBSERVATION_LAG = ql.Period(3, ql.Months)


def create_inflation_swap_helper(
        reference_date,
        inflation_data,
        inflation_index,
        interpolation,
        observation_lag=OBSERVATION_LAG,
        calendar=CAL,
        business_day_convention=BDC,
        day_counter=DAY_COUNTER):
    maturity = CAL.advance(reference_date, inflation_data[0])
    quote = ql.makeQuoteHandle(inflation_data[1])
    return ql.ZeroCouponInflationSwapHelper(
        quote,
        observation_lag,
        maturity,
        calendar,
        business_day_convention,
        day_counter,
        inflation_index,
        interpolation,
    )


def build_nominal_term_structure(
        reference_date,
        nominal_data):
    nominal_dc = ql.Actual365Fixed()
    dates = [CAL.advance(reference_date, x[0]) for x in nominal_data]
    rates = [x[1] for x in nominal_data]
    return ql.ZeroCurve(dates, rates, nominal_dc)


def build_hicp_index(
        fixing_data,
        inflation_crv_handle):
    index = ql.EUHICP(inflation_crv_handle)
    for x in fixing_data:
        # force override in case of multiple use
        index.addFixing(x[0], x[1], True)
    return index


SEASONAL = {ql.January: 1.0, ql.February: 1.01, ql.March: 1.011,
            ql.April: 1.009, ql.May: 1.008, ql.June: 1.012,
            ql.July: 1.0078, ql.August: 1.006,
            ql.September: 1.0085, ql.October: 1.0096,
            ql.November: 1.0067, ql.December: 1.0055}


def construct_seasonality(reference_date):
    frequency = ql.Monthly
    seasonality_base_date = ql.Date(1, ql.January, reference_date.year())
    factors = list(SEASONAL.values())
    return ql.MultiplicativePriceSeasonality(
        seasonality_base_date, frequency, factors)


def build_inflation_term_structure(
        reference_date,
        zero_coupon_swaps_data,
        inflation_index,
        interpolation,
        observation_lag=OBSERVATION_LAG,
        include_seasonality=False):
    helpers = [create_inflation_swap_helper(reference_date,
                                            x,
                                            inflation_index,
                                            interpolation)
               for x in zero_coupon_swaps_data]
    cpi_term_structure = ql.PiecewiseZeroInflation(
        reference_date,
        inflation_index.lastFixingDate(),
        inflation_index.frequency(),
        DAY_COUNTER,
        helpers)
    if include_seasonality:
        seasonality = construct_seasonality(reference_date)
        cpi_term_structure.setSeasonality(seasonality)
    return cpi_term_structure


def create_inflation_swap(
        inflation_idx,
        start_date,
        end_date,
        rate,
        interpolation,
        observation_lag=OBSERVATION_LAG,
        nominal=1.e6,
        payer=ql.Swap.Payer):
    return ql.ZeroCouponInflationSwap(
        payer,
        nominal,
        start_date,
        end_date,
        CAL,
        BDC,
        DAY_COUNTER,
        rate,
        inflation_idx,
        observation_lag,
        interpolation)


def interpolate_historic_index(
        inflation_idx, fixing_date, observation_lag=OBSERVATION_LAG):
    first_dt = ql.Date(1, fixing_date.month(), fixing_date.year())
    second_dt = ql.Date.endOfMonth(fixing_date) + 1
    slope_numerator = fixing_date - first_dt
    slope_denominator = (
        (second_dt + observation_lag) - (first_dt + observation_lag))
    slope = float(slope_numerator) / float(slope_denominator)
    return inflation_idx.fixing(first_dt) + slope * (
        inflation_idx.fixing(second_dt) - inflation_idx.fixing(first_dt))


class InflationTest(unittest.TestCase):
    def setUp(self):
        ql.Settings.instance().evaluationDate = VALUATION_DATE
        self.inflation_ts_handle = ql.RelinkableZeroInflationTermStructureHandle()
        self.nominal_ts_handle = ql.RelinkableYieldTermStructureHandle()
        self.nominal_ts_handle.linkTo(
            build_nominal_term_structure(VALUATION_DATE, EUR_ZERO_RATES))
        self.discount_engine = ql.DiscountingSwapEngine(self.nominal_ts_handle)

    def test_par_swap_pricing_fom_indexation_without_seasonality(self):
        """Testing pricing of par inflation swap for First-Of-Month indexation"""

        inflation_idx = build_hicp_index(
            EU_FIXING_DATA, self.inflation_ts_handle)
        inflation_ts = build_inflation_term_structure(
            VALUATION_DATE,
            EUR_BEI_SWAP_RATES,
            inflation_idx,
            ql.CPI.Flat)
        self.inflation_ts_handle.linkTo(inflation_ts)

        zciis = create_inflation_swap(
            inflation_idx,
            VALUATION_DATE,
            CAL.advance(VALUATION_DATE, ql.Period(10, ql.Years)),
            0.0355,
            ql.CPI.Flat)
        zciis.setPricingEngine(self.discount_engine)
        npv = zciis.NPV()
        # Check whether swap prices to par
        fail_msg = """ Failed to price zero coupon inflation swap to par:
                            index: {inflation_idx}
                            end date: {end_date}
                            observation lag: {observation_lag}
                            npv: {npv}
                            expected npv: {expected_npv}
                            tolerance: {tolerance}
                   """.format(inflation_idx=inflation_idx.familyName(),
                              end_date=zciis.maturityDate(),
                              observation_lag=OBSERVATION_LAG,
                              npv=npv,
                              expected_npv=0.0,
                              tolerance=EPSILON)
        self.assertTrue(
            abs(npv) < EPSILON,
            msg=fail_msg)

    def test_inflation_leg_payment_fom_indexation_without_seasonality(self):
        """Testing inflation leg payment for First-Of-Month indexation"""

        inflation_idx = build_hicp_index(
            EU_FIXING_DATA, self.inflation_ts_handle)
        inflation_ts = build_inflation_term_structure(
            VALUATION_DATE,
            EUR_BEI_SWAP_RATES,
            inflation_idx,
            ql.CPI.Flat)
        self.inflation_ts_handle.linkTo(inflation_ts)

        zciis = create_inflation_swap(
            inflation_idx,
            VALUATION_DATE,
            CAL.advance(VALUATION_DATE, ql.Period(10, ql.Years)),
            0.0355,
            ql.CPI.Flat)
        zciis.setPricingEngine(self.discount_engine)

        inflation_cf = ql.as_indexed_cashflow(
            zciis.inflationLeg()[0])
        # Obtaining base index for the inflation swap
        swap_base_dt = inflation_cf.baseDate()
        swap_base_fixing = inflation_idx.fixing(swap_base_dt)
        # Replicate fixing projection
        fixing_dt = inflation_cf.fixingDate()
        ts_base_dt = inflation_ts.baseDate()
        ts_base_fixing = inflation_idx.fixing(ts_base_dt)
        # Apply FOM indexation rule
        effective_fixing_dt = ql.Date(
            1, fixing_dt.month(), fixing_dt.year())
        fraction = inflation_ts.dayCounter().yearFraction(
            ts_base_dt, effective_fixing_dt)
        t = inflation_ts.timeFromReference(effective_fixing_dt)
        zero_rate = inflation_ts.zeroRate(t)
        expected_fixing = ts_base_fixing * (
            1.0 + zero_rate)**fraction

        expected_inflation_leg_payment = (
            expected_fixing / swap_base_fixing - 1.0) * inflation_cf.notional()
        actual_inflation_leg_payment = inflation_cf.amount()

        fail_msg = """ Failed to replicate inflation leg payment
                       for First-Of-Month indexation:
                            index: {inflation_idx}
                            end date: {end_date}
                            observation lag: {observation_lag}
                            inflation leg payment: {actual_payment}
                            replicated payment: {expected_payment}
                            tolerance: {tolerance}
                   """.format(inflation_idx=inflation_idx.familyName(),
                              end_date=zciis.maturityDate(),
                              observation_lag=OBSERVATION_LAG,
                              actual_payment=actual_inflation_leg_payment,
                              expected_payment=expected_inflation_leg_payment,
                              tolerance=EPSILON)
        self.assertAlmostEqual(
            first=actual_inflation_leg_payment,
            second=expected_inflation_leg_payment,
            delta=EPSILON,
            msg=fail_msg)

    def test_lagged_fixing_method(self):
        """Testing lagged fixing method"""

        inflation_idx = build_hicp_index(
            EU_FIXING_DATA, self.inflation_ts_handle)
        inflation_ts = build_inflation_term_structure(
            VALUATION_DATE,
            EUR_BEI_SWAP_RATES,
            inflation_idx,
            ql.CPI.Flat)
        self.inflation_ts_handle.linkTo(inflation_ts)

        maturity_date = ql.Date(25, ql.October, 2027)
        lag = ql.Period(3, ql.Months)
        indexation = ql.CPI.Flat

        actual_fixing = ql.CPI.laggedFixing(inflation_idx, maturity_date, lag, indexation)
        expected_fixing = inflation_idx.fixing(ql.Date(1, ql.July, 2027))

        fail_msg = """ Failed to replicate lagged fixing:
                            index: {inflation_idx}
                            actual fixing: {actual_fixing}
                            expected fixing: {expected_fixing}
                            tolerance: {tolerance}
                   """.format(inflation_idx=inflation_idx.familyName(),
                              actual_fixing=actual_fixing,
                              expected_fixing=expected_fixing,
                              tolerance=EPSILON)
        self.assertAlmostEqual(
            first=actual_fixing,
            second=expected_fixing,
            msg=fail_msg,
            delta=EPSILON)


class InflationPaymentConventionTest(unittest.TestCase):
    """Payment dates are adjusted as in C++ (ModifiedFollowing) by default"""

    def setUp(self):
        # the first period ends on Sunday, November 30th, 2025;
        # Following would move its payment into December
        self.schedule = ql.Schedule(
            ql.Date(30, ql.November, 2024), ql.Date(30, ql.November, 2026),
            ql.Period(1, ql.Years), CAL, ql.Unadjusted, ql.Unadjusted,
            ql.DateGeneration.Backward, False)
        self.expected_payment_date = ql.Date(28, ql.November, 2025)
        self.yoy_index = ql.YYEUHICP()

    def test_yoy_inflation_leg_default_payment_convention(self):
        """Testing default payment convention of yoyInflationLeg"""

        leg = ql.yoyInflationLeg(
            self.schedule, CAL, self.yoy_index, OBSERVATION_LAG,
            ql.CPI.Flat, [1.e6], DAY_COUNTER)
        self.assertEqual(leg[0].date(), self.expected_payment_date)

    def test_cpi_leg_default_payment_convention(self):
        """Testing default payment convention of CPILeg"""

        leg = ql.CPILeg(
            [1.e6], self.schedule, ql.EUHICP(), 100.0, OBSERVATION_LAG,
            fixedRates=[0.01])
        self.assertEqual(leg[0].date(), self.expected_payment_date)

    def test_yoy_inflation_swap_default_payment_convention(self):
        """Testing default payment convention of YearOnYearInflationSwap"""

        swap = ql.YearOnYearInflationSwap(
            ql.Swap.Payer, 1.e6, self.schedule, 0.02, DAY_COUNTER,
            self.schedule, self.yoy_index, OBSERVATION_LAG, ql.CPI.Flat,
            0.0, DAY_COUNTER, CAL)
        self.assertEqual(swap.fixedLeg()[0].date(), self.expected_payment_date)
        self.assertEqual(swap.yoyLeg()[0].date(), self.expected_payment_date)


class YYAUCPITest(unittest.TestCase):
    def testInspectors(self):
        """Testing quoted year-on-year AU CPI inspectors"""

        index = ql.YYAUCPI(ql.Quarterly, False)

        self.assertEqual(index.familyName(), "YY_CPI")
        self.assertEqual(index.region().name(), "Australia")
        self.assertFalse(index.revised())
        self.assertEqual(index.frequency(), ql.Quarterly)
        self.assertEqual(index.availabilityLag(), ql.Period(2, ql.Months))
        self.assertEqual(index.currency().code(), "AUD")
        self.assertFalse(index.ratio())


class CPICapFloorTest(unittest.TestCase):
    """Market data are the same used in the C++ test suite"""

    CAP_STRIKES = [0.03, 0.04, 0.05, 0.06]
    FLOOR_STRIKES = [-0.01, 0.0, 0.01, 0.02]
    MATURITIES = [ql.Period(n, ql.Years) for n in (3, 5, 7, 10, 15, 20, 30)]

    # premiums in basis points; one row per strike, one column per maturity
    CAP_PRICES = [[227.6, 345.32, 477.95, 757.81, 1140.73, 1537.6, 2211.67],
                  [100.27, 127.9, 170.19, 303.95, 481.89, 607.72, 839.24],
                  [38.8, 40.59, 50.62, 107.62, 168.4, 172.27, 184.75],
                  [14.94, 14.11, 16.88, 43.61, 63.65, 54.87, 45.03]]
    FLOOR_PRICES = [[15.62, 21.45, 24.45, 39.25, 36.82, 39.7, 41.48],
                    [28.38, 36.73, 42.08, 63.52, 63.62, 67.47, 73.9],
                    [53.61, 66.66, 77.04, 109.2, 116.97, 121.79, 139.75],
                    [104.6, 129.6, 152.24, 203.44, 232.73, 238.56, 286.75]]

    ZERO_RATES = [(ql.Date(1, 6, 2010), 0.499997),
                  (ql.Date(1, 6, 2012), 1.504426),
                  (ql.Date(3, 6, 2013), 1.92064),
                  (ql.Date(1, 6, 2015), 2.614394),
                  (ql.Date(1, 6, 2017), 3.122128),
                  (ql.Date(1, 6, 2020), 3.616896),
                  (ql.Date(2, 6, 2025), 4.0341),
                  (ql.Date(3, 6, 2030), 4.070854),
                  (ql.Date(1, 6, 2040), 3.954748),
                  (ql.Date(1, 6, 2050), 3.870953)]

    SWAP_RATES = [(2011, 3.087), (2012, 3.12), (2013, 3.059), (2014, 3.11),
                  (2015, 3.15), (2016, 3.207), (2017, 3.253), (2018, 3.288),
                  (2019, 3.314), (2020, 3.401), (2022, 3.458), (2025, 3.52),
                  (2030, 3.655), (2035, 3.668), (2040, 3.695), (2050, 3.634)]

    RPI_FIXINGS = [(ql.Date(1, 2, 2010), 219.2),
                   (ql.Date(1, 3, 2010), 220.7),
                   (ql.Date(1, 4, 2010), 222.8)]

    def setUp(self):
        self.today = ql.Date(1, ql.June, 2010)
        ql.Settings.instance().evaluationDate = self.today
        self.calendar = ql.UnitedKingdom()
        self.lag = ql.Period(2, ql.Months)

        dates, rates = zip(*self.ZERO_RATES)
        self.nominal_curve = ql.YieldTermStructureHandle(
            ql.ZeroCurve(dates, [r / 100 for r in rates], DAY_COUNTER))

        self.inflation_handle = ql.RelinkableZeroInflationTermStructureHandle()
        self.index = ql.UKRPI(self.inflation_handle)
        for date, fixing in self.RPI_FIXINGS:
            self.index.addFixing(date, fixing, True)

        helpers = [
            ql.ZeroCouponInflationSwapHelper(
                ql.makeQuoteHandle(rate / 100), self.lag,
                ql.Date(1, ql.June, year), self.calendar, BDC, DAY_COUNTER,
                self.index, ql.CPI.Flat)
            for year, rate in self.SWAP_RATES]
        self.inflation_curve = ql.PiecewiseZeroInflation(
            self.today, self.index.lastFixingDate(), self.index.frequency(),
            DAY_COUNTER, helpers)
        self.inflation_handle.linkTo(self.inflation_curve)

    def tearDown(self):
        ql.IndexManager.instance().clearHistories()
        ql.Settings.instance().evaluationDate = ql.Date()

    def make_surface(self, surface_class):
        return surface_class(
            nominal=1.0,
            startRate=self.SWAP_RATES[0][1] / 100,
            observationLag=self.lag,
            cal=self.calendar,
            bdc=BDC,
            dc=DAY_COUNTER,
            zii=self.index,
            interpolationType=ql.CPI.Flat,
            yts=self.nominal_curve,
            cStrikes=self.CAP_STRIKES,
            fStrikes=self.FLOOR_STRIKES,
            cfMaturities=self.MATURITIES,
            cPrice=ql.Matrix([[p / 10000 for p in r] for r in self.CAP_PRICES]),
            fPrice=ql.Matrix([[p / 10000 for p in r] for r in self.FLOOR_PRICES]))

    def make_option(self, option_type, maturity, strike):
        base_cpi = ql.CPI.laggedFixing(
            self.index, self.today, self.lag, ql.CPI.Flat)
        return ql.CPICapFloor(
            type=option_type,
            nominal=1.0,
            startDate=self.today,
            baseCPI=base_cpi,
            maturity=self.today + maturity,
            fixCalendar=self.calendar,
            fixConvention=ql.Unadjusted,
            payCalendar=self.calendar,
            payConvention=BDC,
            strike=strike,
            inflationIndex=self.index,
            observationLag=self.lag,
            observationInterpolation=ql.CPI.Flat)

    def test_surface_inspectors(self):
        """Testing inspectors of CPI cap/floor price surface"""

        surface = self.make_surface(ql.BilinearCPICapFloorTermPriceSurface)

        self.assertEqual(surface.nominal(), 1.0)
        self.assertEqual(surface.baseRate(), 0.03087)
        self.assertEqual(surface.observationLag(), self.lag)
        self.assertEqual(surface.frequency(), ql.Monthly)
        self.assertEqual(surface.businessDayConvention(), BDC)
        self.assertEqual(surface.baseDate(), ql.Date(1, ql.April, 2010))
        self.assertEqual(surface.zeroInflationIndex().name(), self.index.name())
        self.assertEqual(list(surface.capStrikes()), self.CAP_STRIKES)
        self.assertEqual(list(surface.floorStrikes()), self.FLOOR_STRIKES)
        self.assertEqual(
            list(surface.strikes()), self.FLOOR_STRIKES + self.CAP_STRIKES)
        self.assertEqual(surface.minStrike(), -0.01)
        self.assertEqual(surface.maxStrike(), 0.06)
        self.assertEqual(list(surface.maturities()), self.MATURITIES)
        self.assertEqual(surface.capPrices().rows(), 4)
        self.assertEqual(surface.capPrices().columns(), 7)
        self.assertAlmostEqual(surface.floorPrices()[2][0], 0.005361, delta=1e-14)
        # June 1st, 2013 is a Saturday
        self.assertEqual(
            surface.cpiOptionDateFromTenor(ql.Period(3, ql.Years)),
            ql.Date(3, ql.June, 2013))

    def test_surface_reproduces_quotes(self):
        """Testing that CPI cap/floor price surfaces reproduce their quotes"""

        for surface_class in (ql.BilinearCPICapFloorTermPriceSurface,
                              ql.BicubicCPICapFloorTermPriceSurface):
            surface = self.make_surface(surface_class)
            for j, maturity in enumerate(self.MATURITIES):
                date = surface.cpiOptionDateFromTenor(maturity)
                for i, strike in enumerate(self.CAP_STRIKES):
                    expected = self.CAP_PRICES[i][j] / 10000
                    self.assertAlmostEqual(
                        surface.capPrice(maturity, strike), expected, delta=1e-10)
                    self.assertAlmostEqual(
                        surface.capPrice(date, strike), expected, delta=1e-10)
                for i, strike in enumerate(self.FLOOR_STRIKES):
                    expected = self.FLOOR_PRICES[i][j] / 10000
                    self.assertAlmostEqual(
                        surface.floorPrice(maturity, strike), expected, delta=1e-10)
                    self.assertAlmostEqual(
                        surface.floorPrice(date, strike), expected, delta=1e-10)

            # out-of-the-money options: floor below the ATM rate, cap above
            maturity = self.MATURITIES[0]
            self.assertAlmostEqual(
                surface.price(maturity, 0.01), 0.005361, delta=1e-10)
            self.assertAlmostEqual(
                surface.price(maturity, 0.05), 0.00388, delta=1e-10)

    def test_put_call_parity(self):
        """Testing put-call parity in CPI cap/floor price surface"""

        surface = self.make_surface(ql.BilinearCPICapFloorTermPriceSurface)
        base_fixing = ql.CPI.laggedFixing(
            self.index, self.today, self.lag, ql.CPI.Flat)

        for years, maturity in zip((3, 5, 7, 10, 15, 20, 30), self.MATURITIES):
            date = surface.cpiOptionDateFromTenor(maturity)
            discount = self.nominal_curve.discount(date)
            growth = ql.CPI.laggedFixing(
                self.index, date, self.lag, ql.CPI.Flat) / base_fixing
            for strike in surface.strikes():
                # the surface annualizes growth over a day-count fraction
                # which is not always a whole number of years
                self.assertAlmostEqual(
                    surface.capPrice(date, strike) - surface.floorPrice(date, strike),
                    discount * (growth - (1 + strike) ** years),
                    delta=1e-4)

    def test_cap_floor_inspectors(self):
        """Testing CPI cap/floor inspectors"""

        cap = self.make_option(ql.Option.Call, ql.Period(3, ql.Years), 0.03)

        self.assertEqual(cap.type(), ql.Option.Call)
        self.assertEqual(cap.nominal(), 1.0)
        self.assertEqual(cap.strike(), 0.03)
        self.assertEqual(cap.fixingDate(), ql.Date(1, ql.April, 2013))
        self.assertEqual(cap.payDate(), ql.Date(3, ql.June, 2013))
        self.assertEqual(cap.index().name(), self.index.name())
        self.assertEqual(cap.observationLag(), self.lag)
        self.assertFalse(cap.isExpired())

    def test_pricing_engine(self):
        """Testing CPI cap/floor engine based on a price surface"""

        handle = ql.RelinkableCPICapFloorTermPriceSurfaceHandle()
        engine = ql.InterpolatingCPICapFloorEngine(handle)

        for surface_class in (ql.BilinearCPICapFloorTermPriceSurface,
                              ql.BicubicCPICapFloorTermPriceSurface):
            handle.linkTo(self.make_surface(surface_class))
            for i, strike in enumerate(self.CAP_STRIKES):
                cap = self.make_option(ql.Option.Call, self.MATURITIES[1], strike)
                cap.setPricingEngine(engine)
                self.assertAlmostEqual(
                    cap.NPV(), self.CAP_PRICES[i][1] / 10000, delta=1e-10)
            for i, strike in enumerate(self.FLOOR_STRIKES):
                floor = self.make_option(ql.Option.Put, self.MATURITIES[1], strike)
                floor.setPricingEngine(engine)
                self.assertAlmostEqual(
                    floor.NPV(), self.FLOOR_PRICES[i][1] / 10000, delta=1e-10)


if __name__ == '__main__':
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
