"""
 Copyright (C) 2026 Zishen Meng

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

import sys
import unittest

import QuantLib as ql


class OvernightIndexedSwapRoundingTest(unittest.TestCase):
    def setUp(self):
        self.evaluation_date = ql.Date(15, 6, 2026)
        ql.Settings.instance().evaluationDate = self.evaluation_date
        self.index = ql.Estr()
        self.tenor = ql.Period(1, ql.Years)
        self.schedule = ql.MakeSchedule(
            effectiveDate=ql.Date(17, 6, 2026),
            terminationDate=ql.Date(17, 6, 2027),
            tenor=ql.Period(1, ql.Years),
            calendar=ql.TARGET(),
            convention=ql.ModifiedFollowing,
            terminalDateConvention=ql.ModifiedFollowing,
            rule=ql.DateGeneration.Backward,
            endOfMonth=False,
        )

    def tearDown(self):
        ql.Settings.instance().evaluationDate = ql.Date()

    def test_default_rounding_precision_is_none(self):
        ois = ql.MakeOIS(self.tenor, self.index, 0.03)
        self.assertIsNone(ois.roundingPrecision())

        direct_ois = ql.OvernightIndexedSwap(
            ql.OvernightIndexedSwap.Payer,
            1_000_000.0,
            self.schedule,
            0.03,
            ql.Actual360(),
            self.index,
        )
        self.assertIsNone(direct_ois.roundingPrecision())

    def test_explicit_rounding_precision_inspector(self):
        ois_4 = ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=4)
        self.assertEqual(ois_4.roundingPrecision(), 4)

        ois_0 = ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=0)
        self.assertEqual(ois_0.roundingPrecision(), 0)

        direct_ois = ql.OvernightIndexedSwap(
            ql.OvernightIndexedSwap.Payer,
            1_000_000.0,
            self.schedule,
            0.03,
            ql.Actual360(),
            self.index,
            0.0,
            0,
            ql.Following,
            ql.NullCalendar(),
            False,
            ql.RateAveraging.Compound,
            0,
            0,
            False,
            6,
        )
        self.assertEqual(direct_ois.roundingPrecision(), 6)

        with self.assertRaises(RuntimeError):
            ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=17)
        with self.assertRaises(RuntimeError):
            ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=-1)

    def test_rounding_precision_no_refcount_leak(self):
        ois = ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=4)
        val = ois.roundingPrecision()
        before = sys.getrefcount(val)
        for _ in range(1000):
            _ = ois.roundingPrecision()
        after = sys.getrefcount(val)
        self.assertEqual(after, before)

        ois_zero = ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=0)
        zero_val = ois_zero.roundingPrecision()
        before_zero = sys.getrefcount(zero_val)
        for _ in range(1000):
            _ = ois_zero.roundingPrecision()
        after_zero = sys.getrefcount(zero_val)
        self.assertEqual(after_zero, before_zero)

    def test_optional_integer_overflow_and_type_errors(self):
        for bad_value in (2**100, -(2**100), 2**31, -(2**31) - 1):
            with self.assertRaises(OverflowError):
                ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=bad_value)
            with self.assertRaises(OverflowError):
                ql.OvernightIndexedSwap(
                    ql.OvernightIndexedSwap.Payer,
                    1_000_000.0,
                    self.schedule,
                    0.03,
                    ql.Actual360(),
                    self.index,
                    0.0,
                    0,
                    ql.Following,
                    ql.NullCalendar(),
                    False,
                    ql.RateAveraging.Compound,
                    0,
                    0,
                    False,
                    bad_value,
                )

        with self.assertRaises(TypeError):
            ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision="4")

        # Verify no dangling Python error state remains after overflow failures.
        ois = ql.MakeOIS(self.tenor, self.index, 0.03, roundingPrecision=5)
        self.assertEqual(ois.roundingPrecision(), 5)

    def test_int_or_null_overflow_and_valid_values(self):
        process = ql.GeneralizedBlackScholesProcess(
            ql.makeQuoteHandle(100.0),
            ql.YieldTermStructureHandle(
                ql.FlatForward(self.evaluation_date, 0.01, ql.Actual365Fixed())
            ),
            ql.YieldTermStructureHandle(
                ql.FlatForward(self.evaluation_date, 0.0, ql.Actual365Fixed())
            ),
            ql.BlackVolTermStructureHandle(
                ql.BlackConstantVol(self.evaluation_date, ql.TARGET(), 0.2, ql.Actual365Fixed())
            ),
        )
        option = ql.VarianceSwap(
            ql.Position.Long, 0.04, 100.0, ql.Date(17, 6, 2026), ql.Date(17, 6, 2027)
        )

        # Valid intOrNull values including None and 32-bit boundary values.
        option.setPricingEngine(
            ql.MCPRVarianceSwapEngine(
                process, timeSteps=None, timeStepsPerYear=12, requiredSamples=100
            )
        )
        self.assertGreater(option.variance(), 0.0)

        # 2**31 - 1 equals QuantLib::Null<int>(), so it maps to Null<Size>()
        # without raising OverflowError, and -(2**31) (INT_MIN) is accepted.
        with self.assertRaisesRegex(RuntimeError, "no time steps provided"):
            ql.MCPRVarianceSwapEngine(process, timeSteps=2**31 - 1)
        ql.MCPRVarianceSwapEngine(
            process, timeSteps=4, requiredSamples=-(2**31), requiredTolerance=0.01
        )

        for bad_int in (2**100, -(2**100), 2**31, -(2**31) - 1):
            with self.assertRaises(OverflowError):
                ql.MCPRVarianceSwapEngine(process, timeSteps=bad_int)

        with self.assertRaises(TypeError):
            ql.MCPRVarianceSwapEngine(process, timeSteps="10")

        # Verify no lingering exception state after errors.
        option.setPricingEngine(ql.MCPRVarianceSwapEngine(process, timeSteps=4, requiredSamples=100))
        self.assertGreater(option.variance(), 0.0)

    def test_double_or_null_overflow_and_valid_values(self):
        quote = ql.SimpleQuote(None)
        self.assertFalse(quote.isValid())

        quote.setValue(-1.0)
        self.assertTrue(quote.isValid())
        self.assertEqual(quote.value(), -1.0)
        quote.setValue(-1)
        self.assertEqual(quote.value(), -1.0)
        quote.setValue(0.05)
        self.assertEqual(quote.value(), 0.05)
        quote.setValue(None)
        self.assertFalse(quote.isValid())

        for bad_float_int in (10**400, -(10**400)):
            with self.assertRaises(OverflowError):
                ql.SimpleQuote(bad_float_int)
            with self.assertRaises(OverflowError):
                quote.setValue(bad_float_int)

        with self.assertRaises(TypeError):
            ql.SimpleQuote("0.05")

        # Verify no lingering exception state after errors.
        quote.setValue(0.03)
        self.assertEqual(quote.value(), 0.03)


if __name__ == "__main__":
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
