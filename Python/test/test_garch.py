"""
 Copyright (C) 2026 Kuan-Lin Lai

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

import math
import unittest

import QuantLib as ql


class Garch11Test(unittest.TestCase):
    def testCalculation(self):
        """Testing GARCH(1,1) volatility calculation"""
        start = ql.Date(7, ql.July, 1962)
        dates = [start + i for i in range(10)]
        returns = ql.RealTimeSeries(dates, [0.1] * 10)

        garch = ql.Garch11(0.2, 0.3, 0.4)
        result = garch.calculate(returns)

        # each volatility is the forecast for the day after the return;
        # same values as in the C++ test suite
        expected = [0.452769, 0.513323, 0.530141, 0.5350841, 0.536558,
                    0.536999, 0.537132, 0.537171, 0.537183, 0.537187]
        self.assertEqual(list(result.dates()), [d + 1 for d in dates])
        for calculated, value in zip(result.values(), expected):
            self.assertAlmostEqual(calculated, value, delta=1e-6)

    def testCalibration(self):
        """Testing GARCH(1,1) calibration on a simulated series"""
        garch = ql.Garch11(0.2, 0.3, 0.4)
        rng = ql.GaussianRandomGenerator(ql.UniformRandomGenerator(48))

        start = ql.Date(7, ql.July, 1962)
        dates, returns = [], []
        r, v = 0.0, 0.0
        for i in range(50000):
            v = garch.forecast(r, v)
            r = rng.next().value() * math.sqrt(v)
            dates.append(start + i)
            returns.append(r)
        series = ql.RealTimeSeries(dates, returns)

        # same results as in the C++ test suite
        calibrated = ql.Garch11(series)
        self.assertEqual(calibrated.mode(), ql.Garch11.BestOfTwo)
        self.assertAlmostEqual(calibrated.alpha(), 0.207592, delta=1e-6)
        self.assertAlmostEqual(calibrated.beta(), 0.281979, delta=1e-6)
        self.assertAlmostEqual(calibrated.omega(), 0.204647, delta=1e-6)
        self.assertAlmostEqual(calibrated.logLikelihood(), -0.0217413, delta=1e-6)

        # calibration with a user-provided optimization method
        calibrated = ql.Garch11(series, ql.Garch11.DoubleOptimization)
        calibrated.calibrate(series, ql.LevenbergMarquardt(),
                             ql.EndCriteria(100000, 500, 1e-8, 1e-8, 1e-8))
        self.assertAlmostEqual(calibrated.alpha(), 0.265196, delta=1e-6)
        self.assertAlmostEqual(calibrated.beta(), 0.277364, delta=1e-6)
        self.assertAlmostEqual(calibrated.omega(), 0.678812, delta=1e-6)
        self.assertAlmostEqual(calibrated.logLikelihood(), -0.216313, delta=1e-6)


if __name__ == "__main__":
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
