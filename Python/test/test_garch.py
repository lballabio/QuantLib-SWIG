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
    def testGarch11(self):
        """Testing the GARCH(1,1) wrapper"""
        returns = [0.1, -0.2, 0.3, -0.1, 0.4, -0.3, 0.2, -0.5, 0.1, 0.2]
        dates = [ql.Date(7, ql.July, 1962) + i for i in range(len(returns))]
        series = ql.RealTimeSeries(dates, returns)

        garch = ql.Garch11(0.2, 0.3, 0.4)
        result = garch.calculate(series)
        # each volatility is the forecast for the day after the return
        self.assertEqual(list(result.dates()), [d + 1 for d in dates])
        self.assertAlmostEqual(result.values()[0], math.sqrt(garch.forecast(0.1, 0.1**2)))

        garch = ql.Garch11(series)
        self.assertEqual(garch.mode(), ql.Garch11.BestOfTwo)
        garch.calibrate(series, ql.LevenbergMarquardt(),
                        ql.EndCriteria(1000, 100, 1e-8, 1e-8, 1e-8))
        self.assertGreater(garch.omega(), 0.0)


if __name__ == "__main__":
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
