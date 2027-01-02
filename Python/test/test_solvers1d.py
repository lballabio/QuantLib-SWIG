"""
 Copyright (C) 2000, 2001, 2002, 2003 RiskMap srl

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
import sys
import unittest
import QuantLib as ql


class Foo:
    def __call__(self, x):
        return x * x - 1.0

    def derivative(self, x):
        return 2.0 * x


class Solver1DTest(unittest.TestCase):
    def test_solve(self):
        "Testing 1-D solvers"
        for factory in [
            ql.Brent,
            ql.Bisection,
            ql.FalsePosition,
            ql.FiniteDifferenceNewtonSafe,
            ql.Ridder,
            ql.Secant,
        ]:
            solver = factory()
            for accuracy in [1.0e-4, 1.0e-6, 1.0e-8]:
                root = solver.solve(lambda x: x * x - 1.0, accuracy, 1.5, 0.1)
                if not (abs(root - 1.0) < accuracy):
                    self.fail(
                        """
%(factory)s
    solve():
    expected:         1.0
    calculated root:  %(root)g
    accuracy:         %(accuracy)s
                          """
                        % locals()
                    )
                root = solver.solve(lambda x: x * x - 1.0, accuracy, 1.5, 0.0, 1.0)
                if not (abs(root - 1.0) < accuracy):
                    self.fail(
                        """
%(factory)s
    bracketed solve():
    expected:         1.0
    calculated root:  %(root)g
    accuracy:         %(accuracy)s
                          """
                        % locals()
                    )
        for factory in [ql.Newton, ql.NewtonSafe]:
            solver = factory()
            for accuracy in [1.0e-4, 1.0e-6, 1.0e-8]:
                root = solver.solve(Foo(), accuracy, 1.5, 0.1)
                if not (abs(root - 1.0) < accuracy):
                    self.fail(
                        """
%(factory)s
    solve():
    expected:         1.0
    calculated root:  %(root)g
    accuracy:         %(accuracy)s
                          """
                        % locals()
                    )
                root = solver.solve(Foo(), accuracy, 1.5, 0.0, 1.0)
                if not (abs(root - 1.0) < accuracy):
                    self.fail(
                        """
%(factory)s
    bracketed solve():
    expected:         1.0
    calculated root:  %(root)g
    accuracy:         %(accuracy)s
                          """
                        % locals()
                    )

    def test_finite_difference_newton_safe_safeguard(self):
        "Testing FiniteDifferenceNewtonSafe convergence safeguard"
        # Flat/small-step case where default stopping stops prematurely while
        # the convergence safeguard certifies the root within accuracy.
        expected_fifth = (0.01 / 20.0) ** (1.0 / 5.0)
        accuracy = 0.001
        f_fifth = lambda x: 20.0 * x * x * x * x * x - 0.01

        solver = ql.FiniteDifferenceNewtonSafe()
        root_default = solver.solve(f_fifth, accuracy, 0.35, -1.75, 5.25)
        self.assertGreaterEqual(abs(root_default - expected_fifth), accuracy)

        solver.setConvergenceSafeguard(True)
        root = solver.solve(f_fifth, accuracy, 0.35, -1.75, 5.25)
        self.assertLess(abs(root - expected_fifth), accuracy)

        # Toggling the safeguard off restores the default mode.
        solver.setConvergenceSafeguard(False)
        root_smooth = solver.solve(lambda x: x * x - 1.0, 1.0e-8, 1.5, 0.1)
        self.assertLess(abs(root_smooth - 1.0), 1.0e-8)

        # Steep residual reduction / locally flat region near zero.
        expected_res = 0.05

        def f_steep(x):
            return (
                1000.0 * (x * x * x - expected_res**3)
                + (x - expected_res)
                + 0.6 * (math.tanh(10000.0 * x) - math.tanh(10000.0 * expected_res))
            )

        root_steep_default = solver.solve(f_steep, 0.001, 0.0, -1.0, 5.0)
        self.assertGreaterEqual(abs(root_steep_default - expected_res), 0.001)

        solver.setConvergenceSafeguard(True)
        root_res = solver.solve(f_steep, 0.001, 0.0, -1.0, 5.0)
        self.assertLess(abs(root_res - expected_res), 0.001)

        # Discontinuous sign-changing function (both step and bracketed overloads).
        def f_discontinuous(x):
            return (-2.0 - x) if x < 0.5 else (x + 1.0)

        root_disc_step = solver.solve(f_discontinuous, 1.0e-6, 0.4, 0.2)
        self.assertLess(abs(root_disc_step - 0.5), 1.0e-6)
        root_disc_bracket = solver.solve(f_discontinuous, 1.0e-6, 0.2, -1.0, 2.0)
        self.assertLess(abs(root_disc_bracket - 0.5), 1.0e-6)

        # Domain bounds are inherited from Solver1D.
        solver.setLowerBound(0.0)
        root_bounded = solver.solve(lambda x: x * x - 1.0, 1.0e-8, 0.5, 0.25)
        self.assertLess(abs(root_bounded - 1.0), 1.0e-8)

    def test_finite_difference_newton_safe_evaluation_limits(self):
        "Testing FiniteDifferenceNewtonSafe evaluation limits and certification"
        # Budget exhaustion in safeguarded mode must respect maxEvaluations.
        for budget in range(2, 7):
            calls = 0

            def f_budget(x):
                nonlocal calls
                calls += 1
                return 20.0 * x * x * x * x * x - 0.01

            solver = ql.FiniteDifferenceNewtonSafe()
            solver.setConvergenceSafeguard(True)
            solver.setMaxEvaluations(budget)
            with self.assertRaisesRegex(
                RuntimeError, "maximum number of function evaluations"
            ):
                solver.solve(f_budget, 0.001, 0.35, -1.75, 5.25)
            self.assertEqual(calls, budget)

        # Cases that converge exactly on the final permitted evaluation.
        cases = [
            (0.01, 0.9999, 0.999, 1.001, 3),
            (1.0e-8, 1.0, 0.0, 2.0, 3),
            (0.1, 1.1, 0.0, 2.0, 5),
        ]
        for accuracy, guess, x_min, x_max, budget in cases:
            calls = 0
            last = None

            def f_exact(x):
                nonlocal calls, last
                calls += 1
                last = x
                return x * x - 1.0

            solver = ql.FiniteDifferenceNewtonSafe()
            solver.setConvergenceSafeguard(True)
            solver.setMaxEvaluations(budget)
            root = solver.solve(f_exact, accuracy, guess, x_min, x_max)
            self.assertLess(abs(root - 1.0), accuracy)
            self.assertLessEqual(abs(root - last), 2.0 * sys.float_info.epsilon)
            self.assertEqual(calls, budget)

        # Probe certification failure when rounding collapses the probe to root.
        eps = sys.float_info.epsilon
        guess = 65536.0
        calls = 0

        def f_rounded(x):
            nonlocal calls
            calls += 1
            return (x - guess) - 0.5 * eps

        solver = ql.FiniteDifferenceNewtonSafe()
        solver.setConvergenceSafeguard(True)
        with self.assertRaisesRegex(
            RuntimeError, "root could not be certified within the requested accuracy"
        ):
            solver.solve(f_rounded, eps, guess, guess - 1.0, guess + 1.0)
        self.assertEqual(calls, 4)


if __name__ == "__main__":
    print("testing QuantLib", ql.__version__)
    unittest.main(verbosity=2)
