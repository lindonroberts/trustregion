"""
Test global unconstrained TRS solver

Based on Dfopt tests
"""
from math import sqrt
import numpy as np
import unittest

import trustregion

class TestArcunc(unittest.TestCase):
    def runTest(self):
        thresh = 1e-4

        # Examples from [GRT2010]
        H = np.array([[1.0, 0.0, 4.0], [0.0, 2.0, 0.0], [4.0, 0.0, 3.0]])

        # [GRT2010] Test 1 (easy case)
        # From Python:
        # lambda1 ~ -2.1231056256176606
        # lambdaC ~ 2.69251003627
        delta = 1.0
        g = np.array([5.0, 0.0, 4.0])
        xtrue = np.array([-2.4827526, 0.0, 1.04189722])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # [GRT2010] Test 2 (hard case)
        # lambda1 ~ -2.1231056256176606
        # u1 ~ [-0.78820544, 0, 0.61541221]
        # xs ~ [ 0, -0.48507125, 0]
        # alpha ~ 2.0669502606240
        # Final solution is x = xs +/- alpha*u1
        delta = 1.0
        g = np.array([0.0, 2.0, 0.0])
        xtrue = np.array([-1.62918144, -0.48507125, 1.27202643])
        xtrue_alt = np.array([1.62918144, -0.48507125, -1.27202643])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(min(np.linalg.norm(x - xtrue), np.linalg.norm(x - xtrue_alt)), thresh, msg='Wrong x')

        # [GRT2010] Test 3 (almost hard case)
        # From Python:
        # lambda1 ~ -2.1231056256176606
        # lambda* ~ 2.123135399089764
        delta = 1.0
        g = np.array([0.0, 2.0, 0.0001])
        xtrue = np.array([1.62920031, -0.48506775, -1.27205329])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # trustregion Python package, test 1 (internal solution)
        # From Python:
        # lambda1 = 1 (convex H), so just need lambda* >= 0
        # lambda* ~ 1.13389616674691
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 2.0
        xtrue = np.array([-0.46862636, 0.0, -0.31909162])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # trustregion Python package, test 1b (internal solution with g=0)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([0.0, 0.0, 0.0])
        delta = 2.0;
        # From Python:
        # lambda1 = 1 (convex H), so just need lambda* >= 0
        # lambda* = 0 -> x=0
        xtrue = np.array([0.0, 0.0, 0.0])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # trustregion Python package, test 2 (boundary)
        # From Python:
        # lambda1 = 1 (H convex, lambda*>=0)
        # lambda* ~ 0.354813747274365
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        xtrue = np.array([-0.73810884, 0.0, -0.42466204])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # trustregion Python package, test 3 (boundary)
        # From Python:
        # lambda1 = -2
        # lambda* ~ 2.192501838535856
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        xtrue = np.array([-5.19475558, 0.0, -0.83857313])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')

        # trustregion Python package, test 4 (boundary) -- hard case
        # From Python:
        # lambda1 = -2
        # lambda* = 2 (hard case)
        # xs = [0, 0, -1]
        # u1 = [1, 0, 0]
        # alpha = -3.87298334623323
        # Final solution is x = xs +/- alpha*u1
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = 0.5
        xtrue = np.array([3.87298335, 0.0, -1.0])
        xtrue_alt = np.array([-3.87298335, 0.0, -1.0])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(min(np.linalg.norm(x - xtrue), np.linalg.norm(x - xtrue_alt)), thresh, msg='Wrong x')

        # trustregion Python package, test 5 (hard case)
        # From Python:
        # lambda1 = -2
        # lambda* = 2 (hard case)
        # xs = [0, 0, -1]
        # u1 = [1, 0, 0]
        # alpha = 1
        # Final solution is x = xs +/- alpha*u1
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = sqrt(2.0)
        xtrue = np.array([1.0, 0.0, -1.0])
        xtrue_alt = np.array([-1.0, 0.0, -1.0])
        x = trustregion.arcunc(delta, g, H)
        self.assertLessEqual(min(np.linalg.norm(x - xtrue), np.linalg.norm(x - xtrue_alt)), thresh, msg='Wrong x')
