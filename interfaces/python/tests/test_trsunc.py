"""
Test global unconstrained TRS solver

Based on Dfopt tests
"""
from math import sqrt
import numpy as np
import unittest

import trustregion
from utils import model_value, cauchy_pt

class TestTrsunc(unittest.TestCase):
    def runTest(self):
        thresh = 1e-4
        
        # Examples from [GRT2010]
        H = np.array([[1.0, 0.0, 4.0], [0.0, 2.0, 0.0], [4.0, 0.0, 3.0]])

        # [GRT2010] Test 1 (easy case)
        delta = 1.0
        g = np.array([5.0, 0.0, 4.0])
        xtrue = np.array([-1.0, 0.0, 0.0])
        lda_true = 4.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # [GRT2010] Test 2 (hard case)
        # lambda1 ~ -2.1231056256176606
        # u1 ~ [-0.78820544, 0, 0.61541221]
        # xs ~ [ 0, -0.48507125, 0]
        # alpha ~ 0.874474632195
        # Final solution is x = xs +/- alpha*u1
        delta = 1.0
        g = np.array([0.0, 2.0, 0.0])
        xtrue = np.array([-0.68926566, -0.48507125, 0.53816237])
        xtrue_alt = np.array([0.68926566, -0.48507125, -0.53816237])
        lda_true = 2.1231056256176606
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(min(np.linalg.norm(x - xtrue), np.linalg.norm(x - xtrue_alt)), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # [GRT2010] Test 3 (almost hard case)
        delta = 1.0;
        g = np.array([0.0, 2.0, 0.0001])
        xtrue = np.array([0.6892634, -0.48506297, -0.53817273])
        lda_true = 2.123176000326642
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 1 (internal solution)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 2.0
        xtrue = np.array([-1.0, 0.0, -0.5])
        lda_true = 0.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 1b (internal solution with g=0)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([0.0, 0.0, 0.0])
        delta = 2.0
        # From Python:
        # lambda1 = 1 (convex H), so just need lambda* >= 0
        # lambda* = 0 -> x=0
        xtrue = np.array([0.0, 0.0, 0.0])
        lda_true = 0.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 2 (boundary)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        xtrue = np.array([-1.0/3.0, 0.0, -0.25])
        lda_true = 2.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 3 (boundary)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        xtrue = np.array([-1.0 / 3.0, 0.0, -0.25])
        lda_true = 5.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 4 (boundary)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = 0.5
        xtrue = np.array([0.0, 0.0, -0.5])
        lda_true = 3.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(np.linalg.norm(x - xtrue), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # trustregion Python package, test 5 (hard case)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = sqrt(2.0)
        xtrue = np.array([1.0, 0.0, -1.0])
        xtrue_alt = np.array([-1.0, 0.0, -1.0])
        lda_true = 2.0
        x, lda = trustregion.trsunc(delta, g, H)
        self.assertLessEqual(min(np.linalg.norm(x - xtrue), np.linalg.norm(x - xtrue_alt)), thresh, msg='Wrong x')
        self.assertAlmostEqual(lda, lda_true, delta=thresh, msg='Wrong lda')

        # Problem with very large values (caused previous error)
        g = np.array([1.0296e+173, -2.26617e+173, -2.79781e+174])
        H = np.array([[5.148e+170, 5.14801e+170, -1.60668e+171], [5.14801e+170, -1.13308e+171, -1.99133e+171], [-1.60668e+171, -1.99133e+171, 1.00064e+172]])
        delta = 400.0
        scale = 1e-174  # rescaling factor to make g/H normal-sized
        x1, _ = trustregion.trsunc(delta, g, H)
        x2, _ = trustregion.trsunc(delta, scale * g, scale * H)
        self.assertLessEqual(np.linalg.norm(x1 - x2), thresh, msg='x1 and x2 do not match')



class TestTrsuncBadScaling(unittest.TestCase):
    def runTest(self):
        # Subproblem from SEMICON1 that caused a failure  -- g well-scaled but H very badly scaled
        delta = 63.2922
        g = np.array([-128671, -94059.8, 102617, -87752.5, -98971.5, -19126.5, 15831.4, -149.523, -205.713, 5293.21])
        H = np.array([[1.40796e+175, 2.21722e+174, 1.84797e+175, -8.77806e+174, -9.40041e+174, -5.50614e+174, 3.21359e+174, -2.82077e+171, 6.57743e+170, 1.61494e+174], 
                    [2.21722e+174, 1.20004e+174, 7.28227e+173, 4.44472e+173, -5.51812e+174, 1.37385e+174, -1.18719e+173, -1.93884e+169, 3.45443e+169, -8.0648e+172], 
                    [1.84797e+175, 7.28227e+173, 2.985e+175, -1.62059e+175, -1.98413e+174, -1.29734e+175, 5.82003e+174, -4.79167e+171, 1.04033e+171, 2.97859e+174], 
                    [-8.77806e+174, 4.44472e+173, -1.62059e+175, 9.39491e+174, -2.80824e+174, 8.24412e+174, -3.34495e+174, 2.67071e+171, -5.58294e+170, -1.72601e+174], 
                    [-9.40041e+174, -5.51812e+174, -1.98413e+174, -2.80824e+174, 2.54372e+175, -6.95798e+174, 8.1928e+173, -1.32623e+170, -1.11549e+170, 5.11313e+173], 
                    [-5.50614e+174, 1.37385e+174, -1.29734e+175, 8.24412e+174, -6.95798e+174, 8.05525e+174, -2.90224e+174, 2.22196e+171, -4.39043e+170, -1.51375e+174], 
                    [3.21359e+174, -1.18719e+173, 5.82003e+174, -3.34495e+174, 8.1928e+173, -2.90224e+174, 1.19225e+174, -9.55763e+170, 2.00818e+170, 6.14561e+173], 
                    [-2.82077e+171, -1.93884e+169, -4.79167e+171, 2.67071e+171, -1.32623e+170, 2.22196e+171, -9.55763e+170, 7.77226e+167, -1.66243e+167, -4.90783e+170], 
                    [6.57743e+170, 3.45443e+169, 1.04033e+171, -5.58294e+170, -1.11549e+170, -4.39043e+170, 2.00818e+170, -1.66243e+167, 3.63283e+166, 1.02621e+170], 
                    [1.61494e+174, -8.0648e+172, 2.97859e+174, -1.72601e+174, 5.11313e+173, -1.51375e+174, 6.14561e+173, -4.90783e+170, 1.02621e+170, 3.17101e+173]])

        scale = 1e-174  # rescaling factor to make H normal-sized
        x1, _ = trustregion.trsunc(delta, g, H)
        x2, _ = trustregion.trsunc(delta, scale * g, scale * H)
        self.assertLessEqual(np.linalg.norm(x1 - x2), 1e-6, msg='x1 and x2 do not match')
