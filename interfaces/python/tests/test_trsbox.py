"""
Test approximate bound-constrained TRS solver

Based on unit tests from
https://github.com/lindonroberts/trust-region/blob/master/trustregion/tests/test_interface.py
"""

from math import sqrt
import numpy as np
import unittest

import trustregion
from utils import BALL_EPS, model_value, cauchy_pt, cauchy_pt_box


class TestConInternal(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        sl = np.array([-0.5, -10.0, -10.0])
        su = np.array([10.0, 10.0, 10.0])
        xopt = np.zeros(sl.shape)
        d, crvmin = trustregion.trsbox(Delta, g, H, sl=sl, su=su, xopt=xopt)
        true_d = np.array([-1.0, 0.0, -0.5])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer for internal minimum?
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt_box(g, H, Delta, sl, su)
        # print(s_cauchy)
        # print(d)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        # print(crvmin)
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(d - sl) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(d - su) <= 0.0, msg='Upper bound violated')


class TestConBdry(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 5.0 / 12.0
        sl = np.array([-0.3, -0.01, -0.1])
        su = np.array([10.0, 1.0, 10.0])
        xopt = np.zeros(sl.shape)
        d, crvmin = trustregion.trsbox(Delta, g, H, sl=sl, su=su, xopt=xopt)
        true_d = np.array([-1.0 / 3.0, 0.0, -0.25])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt_box(g, H, Delta, sl, su)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        # print(crvmin)
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        # self.assertAlmostEqual(crvmin, crvmin_cauchy, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(d - sl) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(d - su) <= 0.0, msg='Upper bound violated')


class TestLinear(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, -1.0])
        a = np.array([-2.0, -2.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        delta = 2.0
        H = np.zeros((len(g), len(g)))
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([-sqrt(2.0), sqrt(2.0)])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinear2(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, -1.0])
        a = np.array([-2.0, -2.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([-2.0, 2.0])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinearOldBug(unittest.TestCase):
    def runTest(self):
        g = np.array([-1.0, -1.0])
        a = np.array([-2.0, -2.0])
        b = np.array([0.1, 0.9])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = sqrt(2.0)
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = b
        # print(x)
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinearOldBug2(unittest.TestCase):
    def runTest(self):
        g = np.array([-1.0, -1.0, -1.0])
        a = np.array([-2.0, -2.0, -2.0])
        b = np.array([0.9, 0.1, 5.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = sqrt(3.0)
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([0.9, 0.1, sqrt(3.0 - 0.81 - 0.01)])
        # print(x)
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinear2WithZeros(unittest.TestCase):
    def runTest(self):
        g = np.array([0.0, -1.0])
        a = np.array([-2.0, -2.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([0.0, 2.0])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinear2WithAlmostZeros(unittest.TestCase):
    def runTest(self):
        g = np.array([1e-15, -1.0])
        a = np.array([-2.0, -2.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([0.0, 2.0])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestLinear2WithAlmostZeros2(unittest.TestCase):
    def runTest(self):
        g = np.array([1e-15, 0.0])
        a = np.array([-2.0, -2.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        # Since objective is essentially zero, will accept any x within the defined region
        self.assertTrue(np.linalg.norm(x) <= delta+BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestZero(unittest.TestCase):
    def runTest(self):
        n = 5
        g = np.ones((n,))
        sl = np.zeros((n,))
        su = np.zeros((n,))
        xopt = np.zeros(sl.shape)
        H = np.zeros((len(g), len(g)))
        delta = 1.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=sl, su=su, xopt=xopt)
        self.assertAlmostEqual(np.linalg.norm(x), 0.0, msg='Nonzero step')


class TestZero2(unittest.TestCase):
    def runTest(self):
        n = 5
        g = np.ones((n,))
        sl = -np.ones((n,))
        su = np.ones((n,))
        xopt = np.zeros(sl.shape)
        H = np.zeros((len(g), len(g)))
        delta = 0.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=sl, su=su, xopt=xopt)
        self.assertAlmostEqual(np.linalg.norm(x), 0.0, msg='Nonzero step')


class TestOneSided(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, 1.0])
        a = np.array([0.0, 0.0])
        b = np.array([1.0, 2.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([0.0, 0.0])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta + BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestOneSided2(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, -1.0])
        a = np.array([0.0, -1.0])
        b = np.array([1.0, 0.0])
        xopt = np.zeros(a.shape)
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin = trustregion.trsbox(delta, g, H, sl=a, su=b, xopt=xopt)
        xtrue = np.array([0.0, 0.0])
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        self.assertTrue(np.linalg.norm(x) <= delta + BALL_EPS, msg='Ball constraint violated')
        self.assertTrue(np.max(x - a) >= 0.0, msg='Lower bound violated')
        self.assertTrue(np.max(x - b) <= 0.0, msg='Upper bound violated')


class TestTrsbox(unittest.TestCase):
    def runTest(self):
        # Test for trsbox taken from Py-BOBYQA
        feasibility_thresh = 1e-14

        # Unconstrained, internal solution
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        xopt = np.array([1.0, 1.0, 1.0])  # trying nonzero, since bounds inactive
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([-1.0, 0.0, -0.5])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Unconstrained, boundary solution
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 5.0 / 12.0
        xopt = np.array([0.0, 0.0, 0.0])
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([-1.0 / 3.0, 0.0, -0.25])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Unconstrained, boundary 2
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = 5.0 / 12.0
        xopt = np.array([0.0, 0.0, 0.0])
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([-1.0 / 3.0, 0.0, -0.25])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Unconstrained boundary 3
        g = np.array([0.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = 0.5
        xopt = np.array([0.0, 0.0, 0.0])
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([0.0, 0.0, -0.5])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Unconstrained, hard case
        g = np.array([0.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = sqrt(2.0)
        xopt = np.array([0.0, 0.0, 0.0])
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([1.0, 0.0, -1.0])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Bound constraints, internal
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        xopt = np.array([1.0, 1.0, 1.0])  # trying nonzero (since bounds active)
        sl_xopt = np.array([-0.5, -10.0, -10.0])  # sl - xopt
        su_xopt = np.array([10.0, 10.0, 10.0])  # su - xopt
        d_true = np.array([1.0, 0.0, -0.5])
        sl = xopt + sl_xopt
        su = xopt + su_xopt
        # d_true = np.array([1.0, 0.0, -1.0])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt_box(g, H, Delta, sl_xopt, su_xopt)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        # Bound constraints
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 5.0 / 12.0
        xopt = np.array([0.0, 0.0, 0.0])
        sl_xopt = np.array([-0.3, -0.01, -0.1])
        su_xopt = np.array([10.0, 1.0, 10.0])
        d_true = np.array([-1.0 / 3.0, 0.0, -0.25])
        sl = xopt + sl_xopt
        su = xopt + su_xopt
        # d_true = np.array([1.0, 0.0, -1.0])
        d, crvmin = trustregion.trsbox(Delta, g, H, sl, su, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt_box(g, H, Delta, sl_xopt, su_xopt)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')
