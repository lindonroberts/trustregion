"""
Test approximate unconstrained TRS solver

Based on unit tests from
https://github.com/lindonroberts/trust-region/blob/master/trustregion/tests/test_interface.py
"""

from math import sqrt
import numpy as np
import unittest

import trustregion
from utils import BALL_EPS, model_value, cauchy_pt


class TestUncInternal(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        d, crvmin, info = trustregion.trsapp(Delta, g, H)
        true_d = np.array([-1.0, 0.0, -0.5])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer for internal minimum?
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt(g, H, Delta)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        #self.assertEqual(info, 0, msg='Wrong info')
        # print(crvmin)
        self.assertAlmostEqual(crvmin, 1.2, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta + BALL_EPS, msg='Ball constraint violated')


class TestUncBdry(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 5.0 / 12.0
        d, crvmin, info = trustregion.trsapp(Delta, g, H)
        true_d = np.array([-1.0 / 3.0, 0.0, -0.25])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt(g, H, Delta)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        #self.assertEqual(info, 0, msg='Wrong info')
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')


class TestUncBdry2(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = 5.0 / 12.0
        d, crvmin, info = trustregion.trsapp(Delta, g, H)
        true_d = np.array([-1.0 / 3.0, 0.0, -0.25])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt(g, H, Delta)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        #self.assertEqual(info, 0, msg='Wrong info')
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')


class TestUncBdry3(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([0.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = 0.5
        d, crvmin, info = trustregion.trsapp(Delta, g, H)
        true_d = np.array([0.0, 0.0, -0.5])
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt(g, H, Delta)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        #self.assertEqual(info, 0, msg='Wrong info')
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        # self.assertAlmostEqual(crvmin, crvmin_cauchy, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')


class TestUncHard(unittest.TestCase):
    def runTest(self):
        n = 3
        g = np.array([0.0, 0.0, 1.0])
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        Delta = sqrt(2.0)
        d, crvmin, info = trustregion.trsapp(Delta, g, H)
        true_d = np.array([1.0, 0.0, -1.0])  # non-unique solution
        est_min = model_value(g, H, d)
        true_min = model_value(g, H, true_d)
        # Hope to get actual correct answer
        # self.assertTrue(np.all(d == true_d), msg='Wrong answer')
        # self.assertAlmostEqual(est_min, true_min, msg='Wrong min value')
        s_cauchy, red_cauchy, crvmin_cauchy = cauchy_pt(g, H, Delta)
        self.assertTrue(est_min <= red_cauchy, msg='Cauchy reduction not achieved')
        #self.assertEqual(info, 0, msg='Wrong info')
        self.assertAlmostEqual(crvmin, 0.0, msg='Wrong crvmin')
        self.assertTrue(np.linalg.norm(d) <= Delta+BALL_EPS, msg='Ball constraint violated')



class TestAnalytic(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, -1.0])
        H = np.zeros((len(g), len(g)))
        delta = 5.0
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        xtrue = -delta * g / np.linalg.norm(g)
        self.assertTrue(np.max(np.abs(x - xtrue)) < 1e-10, msg='Wrong step')
        #self.assertEqual(info, 0, msg='Wrong info')
        self.assertTrue(np.linalg.norm(x) <= delta + BALL_EPS, msg='Ball constraint violated')


class TestTypeErrors(unittest.TestCase):
    def runTest(self):
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        sl = np.array([-0.5, -10.0, -10.0])
        su = np.array([10.0, 10.0, 10.0])
        self.assertRaises(ValueError, trustregion.solve, Delta, 'abc', H)
        self.assertRaises(ValueError, trustregion.solve, Delta, g, 'abc')
        self.assertRaises(ValueError, trustregion.solve, None, g, H)
        self.assertRaises(ValueError, trustregion.solve, Delta, g, H, sl='abc', su=su)
        self.assertRaises(ValueError, trustregion.solve, Delta, g, H, sl=sl, su='abc')
        # Need both or neither box bounds
        self.assertRaises(ValueError, trustregion.solve, Delta, g, H, sl=None, su=su)
        self.assertRaises(ValueError, trustregion.solve, Delta, g, H, sl=sl, su=None)


class TestDimensionErrors(unittest.TestCase):
    def runTest(self):
        # Where all vector/matrix inputs have wrong dimension or shape
        g = np.array([1.0, 0.0])
        H1 = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        H2 = np.eye(2)
        H3 = np.zeros((2,3))
        H4 = np.zeros((3, 2))
        sl1 = -np.arange(5)
        sl2 = -np.ones((2,))
        su1 = np.arange(5)
        su2 = np.ones((2,))
        delta = 1.0
        self.assertRaises(ValueError, trustregion.solve, g, H1, delta)
        self.assertRaises(ValueError, trustregion.solve, g, H3, delta)
        self.assertRaises(ValueError, trustregion.solve, g, H4, delta)
        self.assertRaises(ValueError, trustregion.solve, g, H2, delta, sl=sl1, su=su2)
        self.assertRaises(ValueError, trustregion.solve, g, H2, delta, sl=sl2, su=su1)


class TestNumberErrors(unittest.TestCase):
    def runTest(self):
        # Where values are dodgy
        g = np.array([1.0, 0.0])
        H1 = np.eye(2)
        H2 = np.eye(2); H2[1,0] = -1.0  # non-symmetric
        H3 = np.eye(2, dtype=complex); H3[0,0] = 1.0+1j  # complex
        delta1 = -1.0
        delta2 = 1.0
        sl1 = np.array([-1.0, 0.01])
        sl2 = -np.ones((2,))
        su1 = np.array([-0.001, 1.0])
        su2 = np.ones((2,))
        self.assertRaises(ValueError, trustregion.solve, delta1, g, H1)
        self.assertRaises(ValueError, trustregion.solve, delta2, g, H2)
        self.assertRaises(ValueError, trustregion.solve, delta2, g, H3)
        self.assertRaises(ValueError, trustregion.solve, delta2, g, H1, sl=sl1, su=su2)
        self.assertRaises(ValueError, trustregion.solve, delta2, g, H1, sl=sl2, su=su1)

class TestTrsapp(unittest.TestCase):
    def runTest(self):
        feasibility_thresh = 1e-14

        # Examples from [GRT2010]
        H = np.array([[1.0, 0.0, 4.0], [0.0, 2.0, 0.0], [4.0, 0.0, 3.0]])

        # [GRT2010] Test 1 (easy case)
        delta = 1.0
        g = np.array([5.0, 0.0, 4.0])
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # [GRT2010] Test 2 (hard case)
        # lambda1 ~ -2.1231056256176606
        # u1 ~ [-0.78820544, 0, 0.61541221]
        # xs ~ [ 0, -0.48507125, 0]
        # alpha ~ 0.874474632195
        # Final solution is x = xs +/- alpha*u1
        delta = 1.0;
        g = np.array([0.0, 2.0, 0.0])
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # [GRT2010] Test 3 (almost hard case)
        delta = 1.0;
        g = np.array([0.0, 2.0, 0.0001])
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 1 (internal solution)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 2.0
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 1b (internal solution with g=0)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([0.0, 0.0, 0.0])
        delta = 2.0;
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 2 (boundary)
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 3 (boundary)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([1.0, 0.0, 1.0])
        delta = 5.0 / 12.0
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 4 (boundary)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = 0.5
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # trustregion Python package, test 5 (hard case)
        H = np.array([[-2.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
        g = np.array([0.0, 0.0, 1.0])
        delta = sqrt(2.0)
        x, crvmin, info = trustregion.trsapp(delta, g, H)
        est_min = model_value(g, H, x)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, delta)
        self.assertLessEqual(np.linalg.norm(x), delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min, msg='Did not achieve Cauchy decrease')

        # Problem with very large values (caused previous error)
        g = np.array([1.0296e+173, -2.26617e+173, -2.79781e+174])
        H = np.array([[5.148e+170, 5.14801e+170, -1.60668e+171], [5.14801e+170, -1.13308e+171, -1.99133e+171], [-1.60668e+171, -1.99133e+171, 1.00064e+172]])
        delta = 400.0
        scale = 1e-174  # rescaling factor to make g/H normal-sized
        x1, _, _ = trustregion.trsapp(delta, g, H)
        x2, _, _ = trustregion.trsapp(delta, scale * g, scale * H)
        self.assertLessEqual(np.linalg.norm(x1 - x2), 1e-6, msg='x1 and x2 do not match')
