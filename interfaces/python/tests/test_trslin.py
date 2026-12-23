"""
Test linearly constrained TRS solver

Based on Dfopt tests
"""
from math import sqrt
import numpy as np
import unittest

import trustregion
from utils import model_value, cauchy_pt, cauchy_pt_box, bounds_to_linear_cons

class TestTrslin(unittest.TestCase):
    def runTest(self):
        benchmark_thresh = 1e-4  # for decrease against benchmark points (not Cauchy points)
        feasibility_thresh = 1e-14
        
        # Start by running all bound-constrained tests

        # Unconstrained, internal solution
        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        xopt = np.array([1.0, 1.0, 1.0])  # trying nonzero, since bounds inactive
        sl = np.array([-1e20, -1e20, -1e20])
        su = np.array([1e20, 1e20, 1e20])
        # d_true = np.array([-1.0, 0.0, -0.5])
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt(g, H, Delta)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt_box(g, H, Delta, sl_xopt, su_xopt)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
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
        A, b = bounds_to_linear_cons(xopt, sl, su)
        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        # true_min = model_value(g, H, d_true)
        d_cauchy, cauchy_min, _ = cauchy_pt_box(g, H, Delta, sl_xopt, su_xopt)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve Cauchy decrease')
        self.assertTrue(np.all(xopt + d <= su + feasibility_thresh), msg='Upper bounds violated')
        self.assertTrue(np.all(xopt + d >= sl - feasibility_thresh), msg='Lower bounds violated')

        ################/
        # Proper linear constrained tests
        ################/

        # Linear constraints - just checking decrease against previously found points

        g = np.array([1.0, 0.0, 1.0])
        H = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]])
        Delta = 2.0
        xopt = np.array([1.0, 1.0, 1.0])  # trying nonzero (since bounds active)
        sl_xopt = np.array([-0.5, -10.0, -10.0])
        su_xopt = np.array([10.0, 10.0, 10.0])
        d_true = np.array([1.0, 0.0, -0.5])

        sl = xopt + sl_xopt
        su = xopt + su_xopt
        A, b = bounds_to_linear_cons(xopt, sl, su)

        # Replace final constraint xopt[2] + s[2] >= -10 (unused) with a constraint forcing the 
        # bound constraint solution s=[-0.5, 0, -0.5] to not be valid
        # Use -e * (xopt + s) <= -3, so since e * xopt = 3 this means s[0] + s[1] + s[2] >= 0
        A[-1, :] = -1.0
        b[-1] = -3.0

        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        d_cauchy = np.array([-0.25, 0.375, -0.125])  # benchmark from earlier solver
        cauchy_min = model_value(g, H, d_cauchy)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve benchmark decrease')
        self.assertTrue(np.all(A @ (xopt + d) <= b + feasibility_thresh), msg='Linear constraints violated')

        # Same again, but add another linear constraint
        # Above gets solution s = [-0.25, 0.375, -0.125] or xopt + s = [-0.75, 1.375, 0.875]
        # Replace unused xopt[2] + s[2] <= 10 constraint with something useful: s[0] >= -0.1 or -e1 * (xopt + s) <= -0.9
        A[-2, :] = np.array([-1.0, 0.0, 0.0])
        b[-2] = -0.9

        d = trustregion.trslin(Delta, g, H, A, b, xopt)
        est_min = model_value(g, H, d)
        d_cauchy = np.array([-0.0978949, 0.298947, -0.201053])  # benchmark from earlier solver
        cauchy_min = model_value(g, H, d_cauchy)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve benchmark decrease')
        self.assertTrue(np.all(A @ (xopt + d) <= b + feasibility_thresh), msg='Linear constraints violated')

        # Step calculation from CUTEst problem AVGASA that had a bug in trslin
        n = 8;
        m = 26  # 16 bounds + 10 linear constraints

        A2 = np.zeros((m, n), dtype=float)
        b2 = np.zeros((m,), dtype=float)
        
        # Fill bounds
        for i in range(n):
            # Fill rows 2*i and 2*i+1
            A2[2 * i, i] = 1.0
            b2[2 * i] = 1.0;  # x[i] <= 1

            A2[2 * i + 1, i] = -1.0
            b2[2 * i + 1] = 0.0;  # x[i] >= 0

        # Fill linear constraints based on original testing code
        row_idx = 16;
        A2[row_idx, 0] = 1.0; A2[row_idx, 1] = 1.0; b2[row_idx] = 1.0;
        row_idx += 1
        A2[row_idx, 2] = 1.0; A2[row_idx, 3] = 1.0; b2[row_idx] = 1.0;
        row_idx += 1
        A2[row_idx, 4] = 1.0; A2[row_idx, 5] = 1.0; b2[row_idx] = 1.0;
        row_idx += 1
        A2[row_idx, 6] = 1.0; A2[row_idx, 7] = 1.0; b2[row_idx] = 1.0;
        row_idx += 1
        A2[row_idx, 0] = 1.0; A2[row_idx, 2] = 1.0; A2[row_idx, 4] = 1.0; A2[row_idx, 6] = 1.0; b2[row_idx] = 2.0;
        row_idx += 1
        A2[row_idx, 1] = 1.0; A2[row_idx, 3] = 1.0; A2[row_idx, 5] = 1.0; A2[row_idx, 7] = 1.0; b2[row_idx] = 2.0;
        row_idx += 1
        A2[row_idx, 0] = -2.0; A2[row_idx, 2] = -1.0; A2[row_idx, 4] = 0.0; A2[row_idx, 6] = 1.0; b2[row_idx] = 0.0;
        row_idx += 1
        A2[row_idx, 0] = -5.0; A2[row_idx, 2] = -3.0; A2[row_idx, 4] = 3.0; A2[row_idx, 6] = 1.0; b2[row_idx] = 0.0;
        row_idx += 1
        A2[row_idx, 1] = -1.0; A2[row_idx, 3] = 1.0; A2[row_idx, 5] = 3.0; A2[row_idx, 7] = 5.0; b2[row_idx] = 0.0;
        row_idx += 1
        A2[row_idx, 1] = -1.0; A2[row_idx, 3] = 0.0; A2[row_idx, 5] = 3.0; A2[row_idx, 7] = 2.0; b2[row_idx] = 0.0;
        row_idx += 1

        # Current model
        g2 = np.array([-1.08335324975492, 1.08335324975492, -0.0226356548440887, -1.44143078181192, 
                       -0.106348056215903, -2.52081847594256, 0.0571182224214589, -4.41977201067409])

        # vectorized H2
        H2vec = np.zeros((n * n,), dtype=float)
        H2vec[0] = 4.30161385681608; H2vec[1] = -1.57807665860558; H2vec[2] = 0.767120597933266; H2vec[3] = -0.81095606067231; H2vec[4] = 0.942462448889442; H2vec[5] = 0.21917731369522; H2vec[6] = 0.416436896020915; H2vec[7] = -0.284930507803785;
        H2vec[8] = -1.57807665860558; H2vec[9] = 4.30161385681608; H2vec[10] = -0.767120597933267; H2vec[11] = 0.81095606067231; H2vec[12] = -0.942462448889442; H2vec[13] = -0.21917731369522; H2vec[14] = -0.416436896020915; H2vec[15] = 0.284930507803785;
        H2vec[16] = 0.767120597933267; H2vec[17] = -0.767120597933267; H2vec[18] = 1.69684753979211; H2vec[19] = -0.394214751715707; H2vec[20] = 0.458141468210146; H2vec[21] = 0.106544527490732; H2vec[22] = 0.20243460223239; H2vec[23] = -0.138507885737951;
        H2vec[24] = -0.810956060672309; H2vec[25] = 0.81095606067231; H2vec[26] = -0.394214751715706; H2vec[27] = -0.982854195679349; H2vec[28] = -0.484320980679297; H2vec[29] = -0.112632786204488; H2vec[30] = -0.214002293788526; H2vec[31] = 0.146422622065834;
        H2vec[32] = 0.942462448889442; H2vec[33] = -0.942462448889442; H2vec[34] = 0.458141468210146; H2vec[35] = -0.484320980679297; H2vec[36] = 2.18941645590691; H2vec[37] = 0.130897562345757; H2vec[38] = 0.248705368456936; H2vec[39] = -0.170166831049483;
        H2vec[40] = 0.21917731369522; H2vec[41] = -0.21917731369522; H2vec[42] = 0.106544527490732; H2vec[43] = -0.112632786204488; H2vec[44] = 0.130897562345757; H2vec[45] = 0.408710348875797; H2vec[46] = 0.057838457780683; H2vec[47] = -0.0395736816394148;
        H2vec[48] = 0.416436896020915; H2vec[49] = -0.416436896020915; H2vec[50] = 0.20243460223239; H2vec[51] = -0.214002293788526; H2vec[52] = 0.248705368456936; H2vec[53] = 0.057838457780683; H2vec[54] = 0.828604274866622; H2vec[55] = -0.0751899951148876;
        H2vec[56] = -0.284930507803785; H2vec[57] = 0.284930507803785; H2vec[58] = -0.138507885737951; H2vec[59] = 0.146422622065834; H2vec[60] = -0.170166831049483; H2vec[61] = -0.0395736816394148; H2vec[62] = -0.0751899951148876; H2vec[63] = -0.44030398576788;

        H2 = H2vec.reshape((n,n))

        xbase2 = np.array([0.138860559257352, 0.861139440742648, 0.359168327416768, 0.506022053873702, 
                          0.326978230826315, 0.0311909506905052, 0.423548520597675, 0.052308906959486])

        Delta = 0.5
        d2 = trustregion.trslin(Delta, g2, H2, A2, b2, xbase2)
        est_min = model_value(g, H, d2)
        d2_cauchy = np.array([0.0932167, -0.0932167, -0.127091, 0.261901, 0.0602592, -0.031191, -0.0845963, -0.0523089])  # benchmark from earlier solver
        cauchy_min = model_value(g2, H2, d2_cauchy)
        self.assertLessEqual(np.linalg.norm(d), Delta + feasibility_thresh, msg='Infeasible step')
        self.assertLessEqual(est_min, cauchy_min + benchmark_thresh, msg='Did not achieve benchmark decrease')
        self.assertTrue(np.all(A @ (xopt + d) <= b + feasibility_thresh), msg='Linear constraints violated')
