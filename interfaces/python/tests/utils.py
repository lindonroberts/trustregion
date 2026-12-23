"""
Generic useful functions and constants for unit tests
"""
import numpy as np

__all__ = ['BALL_EPS', 'model_value', 'cauchy_pt', 'cauchy_pt_box', 'bounds_to_linear_cons']

BALL_EPS=1e-12

def model_value(g, H, s):
    return np.dot(g, s) + 0.5*np.dot(s, H.dot(s))


def cauchy_pt(g, hess, delta):
    # General expression for the Cauchy point
    crv = np.dot(g, hess.dot(g))
    gnorm = np.linalg.norm(g)
    if crv <= 0.0:
        alpha = delta / gnorm
    else:
        alpha = min(delta / gnorm, gnorm**2 / crv)
    s = -alpha * g
    red = model_value(g, hess, s)
    crvmin = np.dot(s, hess.dot(s)) / np.dot(s, s)
    if crvmin < 0.0:
        crvmin = -1.0
    return s, red, crvmin


def cauchy_pt_box(g, hess, delta, lower, upper):
    # General expression for the Cauchy point, lower <= s <= upper
    crv = np.dot(g, hess.dot(g))
    gnorm = np.linalg.norm(g)
    if crv <= 0.0:
        alpha = delta / gnorm
    else:
        alpha = min(delta / gnorm, gnorm**2 / crv)
    # print("alpha = %g" % alpha)
    # Then cap with bounds:
    for i in range(len(g)):
        if g[i] > 0:  # s[i] negative, will hit lower
            alpha = min(alpha, -lower[i] / g[i])
        elif g[i] < 0:  # s[i] positive, will hit upper
            alpha = min(alpha, -upper[i] / g[i])
        # print("alpha = %g after i=%g" % (alpha, i))
    s = -alpha * g
    red = model_value(g, hess, s)
    crvmin = np.dot(s, hess.dot(s)) / np.dot(s, s)
    if crvmin < 0.0:
        crvmin = -1.0
    return s, red, crvmin

def bounds_to_linear_cons(xopt, sl, su):
    # Convert bounds sl <= xopt + x <= su to m=2n linear inequalities A*(xopt + x) <= b
    # as required for testing TRSLIN
    n = len(xopt)
    m = 2 * n
    A = np.zeros((m, n), dtype=float)
    b = np.zeros((m,), dtype=float)

    for i in range(n):
        # xopt[i] + x[i] <= su[i] --> ei * (x + xopt) <= su[i]
        A[2 * i, i] = 1.0
        b[2 * i] = su[i]

        # sl[i] <= xopt[i] + x[i] --> ei * (x + xopt) >= sl[i] --> (-ei) * (xopt + x) <= -sl[i]
        A[2 * i + 1, i] = -1.0
        b[2 * i + 1] = -sl[i]

    return A, b