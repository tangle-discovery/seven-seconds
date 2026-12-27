"""Inner loops of knee/em.py, compiled once by numba and cached. Kept apart so that editing em.py does not recompile them."""
import numpy as np
import numba as nb
NB2, B2MAX = 4000, 9.0                                   # grid of the nu(B^2) table

# ---------------------------------------------------------------- numba kernels: assemble into a lower band, factor, solve
@nb.njit(cache=True)
def band_pattern(d, n):
    w = 0
    for e in range(d.shape[0]):
        for i in range(3):
            for j in range(3):
                if d[e, i] >= 0 and d[e, j] >= 0: w = max(w, abs(d[e, i] - d[e, j]))
    return w

@nb.njit(cache=True)
def assemble(A, d, sg, b, c, A2, itab, tabs, nulin, fm, f, bw, jac, K, R):
    """Residual R = K(A) A - f and, if jac, the lower band of the Jacobian in LAPACK form K[j, i-j]."""
    n = A.shape[0]
    for i in range(n): R[i] = -f[i]
    if jac:
        for i in range(K.shape[0]):
            for j in range(K.shape[1]): K[i, j] = 0.0
    db2 = B2MAX / NB2
    a = np.empty(3); g = np.empty(3)
    for e in range(d.shape[0]):
        for i in range(3): a[i] = A[d[e, i]] * sg[e, i] if d[e, i] >= 0 else 0.0
        bx = (a[0] * c[e, 0] + a[1] * c[e, 1] + a[2] * c[e, 2]) / A2[e]; by = -(a[0] * b[e, 0] + a[1] * b[e, 1] + a[2] * b[e, 2]) / A2[e]
        k = itab[e]
        if k < 0: nu = nulin[e]; dn = 0.0
        else:
            x = (bx * bx + by * by) / db2; i0 = int(x)
            if i0 >= NB2: nu = tabs[k, NB2]; dn = 0.0; nu = nu + (795774.7 - nu) * (1 - (NB2 / x)) ; 
            else: dn = (tabs[k, i0 + 1] - tabs[k, i0]); nu = tabs[k, i0] + dn * (x - i0); dn = dn / db2
        ar = A2[e] / 2
        for i in range(3): g[i] = (c[e, i] * bx - b[e, i] * by) / A2[e]
        for i in range(3):
            p = d[e, i]
            if p < 0: continue
            R[p] += sg[e, i] * (nu * ar * g[i] - fm[e, i])
            if jac:
                for j in range(3):
                    q = d[e, j]
                    if q < 0 or q > p: continue
                    K[q, p - q] += sg[e, i] * sg[e, j] * ar * (nu * (b[e, i] * b[e, j] + c[e, i] * c[e, j]) / (A2[e] * A2[e]) + 2 * dn * g[i] * g[j])
    t = 0.0
    for i in range(n): t += R[i] * R[i]
    return t ** 0.5

@nb.njit(cache=True)
def fields(A, d, sg, b, c, A2):
    B = np.empty((d.shape[0], 2))
    for e in range(d.shape[0]):
        x = y = 0.0
        for i in range(3):
            if d[e, i] >= 0: v = A[d[e, i]] * sg[e, i]; x += v * c[e, i]; y -= v * b[e, i]
        B[e, 0] = x / A2[e]; B[e, 1] = y / A2[e]
    return B

