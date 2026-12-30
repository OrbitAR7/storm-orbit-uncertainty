"""Accelerations and a fixed-step order-8 Runge-Kutta integrator."""
import gzip, numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as dc

GM = 3.986004415e14; RE = 6378136.3; OMEGA = 7.292115e-5
GM_SUN = 1.32712440018e20; GM_MOON = 4.9028e12; AU = 149597870700.0; C_LIGHT = 299792458.0
K2 = 0.3019
S = 12
A8 = np.array(dc.A[:S, :S]); B8 = np.array(dc.B); C8 = np.array(dc.C[:S])


def read_field(path, nmax):
    C = np.zeros((nmax + 1, nmax + 1)); Sn = np.zeros_like(C); C[0, 0] = 1
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('GRCOF2'):
                p = line.split(); n, m = int(p[1]), int(p[2])
                if 2 <= n <= nmax: C[n, m] = float(p[3]); Sn[n, m] = float(p[4])
    C[2, 0] += 4.4228e-8 * 0.31460 * K2      # the tide below already holds the permanent part
    return C, Sn


def factors(nmax):
    N = nmax + 2
    a = np.zeros((N, N)); b = np.zeros((N, N)); d = np.zeros(N)
    for m in range(N):
        if m == 1: d[m] = np.sqrt(3.0)
        elif m > 1: d[m] = np.sqrt((2 * m + 1) / (2 * m))
        for n in range(m + 1, N):
            a[n, m] = np.sqrt((2 * n - 1) * (2 * n + 1) / ((n - m) * (n + m)))
            if n > m + 1: b[n, m] = np.sqrt((2 * n + 1) * (n + m - 1) * (n - m - 1) / ((2 * n - 3) * (n - m) * (n + m)))
    up = np.zeros((nmax + 1, nmax + 1)); dn = np.zeros_like(up); eq = np.zeros_like(up)
    for n in range(nmax + 1):
        g = (2 * n + 1) / (2 * n + 3)
        for m in range(n + 1):
            up[n, m] = np.sqrt((0.5 if m == 0 else 1.0) * g * (n + m + 1) * (n + m + 2))
            if m > 0: dn[n, m] = np.sqrt((2.0 if m == 1 else 1.0) * g * (n - m + 1) * (n - m + 2))
            eq[n, m] = np.sqrt(g * (n + m + 1) * (n - m + 1))
    return a, b, d, up, dn, eq


@njit(cache=True, fastmath=True)
def gravity(p, C, Sn, nmax, a, b, d, up, dn, eq, V, W):
    x, y, z = p; r2 = x * x + y * y + z * z
    q = RE / r2; xq, yq, zq = x * q, y * q, z * q; rr = RE * q
    V[0, 0] = RE / np.sqrt(r2); W[0, 0] = 0.0
    N = nmax + 1
    for m in range(N + 1):
        if m > 0:
            V[m, m] = d[m] * (xq * V[m-1, m-1] - yq * W[m-1, m-1]); W[m, m] = d[m] * (xq * W[m-1, m-1] + yq * V[m-1, m-1])
        if m + 1 <= N:
            V[m+1, m] = a[m+1, m] * zq * V[m, m]; W[m+1, m] = a[m+1, m] * zq * W[m, m]
        for n in range(m + 2, N + 1):
            V[n, m] = a[n, m] * zq * V[n-1, m] - b[n, m] * rr * V[n-2, m]
            W[n, m] = a[n, m] * zq * W[n-1, m] - b[n, m] * rr * W[n-2, m]
    ax = ay = az = 0.0
    for n in range(nmax + 1):
        c = C[n, 0]
        ax -= c * up[n, 0] * V[n+1, 1]; ay -= c * up[n, 0] * W[n+1, 1]; az -= c * eq[n, 0] * V[n+1, 0]
        for m in range(1, n + 1):
            c = C[n, m]; s = Sn[n, m]; u = 0.5 * up[n, m]; w = 0.5 * dn[n, m]
            ax += u * (-c * V[n+1, m+1] - s * W[n+1, m+1]) + w * (c * V[n+1, m-1] + s * W[n+1, m-1])
            ay += u * (-c * W[n+1, m+1] + s * V[n+1, m+1]) + w * (-c * W[n+1, m-1] + s * V[n+1, m-1])
            az += eq[n, m] * (-c * V[n+1, m] - s * W[n+1, m])
    k = GM / RE**2
    return ax * k, ay * k, az * k


@njit(cache=True, fastmath=True)
def accel(t, y, out, env, fac, Cn, Sn, nmax, f, V, W, drag, seg, srp):
    """t: seconds from the start of the tables. env = (era0, erarate, Qtab, Wmat, dtQ, sun, moon, dtB, lnrho, dlnrho, rnom, dtR)."""
    era0, rate, Q, Wm, dtQ, sun, moon, dtB, lnrho, slope, rnom, dtR = env
    a, b, d, up, dn, eq = f
    r = np.sqrt(y[0]**2 + y[1]**2 + y[2]**2)
    i = min(int(t / dtQ), Q.shape[0] - 2); u = t / dtQ - i
    M = (1 - u) * Q[i] + u * Q[i+1]
    th = era0 + rate * t; c, s = np.cos(th), np.sin(th)
    q0 = M[0,0]*y[0] + M[0,1]*y[1] + M[0,2]*y[2]; q1 = M[1,0]*y[0] + M[1,1]*y[1] + M[1,2]*y[2]; q2 = M[2,0]*y[0] + M[2,1]*y[1] + M[2,2]*y[2]
    e0 = c*q0 + s*q1; e1 = -s*q0 + c*q1
    p = (Wm[0,0]*e0 + Wm[0,1]*e1 + Wm[0,2]*q2, Wm[1,0]*e0 + Wm[1,1]*e1 + Wm[1,2]*q2, Wm[2,0]*e0 + Wm[2,1]*e1 + Wm[2,2]*q2)
    gx, gy, gz = gravity(p, Cn, Sn, nmax, a, b, d, up, dn, eq, V, W)
    h0 = Wm[0,0]*gx + Wm[1,0]*gy + Wm[2,0]*gz; h1 = Wm[0,1]*gx + Wm[1,1]*gy + Wm[2,1]*gz; h2 = Wm[0,2]*gx + Wm[1,2]*gy + Wm[2,2]*gz
    k0 = c*h0 - s*h1; k1 = s*h0 + c*h1
    for j in range(3): out[j] = y[3+j]; out[3+j] = M[0,j]*k0 + M[1,j]*k1 + M[2,j]*h2
    # Sun and Moon, and the tide they raise in the solid Earth
    i = min(int(t / dtB), sun.shape[0] - 2); u = t / dtB - i
    for body in range(2):
        T = sun if body == 0 else moon; g = GM_SUN if body == 0 else GM_MOON
        s0 = (1-u)*T[i,0] + u*T[i+1,0]; s1 = (1-u)*T[i,1] + u*T[i+1,1]; s2 = (1-u)*T[i,2] + u*T[i+1,2]
        rb = np.sqrt(s0*s0 + s1*s1 + s2*s2); D0 = s0 - y[0]; D1 = s1 - y[1]; D2 = s2 - y[2]; D = np.sqrt(D0*D0 + D1*D1 + D2*D2)
        cs = (s0*y[0] + s1*y[1] + s2*y[2]) / (rb * r); kt = K2 * g * RE**5 / (rb**3 * r**4)
        for j in range(3):
            sj = s0 if j == 0 else (s1 if j == 1 else s2); Dj = sj - y[j]
            out[3+j] += g * (Dj / D**3 - sj / rb**3) + kt * (1.5 * (1 - 5*cs*cs) * y[j] / r + 3 * cs * sj / rb)
        if body == 0 and srp > 0:
            along = cs * r; perp = np.sqrt(max(r*r - along*along, 0.0))
            if along > 0 or perp > RE:
                P = 4.56e-6 * (AU / D)**2 * srp
                out[3] -= P * D0 / D; out[4] -= P * D1 / D; out[5] -= P * D2 / D
    # relativity
    v2 = y[3]**2 + y[4]**2 + y[5]**2; rv = y[0]*y[3] + y[1]*y[4] + y[2]*y[5]; g = GM / (C_LIGHT**2 * r**3)
    for j in range(3): out[3+j] += g * ((4*GM/r - v2) * y[j] + 4 * rv * y[3+j])
    # drag, air turning with the Earth
    i = min(int(t / dtR), lnrho.shape[0] - 2); u = t / dtR - i
    rho = np.exp((1-u)*lnrho[i] + u*lnrho[i+1] + ((1-u)*slope[i] + u*slope[i+1]) * (r - (1-u)*rnom[i] - u*rnom[i+1]))
    w0 = y[3] + OMEGA*y[1]; w1 = y[4] - OMEGA*y[0]; w2 = y[5]; w = np.sqrt(w0*w0 + w1*w1 + w2*w2)
    B = drag[min(int(t / seg), drag.shape[0] - 1)]
    out[3] -= 0.5*rho*B*w*w0; out[4] -= 0.5*rho*B*w*w1; out[5] -= 0.5*rho*B*w*w2


@njit(cache=True, fastmath=True)
def integrate(y0, n, h, env, Cn, Sn, nmax, f, drag, seg, srp, A, Bw, Cw):
    Y = np.empty((n + 1, 6)); Y[0] = y0; y = y0.copy(); K = np.zeros((12, 6)); z = np.empty(6)
    V = np.zeros((nmax + 2, nmax + 2)); W = np.zeros((nmax + 2, nmax + 2))
    for k in range(n):
        for s in range(12):
            for j in range(6):
                q = 0.0
                for l in range(s): q += A[s, l] * K[l, j]
                z[j] = y[j] + h * q
            accel((k + Cw[s]) * h, z, K[s], env, 0, Cn, Sn, nmax, f, V, W, drag, seg, srp)
        for j in range(6):
            q = 0.0
            for s in range(12): q += Bw[s] * K[s, j]
            y[j] += h * q
        Y[k + 1] = y
    return Y


@njit(cache=True, fastmath=True)
def one_step(Y0, h, env, Cn, Sn, nmax, f, drag, seg, srp, A, Bw, Cw):
    """Carry every state in Y0 (spaced by h) forward by a single step."""
    n = Y0.shape[0]; Y = np.empty((n, 6)); K = np.zeros((12, 6)); z = np.empty(6)
    V = np.zeros((nmax + 2, nmax + 2)); W = np.zeros((nmax + 2, nmax + 2))
    for k in range(n):
        for s in range(12):
            for j in range(6):
                q = 0.0
                for l in range(s): q += A[s, l] * K[l, j]
                z[j] = Y0[k, j] + h * q
            accel((k + Cw[s]) * h, z, K[s], env, 0, Cn, Sn, nmax, f, V, W, drag, seg, srp)
        for j in range(6):
            q = 0.0
            for s in range(12): q += Bw[s] * K[s, j]
            Y[k, j] = Y0[k, j] + h * q
    return Y
