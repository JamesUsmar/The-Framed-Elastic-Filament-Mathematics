#!/usr/bin/env python3
"""Reduced benchmark. Run 'python3 full_field_check.py' and capture stdout as JSON.

Direct smooth samples of (4) in (31), with alpha_T = alpha_K = alpha_theta = 1/2.
No random inputs. Uses the full ordered-pair Moebius integral (circle value 4)
via its cosine formula. The predictions below use (16)-(22) and the proposed
review p. 2 correction. All tests concern finite modes, without interval bounds.
"""
import hashlib
import json
import platform
from math import pi, sqrt
from pathlib import Path

import numpy as np

GRIDS = (63, 64, 127, 128)
STEP = 0.012
TOL = 2e-6  # absolute, per Hessian entry, directional curvature or eigenvalue
TAU = 2*pi


def require(test, message):
    if not test:
        raise AssertionError(message)


def circle(m, lam):
    B = (1 + m*m)/2
    R = sqrt(B + sqrt(B**2 - 1.5*m**4/lam))
    return R, sqrt(1 - m*m/(lam*R**2))


def dot(a, b):
    return np.einsum('ij,ij->i', a, b)


def sampler(N, m, lam, ex):
    """Cartesian energy, independent of the predicted Hessian or phase shift."""
    R, r0 = circle(m, lam)
    phi = TAU*np.arange(N)/N
    freq = 1j*np.fft.fftfreq(N, d=1/N)
    if N % 2 == 0:
        freq[N//2] = 0  # first derivative of Nyquist cosine on real grid
    i, j = np.triu_indices(N, 1)
    memo = {}

    def diff(x):
        return np.fft.ifft(freq[:, None]*np.fft.fft(x, axis=0), axis=0).real

    def energy(q):
        u, w, rho, theta = q
        require(np.min(1+u) > 0 and np.min(r0+rho) > 0, 'outside polar chart')
        g = R*np.column_stack(((1+u)*np.cos(phi), (1+u)*np.sin(phi), w))
        dg = diff(g)
        speed = np.sqrt(dot(dg, dg))
        tangent = dg/speed[:, None]
        e1 = np.cross([0., 0., 1.], tangent)
        e1 /= np.sqrt(dot(e1, e1))[:, None]
        e2 = np.cross(tangent, e1)
        angle = (m*phi+theta)[:, None]
        field = (r0+rho)[:, None]*(np.cos(angle)*e1 + np.sin(angle)*e2)
        k = diff(tangent)/speed[:, None]
        dv = diff(field)/speed[:, None]
        cov = dv - dot(dv, tangent)[:, None]*tangent
        density = (1 + dot(k, k) + dot(cov, cov))/2 + lam/4*(dot(field, field)-1)**2
        local = TAU*np.mean(speed*density)
        if ex == 0:
            return local
        key = g.tobytes()  # the nonlocal term depends only on the curve
        if key not in memo:
            chord = g[i]-g[j]
            d2 = dot(chord, chord)
            # Reflect T_j about the chord line. Half the squared discrepancy
            # is 1-cos(angle). The factor 2 for i<j cancels the half.
            # For these smooth curves the continuous diagonal limit is zero.
            err = tangent[i]+tangent[j]-2*(dot(tangent[j], chord)/d2)[:, None]*chord
            memo[key] = 4 + (TAU/N)**2*np.sum(dot(err, err)*speed[i]*speed[j]/d2)
        return local + ex*memo[key]

    return phi, energy


def basis(n, phi):
    if n == 0:  # retain homogeneous radius and modulus only
        return np.eye(4)[[0, 2], :, None]*np.ones_like(phi)
    trig = np.array([np.cos(n*phi), np.sin(n*phi)])
    return np.einsum('ij,kl->ikjl', np.eye(4), trig).reshape(8, 4, len(phi))


def directional(F, f0, q, step):
    # Centred differences on three stencils, cancelling h^2 and h^4.
    def second(h):
        return ((F(h*q)-f0) + (F(-h*q)-f0))/h**2
    return (second(step) - 20*second(step/2) + 64*second(step/4))/45


def hessian(F, V, step):
    f0 = F(np.zeros_like(V[0]))
    H = np.empty((len(V), len(V)))
    for i, a in enumerate(V):
        H[i, i] = directional(F, f0, a, step)
        for j, b in enumerate(V[:i]):
            d = directional(F, f0, a+b, step)
            H[i, j] = H[j, i] = (d-H[i, i]-H[j, j])/2
    return H


def prediction(m, lam, ex, n):
    R, r = circle(m, lam)
    if n == 0:
        H = 4*pi/R*np.array([[(1+m*m*r*r)/2, -m*m*r], [-m*m*r, lam*R*R*r*r]])
        return H, H
    # Coefficients in (u_cos,u_sin,w_cos,w_sin,rho_cos,rho_sin,theta_cos,theta_sin).
    a = n*n-1
    h = pi*R*ex/3
    S = np.zeros((6, 6))
    for i, j, sign in [(0, 3, 1), (1, 2, -1)]:
        mix = sign*n*m*r*r/2
        S[np.ix_([i, j], [i, j])] = TAU*a/R*np.array(
            [[a/2+n*h, mix], [mix, n*n/2+n*h]])
    S[4:, 4:] = TAU*(lam*R+(n*n-6*m*m)/(2*R))*np.eye(2)
    V = np.array([[-m, 0, 0, n, 2*m/r, 0, 0, n],
                  [0, -m, -n, 0, 0, 2*m/r, -n, 0]])
    return np.pad(S, (0, 2)) + pi*r*r/R*(V.T@V), S


def reduce_phase(H):
    if H.shape == (2, 2):
        return H
    P = H[6:, 6:]
    require(np.linalg.eigvalsh(P)[0] > 0, 'non-positive phase pivot')
    return H[:6, :6] - H[:6, 6:]@np.linalg.solve(P, H[6:, :6])


def cases():
    for m in range(4):
        for n in range(4):
            yield m, 20., 0., n
    lo, hi = 529/134, 4*(11+7*sqrt(3))/13
    R, r = circle(2, 20)
    critical = 3*(sqrt(1/16+4*r**4)-7/4)/(2*pi*R)
    for sign in (-1, 0, 1):
        yield 2, lo+sign*1e-4, .05, 1
        yield 2, hi+sign*1e-4, 0., 2
        yield 2, 20., critical+sign*1e-6, 2
    for m in (-2, 2):
        for n in (1, 2, 3, 5):
            yield m, 20., .05, n
    yield 2, 500., 3*(sqrt(65)-7)/(8*pi*sqrt(5)), 2


def mixed_direction(N):
    """One smooth finite sum, including homogeneous, tilt and higher modes."""
    phi, F = sampler(N, -2, 20., .05)
    q, predicted = np.zeros((4, N)), 0.
    for n in range(8):
        V = basis(n, phi)
        c = np.cos(np.arange(1, len(V)+1)*(n+.7))/(n+1)**2
        q += np.einsum('i,ijk->jk', c, V)
        predicted += c@prediction(-2, 20., .05, n)[0]@c
    f0 = F(np.zeros_like(q))
    return [float(directional(F, f0, q, step)-predicted) for step in (STEP, STEP/2)]


def main():
    np.seterr(all='raise')
    report = dict(python=platform.python_version(), numpy=np.__version__,
                  sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  grids=GRIDS, step=STEP, atol=TOL, cases=[], grid_errors={})
    controls = {}
    for N in GRIDS:
        maxima = np.zeros(4)
        for m, lam, ex, n in cases():
            phi, F = sampler(N, m, lam, ex)
            H = hessian(F, basis(n, phi), STEP/max(1, n))
            S = reduce_phase(H)
            A, B = prediction(m, lam, ex, n)
            i = [4, 5] if n == 1 else [0, 3] if n else [0, 1]
            eig = lambda M: float(np.linalg.eigvalsh(M[np.ix_(i, i)])[0])
            errors = [np.max(abs(H-A)), np.max(abs(S-B)), abs(eig(S)-eig(B)),
                      np.max(abs(S[:4, 4:])) if n else 0.]
            maxima = np.maximum(maxima, errors)
            require(np.max(errors) < TOL, (N, m, lam, ex, n, errors))
            if N == GRIDS[-1]:
                row = dict(m=m, lam=lam, alpha_ex=ex, n=n, tested_pair=i,
                           fd_min=eig(S), expected_min=eig(B))
                if n:
                    row.update(u_cos_w_sin=float(S[0, 3]), u_sin_w_cos=float(S[1, 2]))
                report['cases'].append(row)
            if (m, lam, ex, n) == (2, 20., .05, 2):
                controls = dict(reversed_mixed_sign=abs(S[0, 3]+B[0, 3]),
                                half_repulsion=abs(eig(S)-eig(prediction(m, lam, ex/2, n)[1])),
                                frozen_phase=abs(H[0, 4]-S[0, 4]))
                require(min(controls.values()) > .1, 'negative control escaped detection')
        residuals = mixed_direction(N)
        require(np.max(np.abs(residuals)) < TOL, (N, residuals))
        report['grid_errors'][N] = dict(zip(('full', 'schur', 'pair_min', 'cross'), maxima),
                                        mixed_direction=residuals)
    report.update(negative_control_discrepancies=controls, status='PASS')
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
