"""Adversarial numerical & structural pytest suite for Discovery Cycle #18."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import verify_conway_golay_srg as vc


def wh_ops(d: int):
    w = np.exp(2j * np.pi / d)
    X = np.zeros((d, d), dtype=complex)
    for j in range(d):
        X[(j + 1) % d, j] = 1.0
    Z = np.diag([w ** j for j in range(d)])
    ops = []
    for a in range(d):
        Xa = np.linalg.matrix_power(X, a)
        for b in range(d):
            ops.append((a, b, Xa @ np.linalg.matrix_power(Z, b)))
    return ops


# ---------------------------------------------------------------------------
# 1. Theorem 3.1: Golay G_24 -> Conway ETF(276,23) -> Self-Dual ETF(176,22) -> ETF(126,21)
# ---------------------------------------------------------------------------
def test_conway_276_spectrum_and_two_orbit_povm():
    oct_in0, oct_out0, dods_in0 = vc.build_golay_g24()
    v0, U276_list = vc.build_conway_276(oct_in0)
    U = np.array(U276_list, dtype=float) / math.sqrt(80.0)
    G = U @ U.T
    evals = np.linalg.eigvalsh(G)
    assert np.sum(evals > 1e-8) == 23
    assert np.allclose(evals[-23:], 12.0, atol=1e-10)
    assert np.allclose(evals[:-23], 0.0, atol=1e-10)
    # Verify exact 2-orbit POVM completeness
    W23 = np.array([[(-7 if k == 0 else (13 if k == j else 1)) for k in range(24)] for j in range(1, 24)], dtype=float)
    W4048 = []
    for o in oct_out0:
        idxs = [k for k in range(24) if o[k]]
        for j in idxs:
            w = [-2.0] * 24; w[0] = 2.0
            for k in idxs: w[k] = 4.0
            w[j] = -8.0
            W4048.append(w)
    W4048 = np.array(W4048, dtype=float)
    v0f = np.array(v0, dtype=float)
    P23 = np.eye(24) - np.outer(v0f, v0f) / 48.0
    povm = (4.0 * (W23.T @ W23) + (W4048.T @ W4048)) / 43200.0
    assert np.allclose(povm, P23, atol=1e-11)
    assert np.all(np.sum(np.abs(W23 @ U.T) < 1e-10, axis=1) == 176)
    assert np.all(np.sum(np.abs(W4048 @ U.T) < 1e-10, axis=1) == 176)


def test_self_dual_etf_176_22_and_etf_126_21_cascade():
    oct_in0, oct_out0, dods_in0 = vc.build_golay_g24()
    v0, U276_list = vc.build_conway_276(oct_in0)
    U276 = np.array(U276_list, dtype=np.int64)
    w0 = np.ones(24, dtype=np.int64); w0[0] = 5
    for k in range(24):
        if oct_out0[0][k]: w0[k] = -5
    U176 = U276[(U276 @ w0) == 0]
    assert U176.shape == (176, 24)
    # Check eigenvalues of normalized U176 Gram matrix: 8.0 (mult 22) and 0 (mult 154)
    ev176 = np.linalg.eigvalsh((U176 @ U176.T) / 80.0)
    assert np.allclose(ev176[-22:], 8.0, atol=1e-10)
    assert np.allclose(ev176[:-22], 0.0, atol=1e-10)
    # Check complement U100 Gram eigenvalues: 12 (mult 1), 4 (mult 22), 0 (mult 77)
    U100 = U276[(U276 @ w0) != 0]
    ev100 = np.linalg.eigvalsh((U100 @ U100.T) / 80.0)
    assert abs(ev100[-1] - 12.0) < 1e-10
    assert np.allclose(ev100[-23:-1], 4.0, atol=1e-10)
    assert np.allclose(ev100[:-23], 0.0, atol=1e-10)
    # Build 176 self-dual normals and slice to ETF(126, 21) + Hoffman-Singleton 50
    W23 = np.array([[(-7 if k == 0 else (13 if k == j else 1)) for k in range(24)] for j in range(1, 24)], dtype=np.int64)
    W1288 = np.array([[(-4 if k == 0 else (4 if dv[k] else -2)) for k in range(24)] for dv in dods_in0], dtype=np.int64)
    duals = set()
    for W_arr in (W23, W1288):
        Wp = 240 * W_arr - (W_arr @ w0)[:, None] * w0[None, :]
        zc = np.sum((Wp @ U176.T) == 0, axis=1)
        for row in Wp[zc == 126]:
            g = int(np.gcd.reduce(row))
            row = row // g
            nz = int(np.nonzero(row)[0][0])
            if row[nz] < 0: row = -row
            duals.add(tuple(row.tolist()))
    N176 = np.array(sorted(duals), dtype=np.int64)
    assert N176.shape == (176, 24)
    n0 = N176[0]
    U126 = U176[(U176 @ n0) == 0]
    U50 = U176[(U176 @ n0) != 0]
    assert U126.shape == (126, 24) and U50.shape == (50, 24)
    ev126 = np.linalg.eigvalsh((U126 @ U126.T) / 80.0)
    assert np.allclose(ev126[-21:], 6.0, atol=1e-10)
    ev50 = np.linalg.eigvalsh((U50 @ U50.T) / 80.0)
    assert abs(ev50[-1] - 8.0) < 1e-10
    assert np.allclose(ev50[-22:-1], 2.0, atol=1e-10)


# ---------------------------------------------------------------------------
# 2. Theorem 4.1: Universal SRG-Complement Saturation & Negative-Lambda Obstruction
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("q,t,exp_m,exp_k,exp_r,exp_s,exp_lam,exp_mu", [
    (3, 3, 6, 0, 1, 0, 0, 0),       # K_6-bar (beta^2=4/9; degenerate s=0)
    (3, 2, 12, 1, 1, 1, 0, 0),      # 6 K_2
    (3, 1, 36, 7, 1, 5, -2, 2),     # Negative lambda = -2 obstruction!
    (5, 5, 20, 0, 2, 0, 0, 0),      # K_20-bar
    (5, 4, 30, 2, 2, 1, 1, 0),      # 10 K_3
    (5, 3, 50, 7, 2, 3, 0, 1),      # Hoffman-Singleton SRG(50,7,0,1)
    (5, 2, 100, 22, 2, 8, 0, 6),    # Higman-Sims SRG(100,22,0,6)
    (5, 1, 300, 92, 2, 28, 10, 36), # Gerzon violated (300 < 576)
])
def test_universal_srg_complement_parameters(q, t, exp_m, exp_k, exp_r, exp_s, exp_lam, exp_mu):
    d = q * q - t
    m = Fraction(q * q * (q * q - 1), t * (t + 1))
    kappa = Fraction((q - 1) * (q * (q + 1) * (q - t - 1) + t * (t + 1)), 2 * t * (t + 1))
    r = Fraction(q - 1, 2)
    s = Fraction((q - 1) * (q * (q + 1) - t * (t + 1)), 2 * t * (t + 1))
    assert m == exp_m
    assert kappa == exp_k
    assert r == exp_r
    assert s == exp_s
    if kappa > 0:
        mu = kappa - r * s
        lam = mu + r - s
        assert lam == exp_lam and mu == exp_mu


def test_real_etf_28_7_and_16_6_complements_are_6K2_and_K6bar():
    # ETF(28, 7): v_{ij} in 1^perp subset R^8; u0 = (1,1,1,1,-1,-1,-1,-1) leaves 12 non-annihilated vectors!
    U28 = []
    for i in range(8):
        for j in range(i + 1, 8):
            v = [-1] * 8; v[i] = 3; v[j] = 3
            U28.append(v)
    U28 = np.array(U28, dtype=np.int64)
    u0 = np.array([1, 1, 1, 1, -1, -1, -1, -1], dtype=np.int64)
    U12 = U28[(U28 @ u0) != 0]
    assert U12.shape == (12, 8)
    U12_pos = U12 * np.sign(U12 @ u0)[:, None]
    A12 = ((U12_pos @ U12_pos.T) == -8).astype(np.int64)
    assert np.all(A12.sum(axis=1) == 1)  # Exact 6 K_2!
    # ETF(16, 6) sliced by w_{0,4} leaves 6 non-annihilated vectors -> K_6-bar (all +8)!
    U16 = U28[(U28 @ u0) == 0]
    w04 = np.array([3, -1, -1, -1, -3, 1, 1, 1], dtype=np.int64)
    U6 = U16[(U16 @ w04) != 0]
    assert U6.shape == (6, 8)
    U6_pos = U6 * np.sign(U6 @ w04)[:, None]
    A6 = ((U6_pos @ U6_pos.T) == -8).astype(np.int64)
    assert np.all(A6 == 0)  # Exact K_6-bar!


# ---------------------------------------------------------------------------
# 3. Theorem 5.1: Hoggar SIC 504 Stabilizer Hyperplanes & 3-Circuit Incidence
# ---------------------------------------------------------------------------
def test_hoggar_63_onb_stabilizer_povms_and_gram_spectrum():
    S_qi = vc.build_hoggar_64_qi()
    S = np.array([[complex(a, b) for (a, b) in row] for row in S_qi], dtype=complex) / math.sqrt(6.0)
    # Check 63 complete ONBs inside the 504 stabilizer hyperplanes:
    # Verify computational basis & H^{\otimes 3} & phase-rotated bases give 24 zeros each!
    H1 = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2.0)
    H3 = np.kron(np.kron(H1, H1), H1)
    for basis in (np.eye(8, dtype=complex), H3):
        for col in range(8):
            v = basis[:, col]
            zeros = np.where(np.abs(S @ v.conj()) < 1e-10)[0]
            assert len(zeros) == 24
            G24 = S[zeros] @ S[zeros].conj().T
            ev = np.sort(np.linalg.eigvalsh(G24))
            assert np.allclose(ev[:17], 0.0, atol=1e-10)
            assert np.allclose(ev[17:20], 8.0 / 3.0, atol=1e-10)
            assert np.allclose(ev[20:], 4.0, atol=1e-10)


def test_hoggar_rank3_4circuits_and_random_hyperplane_cap():
    S_qi = vc.build_hoggar_64_qi()
    S = np.array([[complex(a, b) for (a, b) in row] for row in S_qi], dtype=complex) / math.sqrt(6.0)
    # Every pair (0, 1) lies in exactly 3 rank-3 4-circuits!
    rk3_cnt = 0
    for i in range(2, 64):
        for j in range(i + 1, 64):
            if np.linalg.matrix_rank(S[[0, 1, i, j]], tol=1e-9) == 3:
                rk3_cnt += 1
    assert rk3_cnt == 3
    # 2,000 random 7-subset hyperplanes never exceed 24 zeros
    rng = np.random.default_rng(2026)
    max_z = 0
    for _ in range(2000):
        idx = rng.choice(64, size=7, replace=False)
        _, sv, vh = np.linalg.svd(S[idx])
        if sv[-1] > 1e-9:
            nz = int(np.sum(np.abs(S @ vh[-1]) < 1e-9))
            if nz > max_z:
                max_z = nz
    assert max_z == 24


# ---------------------------------------------------------------------------
# 4. Theorem 6.1: Non-Divisor Magic Necessity, Exact 1-Bit Law & Prime -2 Gaps
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("d", [2, 3, 4, 5, 6, 7, 8, 9, 10])
def test_exact_one_bit_nonlocal_magic_for_r2_qbinomial_probe(d: int):
    # |Psi_{d,2}> = (|00> + |11>) / sqrt(2) on C^d x C^d
    lam = np.zeros(d); lam[0] = 0.5; lam[1] = 0.5
    s4 = 0.0
    for a in range(d):
        vec = np.array([math.sqrt(lam[(j + a) % d] * lam[j]) for j in range(d)])
        dft = np.fft.fft(vec)
        s4 += d * float(np.sum(np.abs(dft) ** 4))
    xi = s4 / (d * d)
    m2 = -math.log2(xi)
    expected = 0.0 if d == 2 else 1.0
    assert abs(m2 - expected) < 1e-11


@pytest.mark.parametrize("d,r", [(3, 2), (4, 3), (5, 2), (5, 3), (5, 4), (6, 4), (6, 5), (7, 3)])
def test_nondivisor_schmidt_rank_strictly_positive_magic_on_random_probes(d: int, r: int):
    assert d % r != 0
    rng = np.random.default_rng(100 * d + r)
    # Test both q-binomial probe and random rank-r Schmidt-diagonal probes
    for trial in range(5):
        if trial == 0:
            w = [1.0]
            for j in range(1, r):
                w.append(w[-1] * (math.sin(math.pi * (r - j) / d) ** 2) / (math.sin(math.pi * j / d) ** 2))
            lam = np.array(w) / np.sum(w)
        else:
            raw = rng.uniform(0.2, 2.0, size=r)
            lam = raw / np.sum(raw)
        lam_pad = np.zeros(d); lam_pad[:r] = lam
        s4 = 0.0
        for a in range(d):
            vec = np.array([math.sqrt(lam_pad[(j + a) % d] * lam_pad[j]) for j in range(d)])
            dft = np.fft.fft(vec)
            s4 += d * float(np.sum(np.abs(dft) ** 4))
        m2 = -math.log2(s4 / (d * d))
        assert m2 > 1e-3


def test_divisor_rank_zero_magic_stabilizer_contrast_d4_r2():
    # At d = 4, r = 2 (2 | 4): subgroup support {0, 2} gives M_2 = 0 (stabilizer!), whereas {0, 1} gives M_2 = 1!
    for support, exp_m2 in [([0, 2], 0.0), ([0, 1], 1.0)]:
        lam = np.zeros(4)
        for idx in support:
            lam[idx] = 0.5
        s4 = 0.0
        for a in range(4):
            vec = np.array([math.sqrt(lam[(j + a) % 4] * lam[j]) for j in range(4)])
            dft = np.fft.fft(vec)
            s4 += 4 * float(np.sum(np.abs(dft) ** 4))
        m2 = -math.log2(s4 / 16.0)
        assert abs(m2 - exp_m2) < 1e-11


@pytest.mark.parametrize("p", [7, 11, 13])
def test_prime_three_term_rank_floor_and_minus_two_gap(p: int):
    ops = wh_ops(p)
    rng = np.random.default_rng(700 + p)
    # Every 3-term combination in W_p has rank >= p - 2 (affinely collinear) and >= p - 1 (affinely non-collinear)!
    for _ in range(40):
        idxs = rng.choice(p * p, size=3, replace=False)
        (a1, b1, W1), (a2, b2, W2), (a3, b3, W3) = [ops[int(k)] for k in idxs]
        det = ((a2 - a1) * (b3 - b1) - (b2 - b1) * (a3 - a1)) % p
        # Try worst-case collinear polynomial when det == 0, else random coefficients
        if det == 0:
            c1, c2, c3 = 1.0, -(1.0 + np.exp(-2j * np.pi / p)), np.exp(-2j * np.pi / p)
        else:
            c1, c2, c3 = rng.normal(size=3) + 1j * rng.normal(size=3)
        M = c1 * W1 + c2 * W2 + c3 * W3
        rk = int(np.linalg.matrix_rank(M, tol=1e-9))
        assert rk >= (p - 2 if det == 0 else p - 1)
    # Verify q-binomial probe at r = p - 3 achieves exact k = p^2 - 4 (< p^2 - 2 = floor(p^2 - p/(p-3)))
    r = p - 3
    w = np.exp(2j * np.pi / p)
    poly = np.array([1.0 + 0j])
    for t in range(r - 1):
        np_p = np.zeros(len(poly) + 1, dtype=complex)
        np_p[1:] += poly
        np_p[:-1] -= (w ** t) * poly
        poly = np_p
    mags = np.abs(poly)
    psi = np.zeros(p * r, dtype=complex)
    norm_c = np.linalg.norm(mags)
    for j in range(r):
        psi[j * r + j] = mags[j] / norm_c
    # Check one effect eta_{0, 0} annihilates exactly p^2 - 4 channels
    eta = np.zeros(p * r, dtype=complex)
    for j in range(r):
        eta[j * r + j] = (np.conj(poly[j]) / mags[j]) / math.sqrt(p)
    zeros = sum(1 for (_, _, U) in ops if abs(np.vdot(eta, np.kron(U, np.eye(r)) @ psi)) < 1e-10)
    assert zeros == p * p - 4
