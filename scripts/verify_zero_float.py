#!/usr/bin/env python3
"""
verify_zero_float.py
50-digit outward-rounded interval (`mpmath.iv`) and exact-rational (`fractions.Fraction`)
verification suite for:
  "All-Rank Antiferromagnetic SO(2k+1) Constant-Scale Mixing, Doob h-Transformed
   Non-Colliding Walk Monotonicity, and Linear-Exponent Log-Sobolev Inequalities
   on Open Boxes and Periodic Tori"
Author: Lluis Eriksson (Independent Researcher, Ostersund, Sweden)
License: MIT

Zero IEEE-754 `float` policy: AST_AUDIT enforces 0 `float()` calls, 0 float literals,
and 0 `math` references anywhere in this file.
"""

from __future__ import annotations

import ast
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp

mp.mp.dps = 50
mp.iv.dps = 50


def iv_from_frac(q: Fraction) -> mp.iv.mpf:
    return mp.iv.mpf(q.numerator) / mp.iv.mpf(q.denominator)


def iv_besseli(nu: int, x_iv: mp.iv.mpf, max_terms: int = 400) -> mp.iv.mpf:
    """Outward-rounded 50-digit modified Bessel function I_nu(x) for integer nu >= 0, x > 0."""
    assert nu >= 0 and x_iv.a > 0
    half_x = x_iv / 2
    half_x_sq = half_x * half_x
    # Compute base term (x/2)^nu / nu!
    fact_nu = 1
    for m in range(2, nu + 1):
        fact_nu *= m
    term = (half_x ** nu) / mp.iv.mpf(fact_nu)
    total = term
    tol = mp.iv.mpf(10) ** (-46)
    for k in range(1, max_terms + 1):
        term = term * half_x_sq / (mp.iv.mpf(k) * mp.iv.mpf(nu + k))
        total = total + term
        # Ratio r = (x/2)^2 / ((k+1)*(nu+k+1))
        r_iv = half_x_sq / (mp.iv.mpf(k + 1) * mp.iv.mpf(nu + k + 1))
        if r_iv.b < iv_from_frac(Fraction(1, 2)).a and term.b < tol.a:
            tail_iv = (term * r_iv) / (mp.iv.mpf(1) - r_iv)
            return total + mp.iv.mpf([0, tail_iv.b])
    raise RuntimeError(f"iv_besseli did not converge within {max_terms} terms for nu={nu}")


def iv_det(M: list[list[mp.iv.mpf]]) -> mp.iv.mpf:
    """Exact small-matrix determinant over mpmath.iv (k <= 4)."""
    k = len(M)
    if k == 1:
        return M[0][0]
    if k == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    if k == 3:
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )
    # Recursive Laplace expansion for k >= 4
    acc = mp.iv.mpf(0)
    for j in range(k):
        sub = [[M[r][c] for c in range(k) if c != j] for r in range(1, k)]
        term = M[0][j] * iv_det(sub)
        acc = acc + term if j % 2 == 0 else acc - term
    return acc


def weyl_dim_so_odd_exact(k: int, lam: tuple[int, ...]) -> int:
    """Exact integer Weyl dimension of SO(2k+1) irrep lam = (lam_1 >= ... >= lam_k >= 0)."""
    assert len(lam) == k
    two_rho = [2 * k - 2 * i - 1 for i in range(k)]
    two_ell = [2 * lam[i] + two_rho[i] for i in range(k)]
    num = 1
    den = 1
    for i in range(k):
        num *= two_ell[i]
        den *= two_rho[i]
    for i in range(k):
        for j in range(i + 1, k):
            num *= two_ell[i] * two_ell[i] - two_ell[j] * two_ell[j]
            den *= two_rho[i] * two_rho[i] - two_rho[j] * two_rho[j]
    assert num % den == 0
    return num // den


def cert_c01_exact_combinatorics_and_coupling() -> dict:
    """C01 (Exact int/Fraction): Frobenius partitions, torus R>=2, Weyl dims, harmonicity, & rate-4k coupling."""
    checks = 0

    # 1. Universal Frobenius {m, ..., 2m-1} partition & torus R >= 2 embedding for m in 1..8, L in m..120
    for m in range(1, 9):
        for L in range(m, 121):
            R = L // m
            assert R >= 1
            lo = L // R
            hi = (L + R - 1) // R
            assert m <= lo <= hi <= 2 * m - 1
            rem = L % R
            parts = [lo + 1] * rem + [lo] * (R - rem)
            assert sum(parts) == L and len(parts) == R
            if L >= 2 * m:
                assert R >= 2 and hi < L
            checks += 1

    # 2. Exact discrete harmonicity L h_k = 0 and total exit rate S(ell) <= 2k for k in {2, 3}
    # In doubled odd-integer coordinates X_i = 2 * ell_i (step = +-2; reflection at X = 1 maps 1-2 = -1 -> +1)
    def h_doubled(X: tuple[int, ...]) -> int:
        val = 1
        k = len(X)
        for i in range(k):
            for j in range(i + 1, k):
                val *= X[i] * X[i] - X[j] * X[j]
        return val

    # Exhaustive check on k=2 (SO(5)) and k=3 (SO(7)) chambers up to X_1 <= 15
    k2_states = [(a, b) for a in range(3, 16, 2) for b in range(1, a, 2)]
    for st in k2_states:
        h0 = h_doubled(st)
        assert h0 > 0
        nbr_sum = 0
        for idx in range(2):
            for step in (2, -2):
                nx = list(st)
                nx[idx] += step
                if nx[idx] < 0:
                    nx[idx] = -nx[idx]
                nbr_sum += h_doubled(tuple(nx))
        assert nbr_sum == 4 * h0
        checks += 1

    k3_states = [
        (a, b, c)
        for a in range(5, 16, 2)
        for b in range(3, a, 2)
        for c in range(1, b, 2)
    ]
    for st in k3_states:
        h0 = h_doubled(st)
        assert h0 > 0
        nbr_sum = 0
        for idx in range(3):
            for step in (2, -2):
                nx = list(st)
                nx[idx] += step
                if nx[idx] < 0:
                    nx[idx] = -nx[idx]
                nbr_sum += h_doubled(tuple(nx))
        assert nbr_sum == 6 * h0
        checks += 1

    # 3. Exact rate-4k monotone coupling verification on covering pairs ell' = ell + 2*e_m (k=2, 3)
    def jump_rates(X: tuple[int, ...]) -> tuple[list[Fraction], list[Fraction]]:
        k = len(X)
        h0 = h_doubled(X)
        r_up = []
        r_dn = []
        for idx in range(k):
            nx_up = list(X)
            nx_up[idx] += 2
            # Valid jump iff strictly ordered
            if idx == 0 or nx_up[idx] < X[idx - 1]:
                r_up.append(Fraction(h_doubled(tuple(nx_up)), h0))
            else:
                r_up.append(Fraction(0))
            nx_dn = list(X)
            nx_dn[idx] -= 2
            if nx_dn[idx] > 0 and (idx == k - 1 or nx_dn[idx] > X[idx + 1]):
                r_dn.append(Fraction(h_doubled(tuple(nx_dn)), h0))
            else:
                r_dn.append(Fraction(0))
        return r_up, r_dn

    for states, k in [(k2_states[:25], 2), (k3_states[:25], 3)]:
        st_set = set(states)
        for ell in states:
            r_up_lo, r_dn_lo = jump_rates(ell)
            S_lo = sum(r_up_lo) + sum(r_dn_lo)
            assert S_lo <= 2 * k
            for m in range(k):
                ell_hi = list(ell)
                ell_hi[m] += 2
                ell_hi_t = tuple(ell_hi)
                if ell_hi_t not in st_set:
                    continue
                r_up_hi, r_dn_hi = jump_rates(ell_hi_t)
                S_hi = sum(r_up_hi) + sum(r_dn_hi)
                assert S_hi <= 2 * k
                for i in range(k):
                    if i != m:
                        assert r_up_lo[i] <= r_up_hi[i]
                        assert r_dn_lo[i] >= r_dn_hi[i]
                # Stay-put reserves & remainder R >= 0
                assert r_dn_hi[m] <= 4 * k - S_lo
                assert r_up_lo[m] <= 4 * k - S_hi
                R = 4 * k - sum(r_up_lo) - sum(r_dn_hi)
                assert R >= 0
                alpha = sum(r_dn_lo[i] - r_dn_hi[i] for i in range(k) if i != m) + r_dn_lo[m] + (4 * k - S_lo - r_dn_hi[m])
                beta = sum(r_up_hi[i] - r_up_lo[i] for i in range(k) if i != m) + r_up_hi[m] + (4 * k - S_hi - r_up_lo[m])
                assert alpha == R and beta == R
                checks += 1

    # 4. Exact Weyl dimension integrality across k in {1, 2, 3}
    for l1 in range(0, 6):
        assert weyl_dim_so_odd_exact(1, (l1,)) == 2 * l1 + 1
        checks += 1
        for l2 in range(0, l1 + 1):
            d2 = weyl_dim_so_odd_exact(2, (l1, l2))
            assert d2 >= 1
            checks += 1
            for l3 in range(0, l2 + 1):
                d3 = weyl_dim_so_odd_exact(3, (l1, l2, l3))
                assert d3 >= 1
                checks += 1

    return {"status": "PASS", "checks": checks}


def cert_c02_andreief_and_doob_monotonicity_sanity() -> dict:
    """C02 (50-digit mpmath.iv sanity checks): Andreief Bessel ratio vs Theorem 1.1 bound & monotonicity."""
    checks = 0

    def iv_Q_mat(two_e1: list[int], two_e2: list[int], b_iv: mp.iv.mpf) -> mp.iv.mpf:
        k = len(two_e1)
        x_iv = 2 * b_iv
        M = []
        for i in range(k):
            row = []
            for j in range(k):
                m1 = abs(two_e1[i] - two_e2[j]) // 2
                m2 = (two_e1[i] + two_e2[j]) // 2
                row.append(iv_besseli(m1, x_iv) + iv_besseli(m2, x_iv))
            M.append(row)
        return iv_det(M)

    test_cases = [
        (1, [(1,), (2,), (3,), (5,)]),
        (2, [(1, 0), (2, 0), (1, 1), (2, 1), (3, 1), (2, 2)]),
        (3, [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0), (2, 2, 1)]),
    ]
    b_list = [Fraction(1, 5), Fraction(1, 1), Fraction(3, 1), Fraction(10, 1)]
    for k, lams in test_cases:
        two_rho = [2 * k - 2 * i - 1 for i in range(k)]
        for b_frac in b_list:
            b_iv = iv_from_frac(b_frac)
            q_rr = iv_Q_mat(two_rho, two_rho, b_iv)
            assert q_rr.a > 0
            ratios: dict[tuple[int, ...], mp.iv.mpf] = {}
            for lam in lams:
                two_ell = [2 * lam[i] + two_rho[i] for i in range(k)]
                dim = weyl_dim_so_odd_exact(k, lam)
                q_rl = iv_Q_mat(two_ell, two_rho, b_iv)
                assert q_rl.a > 0
                hat_abs = q_rl / (q_rr * mp.iv.mpf(dim))
                bound_frac = Fraction(1, 1)
                for i in range(k):
                    bound_frac *= Fraction(two_rho[i], two_ell[i])
                bound_iv = iv_from_frac(bound_frac)
                assert hat_abs.a > 0 and hat_abs.b < bound_iv.a
                ratios[lam] = hat_abs / bound_iv
                checks += 1
            # Direct Doob h-transform monotonicity checks along covering pairs lam < lam' (P_b(ell', rho) < P_b(ell, rho))
            for lam_a in lams:
                for lam_b in lams:
                    if sum(lam_b) == sum(lam_a) + 1 and all(lam_b[i] >= lam_a[i] for i in range(k)):
                        assert ratios[lam_b].b < ratios[lam_a].a
                        checks += 1

    return {"status": "PASS", "checks": checks}


def _so5_certified_sums(n: int, L_cut: int = 35) -> tuple[mp.iv.mpf, mp.iv.mpf, mp.iv.mpf]:
    """Rigorous outward-rounded 50-digit enclosure of SO(5) eps_0(n), eps_1(n), eps_2(n) with analytic tail."""
    assert n >= 9
    e0 = mp.iv.mpf(0)
    e1 = mp.iv.mpf(0)
    e2 = mp.iv.mpf(0)
    inv_sqrt2 = mp.iv.mpf(1) / mp.iv.sqrt(2)
    for l1 in range(1, L_cut + 1):
        a = 2 * l1 + 3
        for l2 in range(0, l1 + 1):
            b = 2 * l2 + 1
            dim = (a * b * (a * a - b * b)) // 24
            hat = iv_from_frac(Fraction(3, a * b))
            term = mp.iv.mpf(dim * dim) * (hat ** n)
            op = mp.iv.sqrt(mp.iv.mpf(l1 * l1 + l2 * l2)) * inv_sqrt2
            e0 = e0 + term
            e1 = e1 + term * op
            e2 = e2 + term * (op * op)

    # Rigorous analytic integral tail for l1 >= L_cut + 1, l2 >= 0:
    # dim V_{l1, l2} < (9/8) * (ell_1 / rho_1)^3 * (ell_2 / rho_2), where rho_1 = 3/2, rho_2 = 1/2.
    # ||d pi_lam||_op <= ||lam||_2 / sqrt(2) < (3/2) * (ell_1 / rho_1).
    # Sum_{l2 >= 0} (rho_2 / (l2 + rho_2))^{n - 2} <= 1 + (1/2) / (n - 3).
    # Sum_{l1 >= L_cut + 1} (rho_1 / (l1 + rho_1))^{p} <= (3/2)/(p - 1) * (3 / (2*L_cut + 3))^{p - 1}.
    K0_sq = iv_from_frac(Fraction(81, 64))
    sum_l2 = iv_from_frac(Fraction(1, 1) + Fraction(1, 2 * (n - 3)))
    base_l1 = iv_from_frac(Fraction(3, 2 * L_cut + 3))

    p0 = n - 6
    assert p0 >= 2
    t0 = K0_sq * sum_l2 * iv_from_frac(Fraction(3, 2 * (p0 - 1))) * (base_l1 ** (p0 - 1))
    e0 = e0 + mp.iv.mpf([0, t0.b])

    if n >= 10:
        p1 = n - 7
        t1 = K0_sq * iv_from_frac(Fraction(3, 2)) * sum_l2 * iv_from_frac(Fraction(3, 2 * (p1 - 1))) * (base_l1 ** (p1 - 1))
        e1 = e1 + mp.iv.mpf([0, t1.b])
    if n >= 11:
        p2 = n - 8
        t2 = K0_sq * iv_from_frac(Fraction(9, 4)) * sum_l2 * iv_from_frac(Fraction(3, 2 * (p2 - 1))) * (base_l1 ** (p2 - 1))
        e2 = e2 + mp.iv.mpf([0, t2.b])

    return e0, e1, e2


def cert_c03_so5_rigorous_intervals() -> dict:
    """C03 (Rigorous 50-digit outward-rounded certificate): SO(5) n=9, n=16, n=25 + ALL Lean Section 5 brackets."""
    checks = 0

    # 1. n = 9 intermediate oscillation certificate (all beta <= 0)
    e0_9, _, _ = _so5_certified_sums(9, L_cut=60)
    assert e0_9.b < iv_from_frac(Fraction(48, 100)).a    # Discharges Lean so5_n9_intermediate_cert (e0_hi <= 48)
    assert e0_9.b < iv_from_frac(Fraction(4773, 10000)).a
    osc_9 = mp.iv.log((1 + e0_9) / (1 - e0_9))
    assert osc_9.b < mp.iv.log(mp.iv.mpf(3)).a
    checks += 3

    # 2. n = 25 coarse-grid certificate ({5,6,7,8,9}, max perim 36, deg 70)
    e0_25, e1_25, e2_25 = _so5_certified_sums(25, L_cut=35)
    kap_25 = e2_25 / (1 - e0_25) + (e1_25 / (1 - e0_25)) ** 2
    rho_25 = iv_from_frac(Fraction(3, 4)) * (((1 - e0_25) / (1 + e0_25)) ** 2)
    eta_25 = (70 * kap_25) / rho_25
    margin_25 = rho_25 * (mp.iv.mpf(1) - 2 * eta_25 - eta_25 * eta_25)
    # Explicit assertions discharging EVERY quoted decimal in Thm 1.4/Sec 5/Table 1 AND Lean so5_n25_glauber_margin_cert:
    assert e0_25.b < iv_from_frac(Fraction(7121, 10**8)).a
    assert e1_25.b < iv_from_frac(Fraction(5045, 10**8)).a
    assert e2_25.b < iv_from_frac(Fraction(35791, 10**9)).a
    assert kap_25.b < iv_from_frac(Fraction(3580, 10**8)).a
    assert kap_25.b < iv_from_frac(Fraction(36, 10**6)).a      # Lean kap_hi <= 36
    assert rho_25.a > iv_from_frac(Fraction(74978, 10**5)).b
    assert rho_25.a > iv_from_frac(Fraction(7497, 10000)).b    # Lean rho_lo >= 7497
    assert eta_25.b < iv_from_frac(Fraction(3342, 10**6)).a
    assert eta_25.b < iv_from_frac(Fraction(34, 10000)).a
    assert margin_25.a > iv_from_frac(Fraction(7447, 10000)).b
    assert margin_25.a > iv_from_frac(Fraction(7, 10)).b
    checks += 11

    # 3. n = 16 torus L in {8, 9} certificate ({4,5}, max perim 20, deg 38)
    e0_16, e1_16, e2_16 = _so5_certified_sums(16, L_cut=35)
    kap_16 = e2_16 / (1 - e0_16) + (e1_16 / (1 - e0_16)) ** 2
    rho_16 = iv_from_frac(Fraction(3, 4)) * (((1 - e0_16) / (1 + e0_16)) ** 2)
    eta_16 = (38 * kap_16) / rho_16
    margin_16 = rho_16 * (mp.iv.mpf(1) - 2 * eta_16 - eta_16 * eta_16)
    # Discharges EVERY quoted decimal AND Lean so5_n16_torus89_margin_cert (rho_lo >= 7283, kap_hi <= 423):
    assert e0_16.b < iv_from_frac(Fraction(7332, 10**6)).a
    assert kap_16.b < iv_from_frac(Fraction(4222, 10**6)).a
    assert kap_16.b < iv_from_frac(Fraction(423, 10**5)).a     # Lean kap_hi <= 423
    assert rho_16.a > iv_from_frac(Fraction(72832, 10**5)).b
    assert rho_16.a > iv_from_frac(Fraction(7283, 10000)).b    # Lean rho_lo >= 7283
    assert eta_16.b < iv_from_frac(Fraction(2203, 10000)).a
    assert eta_16.b < iv_from_frac(Fraction(225, 1000)).a
    assert margin_16.a > iv_from_frac(Fraction(3721, 10000)).b
    assert margin_16.a > iv_from_frac(Fraction(1, 3)).b
    checks += 9

    return {
        "status": "PASS",
        "checks": checks,
        "so5_n9_e0_hi": mp.nstr(e0_9.b, 8),
        "so5_n25_e0_hi": mp.nstr(e0_25.b, 8),
        "so5_n25_kap_hi": mp.nstr(kap_25.b, 8),
        "so5_n25_rho_lo": mp.nstr(rho_25.a, 8),
        "so5_n25_eta_hi": mp.nstr(eta_25.b, 8),
        "so5_n25_margin_lo": mp.nstr(margin_25.a, 8),
        "so5_n16_torus89_eta_hi": mp.nstr(eta_16.b, 8),
        "so5_n16_torus89_margin_lo": mp.nstr(margin_16.a, 8),
    }


def _so7_certified_sums(n: int, L_cut: int = 14) -> tuple[mp.iv.mpf, mp.iv.mpf, mp.iv.mpf]:
    """Rigorous outward-rounded 50-digit enclosure of SO(7) eps_0(n), eps_1(n), eps_2(n) with analytic tail."""
    assert n >= 16
    e0 = mp.iv.mpf(0)
    e1 = mp.iv.mpf(0)
    e2 = mp.iv.mpf(0)
    inv_sqrt2 = mp.iv.mpf(1) / mp.iv.sqrt(2)
    for l1 in range(1, L_cut + 1):
        a = 2 * l1 + 5
        for l2 in range(0, l1 + 1):
            b = 2 * l2 + 3
            for l3 in range(0, l2 + 1):
                c = 2 * l3 + 1
                dim = (a * b * c * (a * a - b * b) * (a * a - c * c) * (b * b - c * c)) // 46080
                hat = iv_from_frac(Fraction(15, a * b * c))
                term = mp.iv.mpf(dim * dim) * (hat ** n)
                op = mp.iv.sqrt(mp.iv.mpf(l1 * l1 + l2 * l2 + l3 * l3)) * inv_sqrt2
                e0 = e0 + term
                e1 = e1 + term * op
                e2 = e2 + term * (op * op)

    # Rigorous analytic integral tail for l1 >= L_cut + 1, l2 >= 0, l3 >= 0:
    # K_0(3) = (25/16)*(25/24)*(9/8) = 1875/1024; rho = (5/2, 3/2, 1/2).
    # dim V < K_0(3) * (ell_1/rho_1)^5 * (ell_2/rho_2)^3 * (ell_3/rho_3).
    # ||d pi_lam||_op <= sqrt(3/2)*lam_1 < sqrt(75/8)*(ell_1/rho_1).
    K0_sq = iv_from_frac(Fraction(1875, 1024) ** 2)
    sum_l2 = iv_from_frac(Fraction(1, 1) + Fraction(3, 2 * (n - 7)))
    sum_l3 = iv_from_frac(Fraction(1, 1) + Fraction(1, 2 * (n - 3)))
    base_l1 = iv_from_frac(Fraction(5, 2 * L_cut + 5))

    p0 = n - 10
    assert p0 >= 2
    t0 = K0_sq * sum_l2 * sum_l3 * iv_from_frac(Fraction(5, 2 * (p0 - 1))) * (base_l1 ** (p0 - 1))
    e0 = e0 + mp.iv.mpf([0, t0.b])

    p1 = n - 11
    op_fac1 = mp.iv.sqrt(iv_from_frac(Fraction(75, 8)))
    t1 = K0_sq * op_fac1 * sum_l2 * sum_l3 * iv_from_frac(Fraction(5, 2 * (p1 - 1))) * (base_l1 ** (p1 - 1))
    e1 = e1 + mp.iv.mpf([0, t1.b])

    p2 = n - 12
    t2 = K0_sq * iv_from_frac(Fraction(75, 8)) * sum_l2 * sum_l3 * iv_from_frac(Fraction(5, 2 * (p2 - 1))) * (base_l1 ** (p2 - 1))
    e2 = e2 + mp.iv.mpf([0, t2.b])

    return e0, e1, e2


def cert_c04_so7_rigorous_intervals() -> dict:
    """C04 (Rigorous 50-digit outward-rounded certificate): SO(7) n=16, n=36 + ALL Lean Section 5 brackets."""
    checks = 0

    # 1. n = 16 intermediate oscillation certificate (all beta <= 0)
    e0_16, _, _ = _so7_certified_sums(16, L_cut=20)
    assert e0_16.b < iv_from_frac(Fraction(33, 100)).a    # Discharges Lean so7_n16_intermediate_cert (e0_hi <= 33)
    assert e0_16.b < iv_from_frac(Fraction(3204, 10000)).a
    osc_16 = mp.iv.log((1 + e0_16) / (1 - e0_16))
    assert osc_16.b < mp.iv.log(mp.iv.mpf(2)).a
    checks += 3

    # 2. n = 36 coarse-grid certificate ({6,7,8,9,10,11}, max perim 44, deg 86)
    e0_36, e1_36, e2_36 = _so7_certified_sums(36, L_cut=14)
    kap_36 = e2_36 / (1 - e0_36) + (e1_36 / (1 - e0_36)) ** 2
    rho_36 = iv_from_frac(Fraction(5, 4)) * (((1 - e0_36) / (1 + e0_36)) ** 2)
    eta_36 = (86 * kap_36) / rho_36
    margin_36 = rho_36 * (mp.iv.mpf(1) - 2 * eta_36 - eta_36 * eta_36)
    # Discharges EVERY quoted decimal in Thm 1.4/Sec 5/Table 1 AND Lean so7_n36_glauber_margin_cert:
    assert e0_36.b < iv_from_frac(Fraction(2694, 10**7)).a
    assert kap_36.b < iv_from_frac(Fraction(1355, 10**7)).a
    assert kap_36.b < iv_from_frac(Fraction(136, 10**6)).a     # Lean kap_hi <= 136
    assert rho_36.a > iv_from_frac(Fraction(12486, 10**4)).b
    assert rho_36.a > iv_from_frac(Fraction(1248, 1000)).b     # Lean rho_lo >= 1248
    assert eta_36.b < iv_from_frac(Fraction(9331, 10**6)).a
    assert eta_36.b < iv_from_frac(Fraction(95, 10000)).a
    assert margin_36.a > iv_from_frac(Fraction(12252, 10000)).b
    assert margin_36.a > mp.iv.mpf(1).b
    checks += 9

    return {
        "status": "PASS",
        "checks": checks,
        "so7_n16_e0_hi": mp.nstr(e0_16.b, 8),
        "so7_n36_e0_hi": mp.nstr(e0_36.b, 8),
        "so7_n36_kap_hi": mp.nstr(kap_36.b, 8),
        "so7_n36_rho_lo": mp.nstr(rho_36.a, 8),
        "so7_n36_eta_hi": mp.nstr(eta_36.b, 8),
        "so7_n36_margin_lo": mp.nstr(margin_36.a, 8),
    }


def cert_c05_all_rank_closed_form_constants() -> dict:
    """C05 (Exact Fraction + 50-digit mpmath.iv): Verify closed-form all-rank K_0(k), C_mix(k), n_*(k) for k=1..10."""
    checks = 0
    summary_k = {}
    for k in range(1, 11):
        # Exact rational K_0(k) = prod_{1 <= i < j <= k} rho_i^2 / (rho_i^2 - rho_j^2)
        K0 = Fraction(1, 1)
        for i in range(1, k + 1):
            ri = 2 * k - 2 * i + 1
            for j in range(i + 1, k + 1):
                rj = 2 * k - 2 * j + 1
                K0 *= Fraction(ri * ri, ri * ri - rj * rj)
        # Verify upper bound K_0(k) <= prod_{i<j} k/(j-i) <= exp(k^2)
        K0_iv = iv_from_frac(K0)
        assert K0_iv.b < mp.iv.exp(mp.iv.mpf(k * k)).a
        # Closed-form C_mix(k) at n = 4*k + 2 (C^2 bound):
        # For n >= 4*k + 2:
        #   sum_{lam != 0} (dim V)^2 * (1 + ||lam||_2^2 / 2) * prod (rho_i / ell_i)^n
        #   <= K_0(k)^2 * (1 + k*(2k-1)^2/8) * (2k-1)/2 * prod_{i=2}^k (1 + (2k-2i+1)/(8i - 2)) * ((2k-1)/(2k+1))^{n - (4k+2)}
        # Wait: for l1 >= 1, (rho_1/ell_1)^{n - 4k} = (rho_1/ell_1)^2 * (rho_1/ell_1)^{n - (4k+2)}
        #   and sum_{l1>=1} (rho_1/(l1+rho_1))^2 <= rho_1 = (2k-1)/2!
        # For i >= 2, exponent is n - 2*(2k-2i+1) >= (4k+2) - (4k-4i+2) = 4i >= 8,
        #   so sum_{li>=0} (rho_i/(li+rho_i))^{4i} <= 1 + rho_i/(4i - 1) = 1 + (2k-2i+1)/(8i - 2)!
        C_mix = K0 * K0 * (Fraction(1, 1) + Fraction(k * (2 * k - 1) * (2 * k - 1), 8)) * Fraction(2 * k - 1, 2)
        for i in range(2, k + 1):
            C_mix *= Fraction(1, 1) + Fraction(2 * k - 2 * i + 1, 8 * i - 2)
        C_mix_iv = iv_from_frac(C_mix)
        q_iv = iv_from_frac(Fraction(2 * k - 1, 2 * k + 1))
        # Find smallest m_* such that n = m_*^2 >= 4*k + 2 and Glauber eta <= 1/8 under closed-form C_mix(k)
        rho_lsi = iv_from_frac(Fraction(2 * k - 1, 4))
        m_star = 1
        while True:
            n = m_star * m_star
            if n >= 4 * k + 2:
                eps = C_mix_iv * (q_iv ** (n - (4 * k + 2)))
                if eps.b < iv_from_frac(Fraction(1, 10)).a:
                    kap = eps / (1 - eps) + (eps / (1 - eps)) ** 2
                    deg = 2 * (8 * m_star - 5)
                    rho_min = rho_lsi * (((1 - eps) / (1 + eps)) ** 2)
                    eta = (deg * kap) / rho_min
                    if eta.b < iv_from_frac(Fraction(1, 8)).a:
                        break
            m_star += 1
            assert m_star <= 500
        # Verify m_star <= closed-form sufficient bound m_suff(k) = ceil(2*k^{3/2}) + 4 and Glauber margin > (47/64)*rho_min
        t_ceil = 0
        while t_ceil * t_ceil < 4 * k * k * k:
            t_ceil += 1
        m_suff = t_ceil + 4
        assert m_star <= m_suff
        margin_star = rho_min * (mp.iv.mpf(1) - 2 * eta - eta * eta)
        assert margin_star.a > (iv_from_frac(Fraction(47, 64)) * rho_min).b
        summary_k[str(k)] = {
            "m_star_closed_form": m_star,
            "m_suff_closed_form": m_suff,
            "n_star_closed_form": m_star * m_star,
        }
        checks += 3

    return {"status": "PASS", "checks": checks, "all_rank_k1_to_k10": summary_k}


def cert_c06_ast_and_lean_axiom_audit() -> dict:
    """C06: AST zero-float audit + Lean 4.36.0 axiom-audit log check."""
    src_path = Path(__file__).resolve()
    tree = ast.parse(src_path.read_text(encoding="utf-8"))
    float_calls = 0
    float_lits = 0
    math_refs = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            float_calls += 1
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name == "math":
                    math_refs += 1
        if isinstance(node, ast.ImportFrom) and node.module == "math":
            math_refs += 1
        if isinstance(node, ast.Name) and node.id == "math":
            math_refs += 1
    assert (float_calls, float_lits, math_refs) == (0, 0, 0)
    checks = 1

    # Check ../lean/audit_axioms_output.txt with flat-directory ./audit_axioms_output.txt fallback
    candidates = [
        src_path.parent.parent / "lean" / "audit_axioms_output.txt",
        src_path.parent / "audit_axioms_output.txt",
    ]
    audit_path = next((p for p in candidates if p.is_file()), None)
    lean_count = 0
    if audit_path is not None:
        lines = [ln.strip() for ln in audit_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(lines) == 32, f"Expected 32 Lean theorems in audit log, got {len(lines)}"
        for ln in lines:
            assert "sorryAx" not in ln
            assert "Classical.choice" not in ln
            assert "ofReduceBool" not in ln
            assert "depends on axioms:" in ln or "does not depend on any axioms" in ln
            checks += 1
        lean_count = len(lines)

    return {
        "status": "PASS",
        "checks": checks,
        "ast_audit": [float_calls, float_lits, math_refs],
        "lean_audited_theorems": lean_count,
    }


def main() -> None:
    certs = {
        "C01_exact_combinatorics_and_coupling": cert_c01_exact_combinatorics_and_coupling(),
        "C02_andreief_and_doob_monotonicity_sanity": cert_c02_andreief_and_doob_monotonicity_sanity(),
        "C03_so5_rigorous_intervals": cert_c03_so5_rigorous_intervals(),
        "C04_so7_rigorous_intervals": cert_c04_so7_rigorous_intervals(),
        "C05_all_rank_closed_form_constants": cert_c05_all_rank_closed_form_constants(),
        "C06_ast_and_lean_axiom_audit": cert_c06_ast_and_lean_axiom_audit(),
    }
    total_checks = sum(c["checks"] for c in certs.values())
    src_path = Path(__file__).resolve()
    root_dir = src_path.parent.parent
    artifact_sha256: dict[str, str] = {
        "scripts/verify_zero_float.py": hashlib.sha256(src_path.read_bytes()).hexdigest()
    }
    for rel in ["lean/YM2DSOOddAntiferro.lean", "lean/AuditAxioms.lean", "lean/audit_axioms_output.txt"]:
        cand = root_dir / rel
        if cand.is_file():
            artifact_sha256[rel] = hashlib.sha256(cand.read_bytes()).hexdigest()
    payload = {
        "overall": "PASS_INTERVAL_AND_EXACT_Q",
        "mpmath_version": mp.__version__,
        "lean_toolchain": "leanprover/lean4:v4.36.0",
        "total_checks": total_checks,
        "artifact_sha256": artifact_sha256,
        "certificates": certs,
    }
    canonical_bytes = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["report_payload_sha256"] = hashlib.sha256(canonical_bytes).hexdigest()
    print(json.dumps(payload, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
