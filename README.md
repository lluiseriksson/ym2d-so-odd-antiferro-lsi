# ym2d-so-odd-antiferro-lsi

Companion machine-verification repository for:

> **All-Rank Antiferromagnetic $\mathrm{SO}(2k+1)$ Constant-Scale Mixing, Doob $h$-Transformed Non-Colliding Walk Monotonicity, and Linear-Exponent Log-Sobolev Inequalities on Open Boxes and Periodic Tori**
> Lluis Eriksson (Independent Researcher, Östersund, Sweden)

## Overview

This repository archives the complete manuscript source (`paper/ym2d_so_odd_antiferro_lsi.tex`), standalone pure-`Init` Lean 4.36.0 formalization (`lean/YM2DSOOddAntiferro.lean` + `lean/AuditAxioms.lean`), and 50-digit outward-rounded interval and exact-rational verification suite (`scripts/verify_zero_float.py` + `tests/test_certificates.py`).

### Main Results Verified

1. **Exact Andréief–Karlin–McGregor & Doob $h$-Transform Monotonicity (Theorem 1.1):** Proves $0 \le (-1)^{|\lambda|}\hat{w}_{-b}(\lambda) \le \prod_{i=1}^k \frac{2k - 2i + 1}{2\lambda_i + 2k - 2i + 1}$ for every integer $k \ge 1$, every antiferromagnetic coupling $\beta = -b \le 0$, and every irreducible representation $\lambda \in \widehat{\mathrm{SO}(2k+1)}$ via exact Vandermonde harmonicity $Q_b h = h$ and an explicit uniformized rate-$4k$ monotone coupling on the Weyl chamber $W_k$.
2. **All-Rank Constant-Scale $C^2$ Mixing Independent of $\beta \le 0$ (Theorem 1.2):** Explicit Ricci curvature $\mathrm{Ric} = \frac{2k-1}{4} g_{\mathrm{HS}}$ ($\rho_{\mathrm{LSI}} \ge \frac{2k-1}{4}$) and explicit closed-form mixing bound $\|w_{-b}^{*n} - 1\|_{C^2} \le \frac{3}{2} C_{\mathrm{mix}}(k)(\frac{2k-1}{2k+1})^{n-(4k+2)}$ for all $n \ge 4k+2$ and $b \ge 0$.
3. **All-Rank Linear-Exponent LSI on Open Boxes $\Lambda_L$ and Periodic Tori $\mathbb{T}_L^2$ (Theorem 1.3):** Proves zero coarse-scale topological freezing on $\mathbb{T}_L^2$ at $\beta \le 0$ ($C_{\mathrm{coarse}} \le \frac{16}{2k-1}$ for all $L \ge 2m_*(k)$) and $C_{\mathrm{LS}}(\mu_{\Omega_L, \mathrm{SO}(2k+1), \beta}) \le C_1(k)(1+|\beta|)^2 e^{C_0(k)|\beta|}$ for all $L \ge 1, \beta \le 0$ on both $\Lambda_L$ and $\mathbb{T}_L^2$.
4. **Fully Explicit Non-Asymptotic $\mathrm{SO}(5)$ and $\mathrm{SO}(7)$ Bounds (Theorem 1.4):**
   - $\mathrm{SO}(5)$ ($k=2$): $6.3\cdot 10^7(1+|\beta|)^4 e^{200|\beta|}$ on $\Lambda_L$ ($L \ge 1$) and $\mathbb{T}_L^2$ ($L \ge 8$; $\frac{4}{3}e^{392|\beta|}$ for $1 \le L \le 7$).
   - $\mathrm{SO}(7)$ ($k=3$): $1.1\cdot 10^7(1+|\beta|)^4 e^{588|\beta|}$ on $\Lambda_L$ ($L \ge 1$) and $\mathbb{T}_L^2$ ($L \ge 12$; $\frac{4}{5}e^{1452|\beta|}$ for $1 \le L \le 11$).

## Exact Scope of Machine Verification

- **Lean 4.36.0 (`lean/YM2DSOOddAntiferro.lean`, 32 public theorems, 0 external imports):** Compiled under `-DwarningAsError=true` and audited via `lean/AuditAxioms.lean` with `0 sorryAx`, `0 Classical.choice`, and `0 Lean.ofReduceBool`. Certifies discrete algebraic, coupling-monotonicity, Frobenius/torus partition, and $k=2$ general / $k=3$ witness harmonicity theorems over `Nat`, plus cleared-denominator integer checks whose 8 numerical bracket parameters are free `Nat` hypotheses not discharged in Lean. Lean certifies **no** real-number or transcendental inequality.
- **50-Digit Outward-Rounded Interval & Exact-Rational Verifier (`scripts/verify_zero_float.py`, 1,378 checks):** Uses `mpmath.iv` (`dps = 50`) and exact Python `fractions.Fraction` with `AST_AUDIT = (0, 0, 0)` (zero `float()` calls, zero float literals, zero `math` references; full JSON report and SHA-256 hash archived in `certificates/report.json`). Explicitly asserts every quoted $\mathrm{SO}(5)/\mathrm{SO}(7)$ decimal bound and discharges all 8 Lean Section 5 bracket parameters one-to-one with rigorous analytic tail bounds (`C03`–`C04`), verifies exact combinatorics/coupling (`C01`), finite-grid bound and Doob covering-pair monotonicity sanity checks (`C02`), all-rank closed-form constants including $m_*(k) \le \lceil 2k^{3/2}\rceil + 4$ (`C05`), and the AST + 32-theorem Lean axiom-audit log (`C06`).

## Reproducing Locally

```bash
cd lean && lake build && lake env lean AuditAxioms.lean > audit_axioms_output.txt
cd .. && python3 scripts/verify_zero_float.py && pytest -v -W error tests/
```

## License

- Code and Lean formalization: **MIT License** (`LICENSE`).
- Manuscript (`paper/ym2d_so_odd_antiferro_lsi.tex`): **CC-BY-4.0**.
