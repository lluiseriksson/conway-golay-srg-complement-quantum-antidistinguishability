# Sporadic Conway–Golay Exclusion Cascades, Self-Dual Higman–Sims Antidistinguishability, Universal SRG-Complement Saturation, Non-Divisor Stabilizer Magic Necessity, and Prime-Dimension $-2$ Weyl–Heisenberg Integrality Gaps

**Author:** Lluis Eriksson (`editor@airr.science`)  
**License:** MIT

## Overview

This repository contains the self-contained LaTeX manuscript, standalone zero-import Lean 4.36.0 formalization (`32` theorems), AST-audited zero-float exact-$\mathbb{Q}$ verifier (`16` checks), adversarial `pytest` suite, and 300-DPI STIX figure generator addressing Open Problems 8.1–8.3 of `ARR-2026-3HDG23CMWZ9JJT86`.

### Core Theorems
1. **Theorem 3.1 (Sporadic $\alpha = 1/5$ Conway–Golay Exclusion Tower & Self-Dual Higman–Sims $\mathrm{ETF}(176, 22)$):** Pure-integer binary Golay $\mathcal{G}_{24}$ / Leech construction of Conway's $\mathrm{ETF}(276, 23)$ with an exact 2-orbit integer $176$-exclusion POVM ($4 W_{23} + W_{4048} \mapsto 43{,}200 P_{v_0^\perp}$) leaving Higman–Sims $\mathrm{SRG}(100, 22, 0, 6)$; exact **self-duality** of $\mathrm{ETF}(176, 22)$ under $126$-antidistinguishability ($\sum n_i n_i^T = 640 P_{S_{22}}$) leaving Hoffman–Singleton $\mathrm{SRG}(50, 7, 0, 1)$; and an exact $175$-outcome $90$-exclusion POVM on $\mathrm{ETF}(126, 21)$ proving $90 \le k_{\max}(\mathrm{ETF}_{126, 21}) < 96$.
2. **Theorem 4.1 (Universal SRG-Complement Saturation Criterion & Negative-$\lambda$ Obstruction):** Closed-form regular complement degree $\kappa(q, t)$ and eigenvalues $(\kappa^1, (\frac{q-1}{2})^{m-d}, (-s)^{d-1})$ for every constant-overlap real ETF saturation ($\alpha = 1/q$, $t = q^2 - d$), unifying $\overline{K}_6, 6K_2, \overline{K}_{20}, 10K_3, \mathrm{HoSi}(50,7,0,1), \mathrm{HS}(100,22,0,6)$ and proving the direct obstruction $\lambda(3, 1) = -2 < 0$ at $(q = 3, d = 8)$.
3. **Theorem 5.1 (Hoggar SIC $504 = 63 \times 8$ Stabilizer Dichotomy & $2$-Transitive Bargmann Invariants):** Exact $\mathbb{Q}(i)$ census of all $1{,}080$ $3$-qubit stabilizer states against the $64$-state Hoggar SIC ($504$ with $24$ zeros forming $63$ complete ONBs; $576$ with $0$ zeros), exact non-flat Gram spectrum $(4^4, (\frac{8}{3})^3, 0^{17})$, and $2$-transitive Bargmann balance $(24, 6, 16, 16)$ across all $63$ pairs.
4. **Theorem 6.1 (Non-Divisor Stabilizer Magic Necessity, Exact $1$-Bit Law, and Infinite Prime $-2$ Integrality Gaps):** Proof that every bipartite stabilizer state in $\mathbb{C}^d \otimes \mathbb{C}^d$ has Schmidt rank $r \mid d$ (forcing $M_2 > 0$ at every non-divisor rank $r \nmid d$), exact closed-form proof that $M_2(\ket{\Psi_{d, 2}}) = 1$ bit for every $d \ge 3$ (versus $0$ at $d = 2$), and an infinite family of strict $-2$ integrality gaps $k_{\max}(p, p - 3) = p^2 - 4 < p^2 - 2 = \lfloor p^2 - p/(p-3)\rfloor$ for every prime $p \ge 7$.

## Reproducibility
```bash
lean -DwarningAsError=true lean/ConwayGolaySrgAntidistinguishability.lean
python3 verify_conway_golay_srg.py
pytest -q tests/test_adversarial.py
python3 scripts/generate_figures.py
cd paper && pdflatex -interaction=nonstopmode main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```
