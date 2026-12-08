#!/usr/bin/env python3
"""
Generate 3 publication-grade 300-DPI STIX figures for:
  "Sporadic Conway-Golay Exclusion Cascades, Self-Dual Higman-Sims Antidistinguishability,
   Universal SRG-Complement Saturation, Non-Divisor Stabilizer Magic Necessity, and
   Prime-Dimension -2 Weyl-Heisenberg Integrality Gaps"

Author: Lluis Eriksson (editor@airr.science)
License: MIT
"""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "stix",
    "font.size": 10.2,
    "axes.titlesize": 11.0,
    "axes.labelsize": 10.2,
    "legend.fontsize": 8.3,
    "xtick.labelsize": 9.2,
    "ytick.labelsize": 9.2,
    "axes.linewidth": 0.9,
    "savefig.dpi": 300,
})

OUT_DIR = Path(__file__).resolve().parent.parent / "paper" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def fig1_conway_golay_srg_complement_tower() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), constrained_layout=True)

    # Panel (a): Sporadic alpha = 1/5 Conway -> Higman-Sims -> ETF(126,21) cascade vs alpha = 1/3
    # Plot complement sizes m = q^2(q^2-1)/(t(t+1)) and regular degree kappa(q, t)
    levels = ["Conway\nETF(276,23)", "Higman-Sims\nETF(176,22)\n(self-dual)", "Unital\nETF(126,21)"]
    x = np.arange(len(levels))
    k_sam = [176, 126, 96]
    k_ach = [176, 126, 90]
    width = 0.34
    b1 = ax1.bar(x - width / 2, k_sam, width, color="#d0dbe8", edgecolor="#0d4f8b", lw=1.2,
                 hatch="///", label=r"Samuelson ceiling $k_{\mathrm{Sam}}(n,d)$")
    b2 = ax1.bar(x + width / 2, k_ach, width, color="#8b1e3f", edgecolor="black", lw=1.0,
                 label=r"Exact Golay/Leech POVM $k_{\mathrm{ach}}$")

    for xi, ks, ka, comp in zip(x, k_sam, k_ach, ["HS SRG(100,22,0,6)\n(4,071 POVM)", "HoSi SRG(50,7,0,1)\n(176 self-dual)", "90 < 96 (no real\nETF(96,20); 175 POVM)"]):
        ax1.text(xi - width / 2, ks + 4, f"{ks}", ha="center", va="bottom", fontsize=9.0, color="#0d4f8b", weight="bold")
        ax1.text(xi + width / 2, ka + 4, f"{ka}", ha="center", va="bottom", fontsize=9.0, color="#8b1e3f", weight="bold")
        ax1.text(xi, ka * 0.48 if xi < 2 else ka * 0.40, comp, ha="center", va="center",
                 fontsize=7.6, color="black",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#888888", alpha=0.92))

    ax1.set_xticks(x)
    ax1.set_xticklabels(levels)
    ax1.set_ylim(0, 215)
    ax1.set_ylabel(r"Excluded states $k$")
    ax1.set_title(r"(a) Exact Golay $\mathcal{G}_{24}$ Exclusion Tower ($\alpha = 1/5$)")
    ax1.grid(True, axis="y", ls=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.95)

    # Panel (b): Universal SRG-Complement Spectrum & Obstruction Map (lambda vs t = q^2 - d)
    # Plot kappa(q, t) for 1 <= t <= q, and lambda(q, t) strictly for 1 <= t <= q - 1 (where edges exist!)
    t5 = np.array([1, 2, 3, 4, 5])
    k5 = np.array([92, 22, 7, 2, 0])
    lam5 = np.array([10, 0, 0, 1])
    t3 = np.array([1, 2, 3])
    k3 = np.array([7, 1, 0])
    lam3 = np.array([-2, 0])

    ax2.axhline(0.0, color="black", lw=1.0, ls="-", alpha=0.6)
    ax2.plot(t5, k5, "-o", color="#8b1e3f", lw=2.2, ms=7.2, label=r"$q=5$: degree $\kappa(5, t)$")
    ax2.plot(t5[:-1], lam5, "--s", color="#d95f02", lw=1.8, ms=6.2, label=r"$q=5$: $\lambda(5, t)$ ($1 \leq t \leq 4$)")
    ax2.plot(t3, k3, "-^", color="#0d4f8b", lw=2.1, ms=7.2, label=r"$q=3$: degree $\kappa(3, t)$")
    ax2.plot(t3[:-1], lam3, ":D", color="#1b9e77", lw=1.9, ms=6.5, label=r"$q=3$: $\lambda(3, t)$ ($\lambda(3,1)=-2 < 0$)")

    ax2.annotate(r"HS $(100,22,0,6)$", xy=(2, 22), xytext=(2.35, 38),
                 arrowprops=dict(arrowstyle="->", color="#8b1e3f", lw=1.0),
                 fontsize=8.3, color="#8b1e3f", weight="bold")
    ax2.annotate(r"HoSi $(50,7,0,1)$", xy=(3, 7), xytext=(3.3, 21),
                 arrowprops=dict(arrowstyle="->", color="#8b1e3f", lw=1.0),
                 fontsize=8.3, color="#8b1e3f", weight="bold")
    ax2.annotate(r"Obstruction: $\lambda = -2 < 0$" + "\n" + r"at $(q=3, d=8, t=1)$",
                 xy=(1, -2), xytext=(1.55, -13.5),
                 arrowprops=dict(arrowstyle="->", color="#1b9e77", lw=1.1),
                 fontsize=8.2, color="#126e52", weight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#eefaf4", ec="#1b9e77", alpha=0.95))
    ax2.annotate(r"Empty $\overline{K}_m$ ($\kappa=0$ at $t=q$)", xy=(5, 0), xytext=(3.15, -11.5),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9),
                 fontsize=8.0, color="#333333")

    ax2.set_xticks([1, 2, 3, 4, 5])
    ax2.set_xlabel(r"Welch-pole offset $t = q^2 - d$")
    ax2.set_ylabel(r"Complement graph invariant ($\kappa, \lambda$)")
    ax2.set_ylim(-18, 102)
    ax2.set_title(r"(b) Universal SRG-Complement Invariants & $\lambda < 0$ Obstruction")
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.95)

    fig.savefig(OUT_DIR / "fig1_conway_golay_srg_complement_tower.png")
    plt.close(fig)


def fig2_hoggar_504_stabilizers_and_bargmann() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

    # Panel (a): Exact dichotomy across all 1080 3-qubit stabilizers + 24-slice Gram spectrum
    cats = ["0 zeros\n(non-annihilating)", "24 zeros\n(63 complete ONBs)"]
    cnts = [576, 504]
    cols = ["#7a8b99", "#0d4f8b"]
    bars = ax1.bar(cats, cnts, width=0.48, color=cols, edgecolor="black", lw=1.1)
    for b, c in zip(bars, cnts):
        ax1.text(b.get_x() + b.get_width() / 2, c + 14, f"{c}", ha="center", va="bottom",
                 fontsize=10.5, weight="bold")
    ax1.set_ylim(0, 760)
    ax1.set_ylabel(r"Number of $3$-qubit stabilizer states (total $1{,}080$)")
    ax1.set_title(r"(a) Exact Stabilizer Zero-Count Dichotomy on Hoggar SIC")
    ax1.grid(True, axis="y", ls=":", alpha=0.45)

    # Inset showing the non-flat Gram spectrum of every 24-state stabilizer slice
    ax1.text(
        0.50, 0.96,
        r"Every $24$-slice Gram operator $G_{24}$ obeys:" + "\n" +
        r"$\mathrm{spec}(G_{24}) = (4^4,\; (8/3)^3,\; 0^{17})$" + "\n" +
        r"$\mathrm{Tr}(G_{24}) = 24,\quad \mathrm{Tr}(G_{24}^2) = 256/3$",
        transform=ax1.transAxes, ha="center", va="top", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.32", fc="#f3f7fc", ec="#0d4f8b", alpha=0.95),
    )

    # Panel (b): 2-transitive Bargmann triple-product census + empirical random 7-subset hyperplane ceiling
    z_vals = np.array([0, 4, 6, 7, 8, 9, 12, 16, 24])
    z_freq = np.array([16183, 158, 398, 19, 423, 1211, 1115, 2527, 5446]) / 27480.0 * 100.0
    ax2.bar(z_vals, z_freq, width=0.85, color="#8b1e3f", edgecolor="black", lw=0.8, alpha=0.88,
            label=r"Empirical full-rank $7$-subsets ($N = 27{,}480$)")
    ax2.axvline(24, color="#0d4f8b", ls="--", lw=1.8, label=r"Max attained: $k = 24$ ($504$ stabilizers)")
    ax2.axvline(28, color="#d95f02", ls=":", lw=2.0, label=r"Samuelson ceiling $k_{\mathrm{Sam}}(64,8) = 28$")
    ax2.axvspan(24.5, 28.5, color="#fde8e8", alpha=0.55)
    ax2.text(26.5, 28.0, "Zero hits\nin $25..28$", ha="center", va="center", fontsize=8.1,
             color="#8b1e3f", weight="bold")
    ax2.text(
        0.47, 0.72,
        r"$2$-transitive Bargmann balance" + "\n" +
        r"(all $63$ pairs $(0,j)$ identical):" + "\n" +
        r"$(n_{+1}, n_{-1}, n_{+i}, n_{-i}) = (24, 6, 16, 16)$",
        transform=ax2.transAxes, ha="center", va="center", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#8b1e3f", alpha=0.94),
    )
    ax2.set_xlim(-1.2, 29.5)
    ax2.set_ylim(0, 68)
    ax2.set_xlabel(r"Hyperplane zero count $|\{i \in [64] : \langle v \vert s_i \rangle = 0\}|$")
    ax2.set_ylabel(r"Share of full-rank $7$-subset hyperplanes (%)")
    ax2.set_title(r"(b) Hoggar Hyperplane Census & Bargmann Invariants")
    ax2.grid(True, axis="y", ls=":", alpha=0.45)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.56, 0.99), frameon=True, framealpha=0.95)

    fig.savefig(OUT_DIR / "fig2_hoggar_504_stabilizers_and_bargmann.png")
    plt.close(fig)


def fig3_nondivisor_magic_and_prime_minus2_gaps() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), constrained_layout=True)

    # Panel (a): Non-local stabilizer magic M_2(|Psi_{d,r}>) across d = 2..10 for r=2, r=3, r=d-1
    ds = np.arange(2, 11)
    m2_r2 = []
    m2_r3 = []
    m2_dm1 = []
    for d in ds:
        def calc_m2(dim: int, r: int) -> float:
            w = [1.0]
            for j in range(1, r):
                w.append(w[-1] * (math.sin(math.pi * (r - j) / dim) ** 2) / (math.sin(math.pi * j / dim) ** 2))
            lam = np.array(w) / np.sum(w)
            lp = np.zeros(dim); lp[:r] = lam
            s4 = 0.0
            for a in range(dim):
                vec = np.array([math.sqrt(lp[(j + a) % dim] * lp[j]) for j in range(dim)])
                dft = np.fft.fft(vec)
                s4 += dim * float(np.sum(np.abs(dft) ** 4))
            return -math.log2(s4 / (dim * dim))
        m2_r2.append(calc_m2(int(d), 2))
        m2_r3.append(calc_m2(int(d), 3) if d >= 3 else np.nan)
        m2_dm1.append(calc_m2(int(d), int(d) - 1))

    ax1.axhline(1.0, color="#555555", ls="--", lw=1.3, alpha=0.75, label=r"Exact $1$-bit reference ($M_2 = 1$)")
    ax1.plot(ds, m2_r2, "-o", color="#0d4f8b", lw=2.3, ms=7.0, label=r"$r = 2$: $M_2(\vert\Psi_{d,2}\rangle) = 1$ for all $d \geq 3$")
    ax1.plot(ds[1:], m2_r3[1:], "-s", color="#8b1e3f", lw=2.0, ms=6.2, label=r"$r = 3$: $M_2(\vert\Psi_{d,3}\rangle)$ ($0$ at $d=3$)")
    ax1.plot(ds, m2_dm1, "-^", color="#1b9e77", lw=2.0, ms=6.4, label=r"$r = d - 1$ (non-divisor for all $d \geq 3$)")
    ax1.annotate(r"Stabilizer collapse" + "\n" + r"$M_2 = 0$ at $r = d$", xy=(2, 0.0), xytext=(2.8, 0.22),
                 arrowprops=dict(arrowstyle="->", color="#0d4f8b", lw=1.0),
                 fontsize=8.2, color="#0d4f8b", weight="bold")
    ax1.annotate(r"Exact $1$-bit plateau" + "\n" + r"for every $d \geq 3$", xy=(7, 1.0), xytext=(5.5, 1.13),
                 arrowprops=dict(arrowstyle="->", color="#0d4f8b", lw=1.0),
                 fontsize=8.2, color="#0d4f8b", weight="bold")
    ax1.set_xticks(ds)
    ax1.set_ylim(-0.08, 1.28)
    ax1.set_xlabel(r"Local Hilbert-space dimension $d$")
    ax1.set_ylabel("Non-local 2-Rényi stabilizer magic $M_2$ (bits)")
    ax1.set_title(r"(a) Non-Divisor Magic Necessity & Exact $1$-Bit Law")
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.95)

    # Panel (b): Prime p = 7 staircase & infinite prime p >= 7 strict -2 integrality gap at r = p - 3
    rs = np.arange(1, 8)
    floor7 = np.array([42, 45, 46, 47, 47, 47, 48])
    qbin7 = np.array([42, 43, 44, 45, 46, 47, 48])
    upper7 = np.array([42, 45, 45, 45, 46, 47, 48])  # proved upper bounds (r=3 <= 45, r=4 = 45, r=5 = 46!)

    ax2.plot(rs, floor7, "--s", color="#555555", lw=1.8, ms=6.5, label=r"Min-entropy floor $\lfloor 49 - 7/r \rfloor$")
    ax2.plot(rs, qbin7, "-o", color="#0d4f8b", lw=2.3, ms=7.2, label=r"Palindromic $q$-binomial $42 + r - 1$")
    # Highlight exact proved gaps at r=4 (-2) and r=5 (-1)
    ax2.annotate("", xy=(4, 45.08), xytext=(4, 46.92),
                 arrowprops=dict(arrowstyle="<->", color="#8b1e3f", lw=2.0))
    ax2.annotate("Strict $-2$ gap\n$45 < 47$ (exact)", xy=(3.96, 46.0), xytext=(2.42, 46.45),
                 arrowprops=dict(arrowstyle="->", color="#8b1e3f", lw=1.0),
                 color="#8b1e3f", fontsize=8.1, va="center", weight="bold",
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#8b1e3f", alpha=0.92))
    ax2.annotate("", xy=(5, 46.08), xytext=(5, 46.92),
                 arrowprops=dict(arrowstyle="<->", color="#d95f02", lw=1.8))
    ax2.annotate("$-1$ gap\n(exact)", xy=(5.04, 46.5), xytext=(5.55, 45.85),
                 arrowprops=dict(arrowstyle="->", color="#d95f02", lw=1.0),
                 color="#d95f02", fontsize=8.0, va="center", weight="bold",
                 bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#d95f02", alpha=0.92))
    # Highlight proved upper bound at r = 3 (<= 45 < 46)
    ax2.scatter([3], [45], marker="v", s=80, color="#8b1e3f", zorder=6, label=r"Proved $3$-term cap ($k_{\max}(7,3) \leq 45$)")

    ax2.text(
        0.54, 0.16,
        r"For every prime $p \geq 7$ at $r = p - 3$:" + "\n" +
        r"$k_{\max}(p, p{-}3) = p^2 - 4 < p^2 - 2 = \lfloor p^2 - \frac{p}{p-3}\rfloor$",
        transform=ax2.transAxes, ha="center", va="center", fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.28", fc="#fdf2f4", ec="#8b1e3f", alpha=0.95),
    )

    ax2.set_xticks(rs)
    ax2.set_ylim(41.2, 49.0)
    ax2.set_xlabel("Probe Schmidt rank $r$ ($p = 7$, $49$ Weyl–Heisenberg channels)")
    ax2.set_ylabel(r"Conclusive channel exclusion $k$")
    ax2.set_title(r"(b) Prime $p = 7$ Staircase & Universal $-2$ Gaps ($p \geq 7$)")
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95)

    fig.savefig(OUT_DIR / "fig3_nondivisor_magic_and_prime_minus2_gaps.png")
    plt.close(fig)


if __name__ == "__main__":
    fig1_conway_golay_srg_complement_tower()
    fig2_hoggar_504_stabilizers_and_bargmann()
    fig3_nondivisor_magic_and_prime_minus2_gaps()
    print("C18_FIGURES_GENERATED_OK")
