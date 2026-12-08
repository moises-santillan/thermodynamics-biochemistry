"""Figures for Parts V and VI (Chapters 14–22). Uses fixed random seeds."""
import numpy as np
from scipy.stats import poisson, nbinom, norm
from figstyle import (plt, C, figure, save, blank, box, node, arrow,
                      smooth_landscape, gillespie, write_registry)

rng = np.random.default_rng(2024)

# ======================= Chapter 14 ========================================
ch = "15-markov-processes.qmd"
al, be = 0.5, 2.0
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.3), gridspec_kw={"width_ratios": [2.3, 1]})
T, X = gillespie([1], np.array([[1], [-1]]), lambda x: np.array([be * (x[0] == 0), al * (x[0] == 1)]), 30, rng)
ax.step(T, X[:, 0], where="post", color=C["blue"])
ax.set_yticks([0, 1]); ax.set_yticklabels(["B", "A"]); ax.set_xlabel("Time"); ax.set_ylim(-0.2, 1.2)
TL, XL = gillespie([1], np.array([[1], [-1]]), lambda x: np.array([be * (x[0] == 0), al * (x[0] == 1)]), 4000, rng)
d = np.diff(TL); inA = XL[:-1, 0] == 1
ax2.hist(d[inA], bins=np.linspace(0, 10, 26), density=True, color=C["sky"], label="simulated")
tt = np.linspace(0, 10, 200); ax2.plot(tt, al * np.exp(-al * tt), color="black", lw=1.2, label=r"$\alpha e^{-\alpha\tau}$")
ax2.set_xlabel(r"Dwell time in A, $\tau$"); ax2.set_ylabel("Density"); ax2.legend(fontsize=7)
save(fig, "ch15-telegraph", ch, "### Waiting times",
     "Left: one molecule switching between $A$ and $B$, simulated with the Gillespie algorithm ($\\alpha = 0.5$, $\\beta = 2$, so $\\bar P_A = 0.8$). Right: histogram of the dwell times in $A$ collected from a long trajectory, compared with the exponential density of @eq-exponential-dwell.")

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4), sharey=True)
for ax, N in zip(axs, [25, 250, 2500]):
    T, X = gillespie([0], np.array([[-1], [1]]), lambda x, N=N: np.array([al * x[0], be * (N - x[0])]), 4, rng)
    t = np.linspace(0, 4, 200)
    ax.step(T, X[:, 0] / N, where="post", lw=1, color=C["blue"], label="$n_A/n_T$")
    ax.plot(t, 0.8 * (1 - np.exp(-2.5 * t)), color="black", lw=1.2, label="deterministic")
    ax.set_title(f"$n_T$ = {N}"); ax.set_xlabel("Time")
axs[0].set_ylabel("Fraction in A"); axs[0].legend(fontsize=7, loc="lower right"); axs[0].set_ylim(0, 1.05)
save(fig, "ch15-many-molecules", ch, "### Many independent molecules",
     "Relaxation of $n_T$ molecules that all start in $B$ ($\\alpha = 0.5$, $\\beta = 2$). Each panel shows one Gillespie trajectory and the deterministic solution. The scatter shrinks as $1/\\sqrt{n_T}$; the relaxation time $1/(\\alpha+\\beta) = 0.4$ is the same in every panel.")

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.6))
tg = np.logspace(0, 4, 400)
for k in range(5):
    ev = np.cumsum(rng.exponential(1.0, 12000)); n = np.searchsorted(ev, tg, side="right")
    ax.plot(tg, n / tg, lw=0.9)
ax.plot(tg, 1 + 1 / np.sqrt(tg), "k--", lw=0.8); ax.plot(tg, np.maximum(1 - 1 / np.sqrt(tg), 0), "k--", lw=0.8, label=r"$1\pm1/\sqrt{\lambda t}$")
ax.set_xscale("log"); ax.set_xlabel(r"Observation time $\lambda t$"); ax.set_ylabel(r"Estimated rate $n(t)/t$ ($\lambda$ = 1)"); ax.set_ylim(0, 2.5); ax.legend(fontsize=7)
counts = np.array([np.searchsorted(np.cumsum(rng.exponential(1.0, 60)), 20.0) for _ in range(4000)])
kk = np.arange(0, 41); ax2.bar(kk, np.bincount(counts, minlength=41)[:41] / counts.size, width=1, color=C["sky"], label="simulated")
ax2.plot(kk, poisson.pmf(kk, 20), "o-", ms=2.5, color="black", lw=0.8, label="Poisson, mean 20")
ax2.set_xlabel("Events in a window $t = 20/\\lambda$"); ax2.set_ylabel("Probability"); ax2.legend(fontsize=7)
save(fig, "ch15-poisson", ch, "## The Poisson process",
     "Left: rate estimates $n(t)/t$ from five realizations of a Poisson process converge to $\\lambda$ only as $1/\\sqrt{\\lambda t}$ (dashed envelope); a 10 % estimate needs about 100 events. Right: the number of events in a fixed window is Poisson-distributed.")

fig, ax = figure(4.6, 3.0)
for k in range(4):
    T, X = gillespie([200], np.array([[-1]]), lambda x: np.array([1.0 * x[0]]), 8, rng)
    ax.step(T, X[:, 0], where="post", lw=1)
t = np.linspace(0, 8, 300); ax.plot(t, 200 * np.exp(-t), color="black", label="deterministic")
ax.set_yscale("log"); ax.set_ylim(0.8, 250); ax.set_xlabel("Time ($1/\\gamma$)"); ax.set_ylabel("Molecules remaining"); ax.legend()
save(fig, "ch15-decay", ch, "## Exponential decay",
     "Stochastic exponential decay of 200 molecules ($\\gamma = 1$, logarithmic axis). While many molecules remain, the trajectories follow the deterministic exponential. At low numbers they become irregular and go extinct at random, finite times, which the deterministic curve never does.")

# ======================= Chapter 15 ========================================
ch = "16-chemical-master-equation.qmd"
fig = plt.figure(figsize=(7.0, 3.8)); gs = fig.add_gridspec(3, 2, width_ratios=[1.7, 1], wspace=0.35)
lags = np.linspace(0, 30, 61); cols = [C["blue"], C["orange"], C["green"]]
axr = fig.add_subplot(gs[:, 1])
for r, gam in enumerate([0.05, 0.5, 5.0]):
    lam = 40 * gam; ax = fig.add_subplot(gs[r, 0])
    T, X = gillespie([40], np.array([[1], [-1]]), lambda x, l=lam, g=gam: np.array([l, g * x[0]]), 60, rng)
    ax.step(T, X[:, 0], where="post", lw=0.7, color=cols[r]); ax.set_ylim(15, 65); ax.set_xlim(0, 60)
    ax.text(0.99, 0.78, rf"lifetime {1/gam:g} min", transform=ax.transAxes, ha="right", fontsize=8)
    if r < 2: ax.set_xticklabels([])
    if r == 1: ax.set_ylabel("Copy number")
    if r == 2: ax.set_xlabel("Time (min)")
    TL, XL = gillespie([40], np.array([[1], [-1]]), lambda x, l=lam, g=gam: np.array([l, g * x[0]]), 3000 / max(gam, 0.5) * 0.5 + 400, rng)
    grid = np.arange(50, TL[-1], 0.25); ser = XL[np.searchsorted(TL, grid, side="right") - 1, 0] - 40.0
    ac = [np.mean(ser[: len(ser) - int(l / 0.25)] * ser[int(l / 0.25):]) / np.var(ser) for l in lags]
    axr.plot(lags, ac, "o", ms=2.5, color=cols[r]); lf = np.linspace(0, 30, 600); axr.plot(lf, np.exp(-gam * lf), color=cols[r], lw=1)
axr.set_xscale("symlog", linthresh=1); axr.set_xlabel("Lag $s$ (min)"); axr.set_ylabel("Autocorrelation"); axr.set_ylim(-0.15, 1.05)
axr.text(0.03, 0.04, r"lines: $e^{-\gamma s}$", transform=axr.transAxes, fontsize=8)
save(fig, "ch16-birth-death", ch, "## The birth–death process",
     "Three birth–death processes with the same mean (40 copies) and lifetimes $1/\\gamma$ of 20, 2 and 0.2 min. Left: trajectories. Right: measured autocorrelation functions (dots) and the prediction $e^{-\\gamma s}$ (lines). The stationary distributions are identical; the time scales differ a hundredfold.")

fig, ax = figure(4.4, 3.0)
T, X = gillespie([100], np.array([[1], [-1]]), lambda x: np.array([100.0, 1.0 * x[0]]), 3000, rng)
dt = np.diff(T); vals = X[:-1, 0]
bins = np.arange(50, 151)
h = np.array([dt[vals == b].sum() for b in bins]); h /= h.sum()
ax.bar(bins, h, width=1, color=C["sky"], label="Gillespie (time-weighted)")
ax.plot(bins, poisson.pmf(bins, 100), color="black", label="Poisson, mean 100")
ax.set_xlabel("Molecule count $n$"); ax.set_ylabel("Probability"); ax.legend(fontsize=8)
save(fig, "ch16-stationary", ch, "### Generating-function solution",
     "Stationary distribution of the birth–death process ($\\lambda/\\gamma = 100$). The time-weighted histogram of a long Gillespie trajectory matches the Poisson distribution @eq-bd-stationary.")

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4), sharey=True)
for ax, Om in zip(axs, [10, 100, 10000]):
    k, c0 = 1.0, 1.0
    T, X = gillespie([int(c0 * Om)], np.array([[-2]]), lambda x, Om=Om: np.array([k / Om * x[0] * (x[0] - 1)]), 4, rng)
    t = np.linspace(0, 4, 200); ax.step(T, X[:, 0] / Om, where="post", lw=1, color=C["blue"])
    ax.plot(t, c0 / (1 + 2 * k * c0 * t), color="black", lw=1.2); ax.set_title(rf"$\Omega$ = {Om}"); ax.set_xlabel("Time")
axs[0].set_ylabel(r"Concentration $n/\Omega$")
save(fig, "ch16-kurtz", ch, "## Moments and the deterministic limit",
     "The deterministic limit (Kurtz's theorem) for irreversible dimerization $2X\\to\\varnothing$. As the system size $\\Omega$ grows, stochastic trajectories of $n/\\Omega$ (blue) converge to the solution of the rate equation $\\dot c = -2kc^2$ (black).")

# ======================= Chapter 16 ========================================
ch = "17-brownian-motion.qmd"
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.8))
for k in range(8):
    axs[0].plot(np.cumsum(rng.choice([-1, 1], 400)), lw=0.8)
s = np.sqrt(np.arange(400)); axs[0].plot(2 * s, "--", color="black"); axs[0].plot(-2 * s, "--", color="black")
axs[0].set_xlabel("Step"); axs[0].set_ylabel("Position")
x = np.linspace(-6, 6, 300)
for tt in [0.5, 2, 8]: axs[1].plot(x, norm.pdf(x, 0, np.sqrt(2 * tt)), label=f"$Dt$ = {tt:g}")
axs[1].set_xlabel("$x$"); axs[1].set_ylabel("$p(x,t)$"); axs[1].legend(fontsize=8)
save(fig, "ch17-random-walk", ch, "## The random walk and diffusion",
     "Left: eight random walks with unit steps; the dashed curves mark $\\pm2\\sqrt n$, twice the standard deviation of the displacement. Right: the corresponding Gaussian solutions of the diffusion equation spread with variance $2Dt$.")

fig, ax = figure(4.6, 3.0)
xx = np.linspace(-2, 2.2, 400); U = 4 * (xx ** 2 - 1) ** 2 - 0.6 * xx
ax.plot(xx, U, color="black", label=r"$U(x)/k_\mathrm{B}T$")
p = np.exp(-U); ax.fill_between(xx, -1.5, -1.5 + 3.5 * p / p.max(), color=C["sky"], alpha=0.5, lw=0)
ax.text(1.55, 1.0, r"$p_\mathrm{eq}\propto e^{-U/k_\mathrm{B}T}$", fontsize=8, color=C["blue"])
ia = np.argmin(np.abs(xx + 1)); ib = np.argmin(np.abs(xx))
ax.plot([-1, 0], [U[ib], U[ib]], ":", color=C["grey"])
ax.annotate("", (-1, U[ib]), (-1, U[ia]), arrowprops=dict(arrowstyle="<->", color=C["red"]))
ax.text(-0.95, (U[ia] + U[ib]) / 2, r"$\Delta U$", color=C["red"]); ax.set_ylim(-1.6, 8)
ax.set_xlabel("Reaction coordinate $x$"); ax.set_ylabel(r"$U/k_\mathrm{B}T$")
save(fig, "ch17-kramers", ch, "## Kramers' theory of barrier crossing",
     "A double-well landscape (solid) with its Boltzmann distribution (shaded, scaled). For barriers $\\Delta U\\gg k_\\mathrm BT$, particles equilibrate within each well long before crossing. The escape is then a rare Markov jump with Kramers rate @eq-kramers-overdamped.")

fig, ax = figure(4.6, 3.0)
xx = np.linspace(0, 3, 400)
for f, lab in [(0, "untilted (equilibrium)"), (1.2, "tilted by force $f$ (NESS)")]:
    ax.plot(xx, np.cos(2 * np.pi * xx) - f * xx, label=lab)
ax.set_xlabel("Position $x/L$"); ax.set_ylabel(r"$U(x)/k_\mathrm{B}T$"); ax.legend(fontsize=8)
save(fig, "ch17-tilted", ch, "### Equilibrium and detailed balance",
     "A periodic potential without (blue) and with (orange) a constant tilt. Without tilt the stationary state is the Boltzmann distribution with zero current. The tilt breaks detailed balance and produces a steady current: the continuous analogue of a driven reaction cycle.")

# ======================= Chapter 17 ========================================
ch = "18-time-scale-separation.qmd"
fig, ax = blank(4.6, 3.4, (0, 8), (0, 6))
for i, x in enumerate([1.5, 4, 6.5]):
    for j, y in enumerate([1.2, 3, 4.8]):
        node(ax, x, y, f"({i},{j})", r=0.48, fs=8)
        if j < 2: arrow(ax, (x, y), (x, y + 1.8), None, color=C["red"], style="<|-|>", shrink=16)
    if i < 2:
        for y in [1.2, 3, 4.8]: arrow(ax, (x, y), (x + 2.5, y), None, color=C["blue"], style="<|-|>", shrink=16, lw=0.9)
ax.text(0.3, 3, "fast\n$y$", color=C["red"], ha="center", fontsize=9); ax.text(4, 0.25, "slow  $x$", color=C["blue"], ha="center", fontsize=9)
save(fig, "ch18-fast-slow", ch, "## Fast and slow variables",
     "States labelled by a slow variable $x$ (columns) and a fast variable $y$ (rows). Fast transitions (red) equilibrate each column before any slow transition (blue) occurs. The reduced model keeps only the columns, with effective rates averaged over the conditional stationary distribution within each column.")

fig, ax = figure(4.4, 3.0)
s = np.linspace(0, 10, 300)
for KM, lab in [(1.0, r"rapid equilibrium, $K_M = K_S$"), (2.0, r"quasi-steady state, $K_M > K_S$")]:
    ax.plot(s, s / (KM + s), label=lab)
ax.axhline(1, ls=":", color=C["grey"]); ax.axhline(0.5, ls=":", color=C["grey"])
ax.set_xlabel(r"Substrate $c_S/K_S$"); ax.set_ylabel(r"$v/V_\mathrm{max}$"); ax.legend(fontsize=8)
save(fig, "ch18-mm", ch, "### Validity in the deterministic setting",
     "Michaelis–Menten rate laws derived by time-scale separation. When catalysis is fast compared with unbinding ($k_\\mathrm{cat}\\sim k_{-1}$), the half-saturation constant $K_M = (k_{-1}+k_\\mathrm{cat})/k_1$ exceeds the dissociation constant $K_S$.")

fig, ax = figure(4.4, 3.0)
nT, k1c, km1, kcat, gam = 4, 50.0, 50.0, 2.0, 0.05
st = np.array([[1, 0], [-1, 0], [-1, 1], [0, -1]])  # (nEX, nA)
props = lambda x: np.array([k1c * (nT - x[0]), km1 * x[0], kcat * x[0], gam * x[1]])
T, X = gillespie([0, 0], st, props, 6000, rng)
dt = np.diff(T); vals = X[:-1, 1]; m = T[:-1] > 300
bins = np.arange(0, 160)
h = np.array([dt[m & (vals == b)].sum() for b in bins]); h /= h.sum()
lam = kcat * nT * k1c / (k1c + km1 + kcat)
ax.bar(bins, h, width=1, color=C["sky"], label="full model (Gillespie)")
ax.plot(bins, poisson.pmf(bins, lam / gam), color="black", label="reduced: Poisson")
ax.set_xlim(40, 120); ax.set_xlabel("Product molecules $n_P$"); ax.set_ylabel("Probability"); ax.legend(fontsize=8)
save(fig, "ch18-qsa-check", ch, "## Enzymatic synthesis and linear degradation",
     "Testing the quasi-stationary approximation. Simulation of the full enzyme model ($n_T = 4$ enzymes, fast binding and catalysis, slow product degradation) compared with the Poisson distribution predicted by the reduced birth–death model with $\\lambda_\\mathrm{eff} = k_\\mathrm{cat}n_Tc_S/(K_M+c_S)$.")

# ======================= Chapter 18 ========================================
ch = "19-stochastic-thermodynamics.qmd"
fig, ax = figure(4.6, 3.0)
df, s = 50.0, 4.0; mF = df + s ** 2 / 2; w = np.linspace(30, 75, 400)
ax.plot(w, norm.pdf(w, mF, s), label=r"forward $P_\mathrm{F}(w)$")
ax.plot(w, norm.pdf(w, 2 * df - mF, s), label=r"reverse $P_\mathrm{R}(-w)$")
ax.axvline(df, ls="--", color="black"); ax.text(df + 0.5, 0.095, r"$\Delta f$", fontsize=10)
ax.set_xlabel(r"Work $w$ ($k_\mathrm{B}T$)"); ax.set_ylabel("Probability density"); ax.legend(fontsize=8)
save(fig, "ch19-crooks", ch, "## Jarzynski and Crooks relations",
     "Crooks' fluctuation theorem for Gaussian work distributions. The forward distribution and the mirror image of the reverse distribution cross exactly at the equilibrium free-energy difference $\\Delta f$. The mean forward work exceeds $\\Delta f$ by the dissipated work $\\sigma_w^2/2k_\\mathrm BT$.")

fig, ax = figure(4.6, 3.0)
kp, km, t = 1.5, 1.0, 1.0; a = np.log(kp / km)
n = np.arange(-8, 12); from scipy.stats import skellam
pm = skellam.pmf(n, kp * t, km * t)
ax.bar(n * a, pm, width=0.3, color=[C["red"] if v < 0 else C["blue"] for v in n])
ax.set_xlabel(r"Entropy produced $\Delta s_\mathrm{tot}/k_\mathrm{B}$"); ax.set_ylabel("Probability")
ift = (pm * np.exp(-n * a)).sum()
ax.text(0.98, 0.9, rf"$\langle e^{{-\Delta s_\mathrm{{tot}}/k_\mathrm{{B}}}}\rangle$ = {ift:.3f}", transform=ax.transAxes, ha="right", fontsize=9)
save(fig, "ch19-ift", ch, "## Stochastic entropy and the integral fluctuation theorem",
     "Distribution of the entropy produced by a biased random walk ($k_+ = 1.5$, $k_- = 1$) in a short time window, at steady state. Trajectories with negative entropy production (red) are common in small systems, yet the integral fluctuation theorem holds exactly.")

fig, ax = figure(4.4, 3.0)
aa = np.linspace(0.01, 25, 400); ax.plot(aa, aa / 2 / np.tanh(aa / 2), color=C["blue"])
ax.axhline(1, ls="--", color="black"); ax.text(15, 1.4, "TUR bound", fontsize=9)
ax.set_xlabel(r"Affinity per step $\mathrm{A}/k_\mathrm{B}T$"); ax.set_ylabel(r"$\varepsilon^2\langle\Delta S_\mathrm{tot}\rangle/2k_\mathrm{B}$")
save(fig, "ch19-tur", ch, "## Thermodynamic uncertainty relations",
     "The thermodynamic uncertainty relation for a biased random walk. The product of relative variance and entropy production, $(a/2)\\coth(a/2)$, never falls below the bound 1 (dashed) and approaches it only near equilibrium.")

# ======================= Chapter 19 ========================================
ch = "20-enzymes.qmd"
fig, ax = figure(4.8, 3.0)
x, y = smooth_landscape([0, 2, 4], [2, 14, 0]); ax.plot(x, y, color=C["grey"], ls="--", label="uncatalysed")
x, y = smooth_landscape([0, 0.7, 1.3, 2, 2.7, 3.3, 4], [2, 5, -1, 7, -2.5, 4, 0]); ax.plot(x, y, color=C["blue"], label="enzyme-catalysed")
for xx_, lab, yy in [(0, "E+S", 2), (1.3, "ES", -1), (3.0, "EP", -1.3), (4, "E+P", 0)]: ax.text(xx_, yy - 1.2, lab, ha="center", fontsize=8)
ax.set_xticks([]); ax.set_xlabel("Reaction coordinate"); ax.set_ylabel("Free energy (arb. units)"); ax.legend(fontsize=8)
save(fig, "ch20-landscape", ch, "## How enzymes work: the landscape view",
     "Free-energy profiles of an uncatalysed reaction (dashed) and its enzymatic pathway (solid). The enzyme lowers the barriers but leaves the free energies of the end states, and hence the equilibrium constant, unchanged.")

fig, ax = figure(4.4, 3.0)
s = np.linspace(0, 20, 300)
ax.plot(s, s / (1 + s), label="no inhibitor")
ax.plot(s, s / (1 * (1 + 2) + s), label="competitive ($i/K_I$ = 2)")
ax.plot(s, s / (1 + s * 3) , label="uncompetitive ($i/K_I'$ = 2)")
ax.axhline(1, ls=":", color=C["grey"]); ax.set_xlabel(r"Substrate $s/K_M$"); ax.set_ylabel(r"$v/V_\mathrm{max}$"); ax.legend(fontsize=8)
save(fig, "ch20-inhibition", ch, "## Inhibition and the binding polynomial",
     "Michaelis–Menten kinetics with and without inhibitors. A competitive inhibitor raises the apparent $K_M$ but not $V_\\mathrm{max}$; an uncompetitive inhibitor lowers both.")

fig, ax = figure(4.4, 3.0)
k1s, km1, kc = 2.0, 1.0, 3.0
taus = []
for _ in range(20000):
    tt = 0.0
    while True:
        tt += rng.exponential(1 / k1s)
        tt += rng.exponential(1 / (km1 + kc))
        if rng.uniform() < kc / (km1 + kc): break
    taus.append(tt)
taus = np.array(taus); ax.hist(taus, bins=80, density=True, color=C["sky"], label="simulated turnovers")
# exact density: Laplace inversion via eigenvalues of 2-state absorbing chain
Q = np.array([[-k1s, km1], [k1s, -(km1 + kc)]]); ev, V = np.linalg.eig(Q)
tt = np.linspace(0, taus.max(), 300); p0 = np.array([1.0, 0.0])
coef = np.linalg.solve(V, p0); dens = [kc * (V @ (coef * np.exp(ev * t_)))[1] for t_ in tt]
ax.plot(tt, np.real(dens), color="black", label="exact")
ax.set_xlabel(r"Waiting time between turnovers $\tau$"); ax.set_ylabel("Probability density"); ax.legend(fontsize=8)
ax.text(0.95, 0.6, rf"$r$ = {taus.var()/taus.mean()**2:.2f}", transform=ax.transAxes, ha="right")
save(fig, "ch20-single-molecule", ch, "## Single-enzyme kinetics",
     "Distribution of waiting times between product releases of a single enzyme ($k_1s = 2$, $k_{-1} = 1$, $k_\\mathrm{cat} = 3$). The rising phase at short times reveals that at least two steps are required per turnover. The randomness parameter $r<1$ reflects the same fact.")

# ======================= Chapter 20 ========================================
ch = "21-gene-expression.qmd"
fig, axs = plt.subplots(2, 1, figsize=(5.4, 3.6), sharex=True)
lamM, gM = 10.0, 1.0
for ax, (kon, koff, lab) in zip(axs, [(50, 50, "fast promoter switching"), (0.05, 0.05, "slow promoter switching")]):
    st = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]])
    T, X = gillespie([1, 5], st, lambda x, kon=kon, koff=koff: np.array([kon * (1 - x[0]), koff * x[0], lamM * x[0], gM * x[1]]), 150, rng)
    ax.step(T, X[:, 1], where="post", lw=0.8, color=C["blue"])
    ax.fill_between(T, 0, X[:, 0] * 22, step="post", color=C["orange"], alpha=0.15, lw=0)
    ax.set_ylabel("mRNA"); ax.text(0.99, 0.85, lab, transform=ax.transAxes, ha="right", fontsize=8)
axs[-1].set_xlabel("Time ($1/\\gamma_M$)")
save(fig, "ch21-telegraph", ch, "## Regulation by a slow repressor: bursting",
     "mRNA trajectories for a promoter active half of the time (shading: promoter on). With fast switching (top), expression resembles constitutive Poisson expression at half the rate. With slow switching (bottom), the cell alternates between long silent and long active periods. The mean is the same in both cases, but the noise is far larger.")

fig, ax = figure(4.4, 3.0)
n = np.arange(0, 25)
ax.bar(n - 0.2, poisson.pmf(n, 5), width=0.4, label="fast switching: Poisson(5)")
ax.bar(n + 0.2, 0.5 * (n == 0) + 0.5 * poisson.pmf(n, 10), width=0.4, label="slow switching: mixture")
ax.set_xlabel("mRNA copies"); ax.set_ylabel("Probability"); ax.legend(fontsize=8)
save(fig, "ch21-distributions", ch, "## Regulation by a fast repressor",
     "Stationary mRNA distributions for a promoter active 50 % of the time with $\\lambda_M/\\gamma_M = 10$. Fast regulation gives a Poisson distribution. Very slow regulation gives the bimodal mixture of the slow-switching limit: cells are either off or on.")

fig, ax = figure(4.4, 3.0)
n = np.arange(0, 400)
for a_, b_ in [(5, 20), (20, 5), (100, 1)]:
    ax.plot(n, nbinom.pmf(n, a_, 1 / (1 + b_)), label=f"$a$ = {a_}, $b$ = {b_}")
ax.set_xlabel("Protein copies"); ax.set_ylabel("Probability"); ax.legend(fontsize=8)
save(fig, "ch21-negative-binomial", ch, "## Translation and protein noise",
     "Stationary protein distributions in the bursty limit (@eq-negative-binomial) with the same mean $ab = 100$. Rare, large bursts (small $a$, large $b$) produce broad, skewed distributions with Fano factor $1+b$; frequent small bursts approach a Poisson distribution.")

fig, ax = blank(5.6, 2.2, (0, 12), (0, 4))
box(ax, 1.5, 2, "promoter\n(gene)", w=2.2, h=1.2, fs=9)
box(ax, 6, 2, "mRNA", w=1.8, h=0.9, fc="#FDF0D5", ec=C["orange"])
box(ax, 10.3, 2, "protein", w=1.9, h=0.9, fc="#DDF2EA", ec=C["green"])
arrow(ax, (2.6, 2), (5.1, 2), r"$\lambda_M$", shrink=2); arrow(ax, (6.9, 2), (9.35, 2), r"$k_P$ per mRNA", shrink=2)
arrow(ax, (6, 1.55), (6, 0.4), r"$\gamma_M$", off=(0.4, 0), shrink=2); arrow(ax, (10.3, 1.55), (10.3, 0.4), r"$\gamma_P$", off=(0.4, 0), shrink=2)
ax.text(1.5, 3.3, r"on $\rightleftharpoons$ off", ha="center", fontsize=9)
save(fig, "ch21-scheme", ch, "## Constitutive transcription",
     "Reaction scheme of the gene-expression models in this chapter: promoter switching, transcription, translation and degradation.")

# ======================= Chapter 21 ========================================
ch = "22-ion-channels-transport.qmd"
kco, koc = 0.4, 3.0
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.3), gridspec_kw={"width_ratios": [2.4, 1]})
T, X = gillespie([0], np.array([[1], [-1]]), lambda x: np.array([kco * (x[0] == 0), koc * (x[0] == 1)]), 50, rng)
tt = np.linspace(0, 50, 10000); st_ = X[np.searchsorted(T, tt, side="right") - 1, 0]
ax.plot(tt, -2.0 * st_ + rng.normal(0, 0.12, tt.size), lw=0.4, color="black")
ax.set_xlabel("Time (ms)"); ax.set_ylabel("Current (pA)"); ax.set_yticks([0, -2]); ax.set_yticklabels(["0", "−2"])
TL, XL = gillespie([0], np.array([[1], [-1]]), lambda x: np.array([kco * (x[0] == 0), koc * (x[0] == 1)]), 20000, rng)
d = np.diff(TL); op = XL[:-1, 0] == 1
ax2.hist(d[op], bins=np.linspace(0, 2, 21), density=True, color=C["sky"])
t2 = np.linspace(0, 2, 100); ax2.plot(t2, koc * np.exp(-koc * t2), color="black", lw=1.2)
ax2.set_yscale("log"); ax2.set_xlabel("Open time (ms)"); ax2.set_ylabel("Density")
save(fig, "ch22-single-channel", ch, "## A single channel",
     "Left: simulated patch-clamp record of one channel with brief openings ($k_{co} = 0.4$ ms$^{-1}$, $k_{oc} = 3$ ms$^{-1}$, unitary current $-2$ pA, recording noise added; inward current downward). Right: open-time histogram on a logarithmic axis; a single straight line signals a single open state.")

fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4), sharey=True)
for ax, N in zip(axs, [10, 100, 2000]):
    T, X = gillespie([0], np.array([[1], [-1]]), lambda x, N=N: np.array([kco * (N - x[0]), koc * x[0]]), 2.5, rng)
    ax.step(T, X[:, 0] / N, where="post", lw=0.8, color=C["blue"])
    t = np.linspace(0, 2.5, 200); ax.plot(t, kco / (kco + koc) * (1 - np.exp(-(kco + koc) * t)), color="black", lw=1.2)
    ax.set_title(f"$N$ = {N}"); ax.set_xlabel("Time (ms)")
axs[0].set_ylabel("Fraction open")
save(fig, "ch22-macroscopic", ch, "## Many channels: macroscopic currents",
     "Response of $N$ channels to a sudden change that allows them to open (all closed at $t = 0$). The fraction open fluctuates around the deterministic relaxation (black), which becomes the smooth macroscopic current when $N$ is large.")

fig, ax = figure(4.4, 3.0)
V = np.linspace(-100, 40, 300)
for zg in [2, 6, 12]:
    ax.plot(V, 1 / (1 + np.exp(-zg * (V + 30) / 26.7)), label=f"$z_g$ = {zg}")
ax.set_xlabel("Membrane potential $V_m$ (mV)"); ax.set_ylabel(r"Open probability $P_O$"); ax.legend(fontsize=8)
save(fig, "ch22-gating", ch, "### Voltage-dependent gating",
     "Boltzmann activation curves of voltage-gated channels with $V_{1/2} = -30$ mV at 310 K. The larger the gating charge $z_g$, the steeper the voltage dependence.")

fig, ax = blank(4.4, 3.6, (0, 8), (0, 6.4))
pos = {"Cu": (1.6, 1.2), "Ou": (6.4, 1.2), "Cb": (1.6, 5.2), "Ob": (6.4, 5.2)}
for k, (x, y) in pos.items(): box(ax, x, y, k, w=1.4, h=0.8)
arrow(ax, pos["Cu"], pos["Ou"], r"$k_{co}$", off=(0, 0.32)); arrow(ax, pos["Ou"], pos["Cu"], r"$k_{oc}$", off=(0, -1.0), rad=-0.3)
arrow(ax, pos["Cb"], pos["Ob"], r"$\kappa k_{co}$", off=(0, -0.32)); arrow(ax, pos["Ob"], pos["Cb"], r"$k_{oc}$", off=(0, 1.0), rad=0.3)
arrow(ax, pos["Cu"], pos["Cb"], r"$k_+c_L$", off=(0.55, 0)); arrow(ax, pos["Cb"], pos["Cu"], r"$k_-^{C}$", off=(-1.05, 0), rad=0.3)
arrow(ax, pos["Ou"], pos["Ob"], r"$k_+c_L$", off=(-0.55, 0)); arrow(ax, pos["Ob"], pos["Ou"], r"$k_-^{O}$", off=(1.05, 0), rad=-0.3)
save(fig, "ch22-four-state", ch, "## Ligand-gated channels and regulation",
     "Four-state model of a ligand-gated channel: closed (C) or open (O), unbound (u) or bound (b). Thermodynamic consistency (detailed balance around the cycle) requires $k_-^C = \\kappa k_-^O$: a ligand that promotes opening must bind the open state more tightly.")

# ======================= Chapter 22 ========================================
ch = "23-molecular-motors.qmd"
fig, ax = figure(4.6, 3.0)
dmu, d = 20.0, 1.0; f = np.linspace(0, dmu, 300); th = 0.5
kp = np.exp(-th * f * d); km = np.exp(-dmu) * np.exp((1 - th) * f * d)
v = kp - km; ax.plot(f / dmu, v / v[0], label="velocity (normalized)")
P = f * v; ax.plot(f / dmu, P / P.max(), label="power (normalized)"); ax.plot(f / dmu, f * d / dmu, label=r"efficiency $fd/\Delta\mu$")
ax.set_xlabel(r"Load $f/f_\mathrm{stall}$"); ax.legend(fontsize=8)
save(fig, "ch23-force-velocity", ch, "### Efficiency and power",
     "Force–velocity, power and efficiency of the minimal tightly coupled motor model ($\\Delta\\mu = 20k_\\mathrm BT$, $\\theta = \\frac12$). Velocity falls with load and vanishes at the stall force $\\Delta\\mu/d$; efficiency rises linearly to 1 at stall, where the power is zero.")

fig, ax = figure(4.8, 3.0)
for f_, col, lab in [(0, C["blue"], "no load"), (0.6, C["red"], r"load $f$")]:
    xs, ys = [], []
    for k in range(4):
        xs += [k, k + 0.5]; ys += [-k * (3 - f_ * 1.5) * 1.0, -k * (3 - f_ * 1.5) + 2.5]
    xs.append(4); ys.append(-4 * (3 - f_ * 1.5))
    xx, yy = smooth_landscape(xs, ys); ax.plot(xx, yy, color=col, label=lab)
ax.set_xticks(range(5)); ax.set_xlabel("Motor position (steps of $d$)"); ax.set_ylabel(r"Free energy ($k_\mathrm{B}T$)"); ax.legend(fontsize=8)
save(fig, "ch23-landscape", ch, "## A minimal chemomechanical cycle",
     "Free-energy profile of a motor along its track. Each step releases the cycle affinity $\\Delta\\mu - fd$. An opposing load (red) tilts the landscape back, reducing the drop per step and the ratio $k_+/k_-$; at stall the landscape is flat on average.")

fig, axs = plt.subplots(2, 1, figsize=(4.8, 3.2), sharex=True)
xx = np.linspace(0, 3, 600); saw = np.mod(xx, 1); U = np.where(saw < 0.8, saw / 0.8, (1 - saw) / 0.2) * 4
axs[0].plot(xx, U, color=C["blue"]); axs[0].set_ylabel("on"); axs[0].set_yticks([])
axs[1].plot(xx, 0 * xx, color=C["grey"]); axs[1].set_ylabel("off"); axs[1].set_yticks([])
xg = np.linspace(-0.6, 0.6, 200); axs[1].fill_between(1 + xg, 0, 2.2 * np.exp(-xg ** 2 / 0.05), color=C["sky"], alpha=0.6, lw=0)
axs[1].axvline(1.8, ls=":", color=C["red"]); axs[1].axvline(0.8 - 1 + 1, ls=":", color=C["grey"])
axs[1].set_xlabel("Position (periods)"); axs[1].set_ylim(-0.3, 2.6)
save(fig, "ch23-ratchet", ch, "## Ratchets: rectifying Brownian motion",
     "Flashing ratchet. With the asymmetric sawtooth on (top), particles sit in the minima. When it is switched off (bottom), they diffuse symmetrically (shaded). On switching back on, particles that have diffused past the nearby maximum on the steep side (grey dotted, to the left) fall into the neighbouring well, whereas reaching the well on the other side requires passing the distant maximum (red dotted). The net drift is therefore toward the steep side of the teeth. Switching driven by ATP hydrolysis breaks detailed balance and produces net motion.")

fig, ax = figure(4.8, 3.0)
for kp_, km_, col in [(10, 0.5, C["blue"]), (10, 3, C["red"])]:
    T, X = gillespie([0], np.array([[1], [-1]]), lambda x, a=kp_, b=km_: np.array([a, b]), 3, rng)
    ax.step(T, 8 * X[:, 0], where="post", color=col, label=rf"$k_+/k_-$ = {kp_/km_:.0f}")
ax.set_xlabel("Time (s)"); ax.set_ylabel("Position (nm)"); ax.legend(fontsize=8)
save(fig, "ch23-stepping", ch, "## Fluctuations of motors",
     "Simulated stepping trajectories of a motor with 8 nm steps. Near stall (red, smaller $k_+/k_-$) backward steps are frequent and the motion is irregular. Far from stall (blue) stepping is almost unidirectional. The thermodynamic uncertainty relation bounds this irregularity by the dissipation.")

write_registry()
print("Part V–VI figures done")
