"""Figures for the sections added in revision: pKa shifts, membranes,
calorimetry, network thermodynamics, Sel'kov oscillator, Berg–Purcell."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, linprog
from figstyle import plt, C, figure, save, write_registry

RT = 8.314e-3 * 298.15  # kJ/mol

# ---- Chapter 6: titration curves -------------------------------------------
ch = "06-interacting-systems-solutions.qmd"
fig, ax = figure(4.6, 3.0)
pH = np.linspace(0, 10, 400)
ax.plot(pH, 1 / (1 + 10 ** (4.0 - pH)), label=r"isolated acid, p$K_a$ = 4.0")
ax.plot(pH, 1 / (1 + 10 ** (6.5 - pH)), label=r"buried acid, p$K_a$ = 6.5")
x = 10 ** (pH - 5.0); w = 10 ** (-2.0)  # W = 2 RT ln10
P = 1 + 2 * x + x ** 2 * w; nu = (2 * x + 2 * x ** 2 * w) / P
ax.plot(pH, nu / 2, label="interacting pair")
ax.set_xlabel("pH"); ax.set_ylabel("Fraction deprotonated"); ax.legend(fontsize=7, loc="upper left")
save(fig, "ch06-titration", ch, "### Interacting sites: non-Henderson–Hasselbalch titration",
     "Titration of carboxylic acids. An isolated group follows the Henderson–Hasselbalch curve @eq-henderson. Partial burial shifts its p$K_a$ upward. Two equivalent sites (intrinsic p$K_a$ 5.0) with an electrostatic repulsion $W = 2RT\\ln10$ titrate in two separated steps (@eq-two-site-pka): negative cooperativity.")

# ---- Membranes chapter ------------------------------------------------------
ch = "10-self-assembly-membranes.qmd"
fig, ax = figure(4.6, 3.0)
M, dmu = 60, 12.0  # aggregation number, (mu1 - muM)/RT
Xcmc = np.exp(-dmu)
Xtot = np.logspace(-1, 1, 300) * Xcmc
X1 = np.array([brentq(lambda x1: x1 + M * (x1 * np.exp(dmu)) ** M - X, 0, X) for X in Xtot])
ax.plot(Xtot / Xcmc, X1 / Xcmc, label="free monomers")
ax.plot(Xtot / Xcmc, (Xtot - X1) / Xcmc, label="in micelles")
ax.axvline(1, ls=":", color=C["grey"]); ax.text(1.05, 8.5, "CMC", color=C["grey"])
ax.set_xscale("log"); ax.set_xlabel("Total amphiphile / CMC"); ax.set_ylabel("Concentration / CMC"); ax.legend(fontsize=8)
save(fig, "ch10-cmc", ch, "### Critical micelle concentration",
     "Monomer and micellar concentrations versus total amphiphile concentration for micelles of $M = 60$ molecules with $\\mu_1^\\circ - \\mu_M^\\circ = 12RT$ (@eq-aggregation). Above the CMC the free monomer concentration saturates and all additional amphiphile goes into micelles.")

fig, ax = figure(4.6, 3.0)
T = np.linspace(305, 322, 600); Tm, dH = 314.15, 35.0
for n_, col in [(1, C["grey"]), (50, C["orange"]), (300, C["blue"])]:
    K = np.exp(-n_ * dH / (8.314e-3) * (1 / T - 1 / Tm)); Pf = K / (1 + K)
    cp = n_ * dH ** 2 / (8.314e-3 * T ** 2) * Pf * (1 - Pf)
    ax.plot(T - 273.15, cp, color=col, label=f"cooperative unit $n$ = {n_}")
ax.set_yscale("log"); ax.set_ylim(1e-1, 2e4)
ax.set_xlabel("Temperature (°C)"); ax.set_ylabel(r"Excess $C_P$ (kJ mol$^{-1}$K$^{-1}$ lipid)"); ax.legend(fontsize=8)
save(fig, "ch10-main-transition", ch, "## Phase behaviour of lipid membranes",
     "Calorimetric peaks of a DPPC-like main transition ($T_m = 41$ °C, $\\Delta H = 35$ kJ mol$^{-1}$) computed for different sizes of the cooperative unit (logarithmic axis). The observed sharpness, a fraction of a degree, implies that hundreds of lipids melt together.")

# ---- Chapter 9: ITC ---------------------------------------------------------
ch = "09-binding-cooperativity.qmd"
fig, ax = figure(4.6, 3.0)
XR = np.linspace(0.01, 2.5, 400)
for c_ in [1, 10, 100, 1000]:
    r = 1 / c_
    y = 0.5 + (1 - XR - r) / (2 * np.sqrt((1 + XR + r) ** 2 - 4 * XR))
    ax.plot(XR, -y, label=f"$c$ = {c_}")
ax.set_xlabel(r"Molar ratio $L_t/nM_t$"); ax.set_ylabel(r"Heat per injection / $|\Delta H|$"); ax.legend(fontsize=8)
save(fig, "ch09-itc", ch, "### The ITC isotherm",
     "Isothermal titration calorimetry isotherms (@eq-wiseman) for an exothermic reaction at different Wiseman parameters $c = nM_t/K_d$. Large $c$ gives a sharp step at the stoichiometric point (affinity poorly determined); small $c$ gives a shallow curve (stoichiometry and enthalpy poorly determined).")

# ---- Chapter 13: max-min driving force -------------------------------------
ch = "14-nonequilibrium-steady-states.qmd"
dG0 = np.array([15.0, -10.0, 5.0, -30.0]); c0 = c4 = 1e-3
S = np.zeros((4, 3))  # dependence of each reaction on ln c1..ln c3
for k in range(4):
    if k >= 1: S[k, k - 1] = -1  # substrate
    if k <= 2: S[k, k] = 1       # product
const = dG0 + RT * np.array([-np.log(c0 / 1), 0, 0, np.log(c4 / 1)])
# variables: ln c1, ln c2, ln c3, B ; maximize B  s.t. -(const + RT S y) >= B
A_ub = np.hstack([RT * S, np.ones((4, 1))]); b_ub = -const
bounds = [(np.log(1e-6), np.log(1e-2))] * 3 + [(None, None)]
res = linprog(c=[0, 0, 0, -1], A_ub=A_ub, b_ub=b_ub, bounds=bounds)
y = res.x[:3]; B = res.x[3]
def profile(lnc):
    dG = const + RT * S @ lnc
    return np.r_[0, np.cumsum(dG)], dG
G1, dg1 = profile(np.log(np.full(3, 1e-3)))
G2, dg2 = profile(y)
fig, ax = figure(4.8, 3.0)
ax.plot(range(5), G1, marker="o", label="all intermediates at 1 mM")
ax.plot(range(5), G2, marker="o", label=f"max–min driving force (B* = {B:.1f} kJ/mol)")
ax.axhline(0, color="black", lw=0.6)
ax.set_xticks(range(5)); ax.set_xticklabels(["X$_0$", "X$_1$", "X$_2$", "X$_3$", "X$_4$"])
ax.set_ylabel(r"Cumulative $\Delta_\mathrm{r}G^{\prime}$ (kJ mol$^{-1}$)"); ax.set_xlabel("Pathway intermediate"); ax.legend(fontsize=8)
save(fig, "ch14-mdf", ch, "### Driving force and enzyme cost: the max–min driving force",
     "A toy four-step pathway with $\\Delta_\\mathrm rG'^\\circ = (+15, -10, +5, -30)$ kJ mol$^{-1}$ and both ends fixed at 1 mM. With all intermediates at 1 mM the first step runs uphill and cannot carry flux. Optimizing the intermediate concentrations within $[1\\ \\mu\\text{M}, 10\\ \\text{mM}]$ makes every step downhill. The best achievable minimum driving force is limited by the lower concentration bound on X$_1$: step 1 is the thermodynamic bottleneck.")

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.9))
a, b = 0.08, 0.6
sol = solve_ivp(lambda t, z: [-z[0] + a * z[1] + z[0] ** 2 * z[1], b - a * z[1] - z[0] ** 2 * z[1]],
                (0, 120), [0.5, 1.5], max_step=0.05)
xx = np.linspace(0.01, 2.5, 300)
axs[0].plot(xx, xx / (a + xx ** 2), "--", color=C["grey"], lw=1, label=r"d$x$/d$t$ = 0")
axs[0].plot(xx, b / (a + xx ** 2), ":", color=C["grey"], lw=1, label=r"d$y$/d$t$ = 0")
axs[0].plot(sol.y[0], sol.y[1], color=C["blue"], lw=1.2)
axs[0].plot(b, b / (a + b ** 2), "o", color=C["red"], ms=4)
axs[0].set_xlim(0, 2.5); axs[0].set_ylim(0, 3.2); axs[0].set_xlabel("ADP, $x$"); axs[0].set_ylabel("F6P, $y$"); axs[0].legend(fontsize=7)
m = sol.t > 40
axs[1].plot(sol.t[m], sol.y[0][m], label="$x$ (ADP)"); axs[1].plot(sol.t[m], sol.y[1][m], label="$y$ (F6P)")
axs[1].set_xlabel("Time (dimensionless)"); axs[1].legend(fontsize=7)
save(fig, "ch14-selkov", ch, "#### A worked oscillator: Sel'kov's model of glycolysis",
     "Sel'kov's glycolytic oscillator (@eq-selkov) with $a = 0.08$, $b = 0.6$. Left: phase plane with nullclines (grey), the unstable fixed point (red) and a trajectory converging to the limit cycle. Right: sustained oscillations of ADP and F6P.")

# ---- Chapter 16: Berg–Purcell ---------------------------------------------
ch = "17-brownian-motion.qmd"
fig, ax = figure(4.6, 3.0)
Tint = np.logspace(-2, 3, 200); D, a_ = 1e-9, 1e-6; NA = 6.022e23
for cM, lab in [(1e-9, "1 nM"), (1e-6, "1 μM"), (1e-3, "1 mM")]:
    cnum = cM * 1e3 * NA
    ax.loglog(Tint, 1 / np.sqrt(np.pi * D * a_ * cnum * Tint), label=lab)
ax.axhline(0.01, ls=":", color=C["grey"]); ax.text(0.012, 0.012, "1 %", color=C["grey"], fontsize=8)
ax.set_xlabel("Integration time $T$ (s)"); ax.set_ylabel(r"Relative error $\delta c/c$"); ax.legend(fontsize=8, title="concentration", title_fontsize=8)
save(fig, "ch17-berg-purcell", ch, "## Physical limits of chemical sensing {#sec-berg-purcell}",
     "Berg–Purcell limit on concentration sensing, $\\delta c/c\\approx(\\pi DacT)^{-1/2}$, for a cell-sized detector ($a = 1\\ \\mu$m) and a small ligand ($D = 10^{-9}$ m$^2$ s$^{-1}$). Detecting a 1 % change at nanomolar concentrations requires integrating for seconds to minutes.")

write_registry()
print("New-topic figures done")
