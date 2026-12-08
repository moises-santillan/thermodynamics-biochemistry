"""Figures for Parts I and II (Chapters 1–7)."""
import numpy as np
from figstyle import (plt, C, figure, save, blank, box, node, arrow,
                      smooth_landscape, write_registry)
from scipy.optimize import brentq

# ======================= Chapter 1 =========================================
ch = "01-concepts-and-laws.qmd"

# Carnot engine schematic
fig, ax = blank(4.2, 3.6, (0, 6), (0, 6))
box(ax, 3, 5.2, r"Hot reservoir  $T_1$", w=4.4, h=0.8, fc="#FBE3D6", ec=C["red"])
box(ax, 3, 0.8, r"Cold reservoir  $T_2$", w=4.4, h=0.8, fc="#DDEBF7", ec=C["blue"])
node(ax, 3, 3, "E", r=0.6, fc="white", ec="black", fs=12)
arrow(ax, (3, 4.8), (3, 3.6), r"$Q_1$", off=(0.4, 0), shrink=2)
arrow(ax, (3, 2.4), (3, 1.2), r"$Q_2$", off=(0.4, 0), shrink=2)
arrow(ax, (3.6, 3), (5.4, 3), r"$W = Q_1 - Q_2$", off=(0, 0.3), shrink=2)
save(fig, "ch01-carnot-engine", ch, "### Carnot's theorem",
     "A heat engine operating between two reservoirs. It absorbs heat $Q_1$ at $T_1$, rejects $Q_2$ at $T_2<T_1$ and delivers work $W = Q_1-Q_2$. Carnot's theorem bounds its efficiency $W/Q_1$ by $1-T_2/T_1$.")

# Carnot cycle in P-V plane (ideal monatomic gas, N R = 1)
fig, ax = figure(4.4, 3.2)
T1, T2, g = 1.0, 0.6, 5 / 3
V1, V2 = 1.0, 2.0
V3 = V2 * (T1 / T2) ** (1 / (g - 1)); V4 = V1 * (T1 / T2) ** (1 / (g - 1))
v = np.linspace(V1, V2, 100); ax.plot(v, T1 / v, color=C["red"], label=r"isotherm $T_1$")
v = np.linspace(V2, V3, 100); ax.plot(v, T1 * V2 ** (g - 1) / v ** g, color=C["grey"], label="adiabats")
v = np.linspace(V4, V3, 100); ax.plot(v, T2 / v, color=C["blue"], label=r"isotherm $T_2$")
v = np.linspace(V1, V4, 100); ax.plot(v, T1 * V1 ** (g - 1) / v ** g, color=C["grey"])
for (x, y, l) in [(V1, T1 / V1, "1"), (V2, T1 / V2, "2"), (V3, T2 / V3, "3"), (V4, T2 / V4, "4")]:
    ax.plot(x, y, "o", color="black", ms=4); ax.annotate(l, (x, y), xytext=(4, 4), textcoords="offset points")
ax.set_xlabel("Volume $V$ (arb. units)"); ax.set_ylabel("Pressure $P$ (arb. units)")
ax.legend()
save(fig, "ch01-carnot-cycle", ch, "### The absolute temperature scale",
     "The Carnot cycle of an ideal gas: isothermal expansion at $T_1$ (1→2), adiabatic expansion (2→3), isothermal compression at $T_2$ (3→4) and adiabatic compression (4→1). The enclosed area is the work delivered per cycle.")

# entropy of mixing
fig, ax = figure(4.2, 3.0)
x = np.linspace(1e-4, 1 - 1e-4, 400)
ax.plot(x, -(x * np.log(x) + (1 - x) * np.log(1 - x)))
ax.axhline(np.log(2), ls=":", color=C["grey"]); ax.text(0.02, np.log(2) + 0.02, r"$\ln 2$", color=C["grey"])
ax.set_xlabel("Mole fraction $x_B$"); ax.set_ylabel(r"$\Delta S_\mathrm{mix}/NR$")
save(fig, "ch01-mixing-entropy", ch, "## Worked example: entropy of mixing",
     "Molar entropy of mixing of two ideal gases, $-R(x_A\\ln x_A + x_B\\ln x_B)$. It is maximal, $R\\ln2$, for an equimolar mixture and has infinite slope at the pure components.")

# ======================= Chapter 2 =========================================
ch = "02-formal-structure.qmd"

# Legendre transform geometry
fig, ax = figure(4.4, 3.2)
xs = np.linspace(0.1, 3, 200); f = lambda x: 0.5 * x ** 2 + 0.3
ax.plot(xs, f(xs), color=C["blue"], label=r"$y = f(x)$")
for x0, col in [(1.0, C["orange"]), (2.0, C["green"])]:
    p = x0; psi = f(x0) - p * x0
    xx = np.linspace(-0.2, 3, 10); ax.plot(xx, psi + p * xx, color=col, lw=1.2)
    ax.plot([x0], [f(x0)], "o", color=col); ax.plot([0], [psi], "s", color=col)
    ax.annotate(rf"$\psi(p={p:g})$", (0, psi), xytext=(6, -12), textcoords="offset points", color=col)
ax.axvline(0, color="black", lw=0.8); ax.set_xlim(-0.3, 3); ax.set_ylim(-2.5, 5)
ax.set_xlabel("$x$"); ax.set_ylabel("$y$"); ax.legend(loc="upper left")
save(fig, "ch02-legendre", ch, "## Legendre transforms and thermodynamic potentials",
     "Geometry of the Legendre transform. Each point of a convex curve $y=f(x)$ defines a tangent of slope $p=f'(x)$ with intercept $\\psi(p) = f - px$. The family of tangents, i.e. the function $\\psi(p)$, determines the curve as their envelope, so no information is lost when $p$ replaces $x$ as the independent variable.")

# maximum entropy: two subsystems
fig, ax = figure(4.4, 3.0)
U = 10; u1 = np.linspace(0.3, U - 0.3, 300)
S1 = 1.5 * np.log(u1); S2 = 3.0 * np.log(U - u1)
ax.plot(u1, S1, "--", label="$S_1(U_1)$"); ax.plot(u1, S2, "--", label="$S_2(U-U_1)$")
ax.plot(u1, S1 + S2, color="black", label="$S_1+S_2$")
i = np.argmax(S1 + S2); ax.plot(u1[i], (S1 + S2)[i], "o", color="black")
ax.annotate(r"equilibrium: $T_1=T_2$", (u1[i], (S1 + S2)[i]), xytext=(15, 8), textcoords="offset points")
ax.set_xlabel("Energy of subsystem 1, $U_1$"); ax.set_ylabel("Entropy (arb. units)"); ax.legend(loc="lower center")
save(fig, "ch02-max-entropy", ch, "### Maximum entropy",
     "Maximum-entropy principle for two subsystems sharing a fixed total energy. The total entropy is maximal where $\\partial S_1/\\partial U_1 = \\partial S_2/\\partial U_2$, that is, where the temperatures are equal.")

# stability: concave vs non-concave S(U) with common tangent
fig, axs = plt.subplots(1, 2, figsize=(6.2, 2.8))
u = np.linspace(0, 4, 300)
axs[0].plot(u, np.sqrt(u + 0.2), color=C["blue"]); axs[0].set_title("stable (concave)")
s = np.sqrt(u + 0.2) + 0.25 * np.exp(-((u - 2) ** 2) / 0.15) * 0 - 0.18 * np.sin(2.2 * u) * np.exp(-((u - 2) ** 2) / 0.8)
axs[1].plot(u, s, color=C["red"]); axs[1].set_title("unstable region")
from numpy.polynomial import polynomial as Pn
# common tangent (numerical) on second curve
def tang(a, b):
    ds = np.gradient(s, u); ia, ib = np.searchsorted(u, a), np.searchsorted(u, b)
    return ds[ia] - ds[ib], (s[ib] - s[ia]) / (u[ib] - u[ia]) - ds[ia]
best = None
for a in np.linspace(0.6, 1.9, 60):
    for b in np.linspace(2.1, 3.6, 60):
        e = np.abs(tang(a, b)).sum()
        if best is None or e < best[0]: best = (e, a, b)
_, a, b = best; ia, ib = np.searchsorted(u, a), np.searchsorted(u, b)
axs[1].plot([u[ia], u[ib]], [s[ia], s[ib]], ":", color="black"); axs[1].plot([u[ia], u[ib]], [s[ia], s[ib]], "o", color="black", ms=4)
for a_ in axs: a_.set_xlabel("$U$"); a_.set_ylabel("$S$"); a_.set_xticks([]); a_.set_yticks([])
save(fig, "ch02-stability", ch, "## Stability {#sec-stability}",
     "Stability requires a concave fundamental equation $S(U)$ (left). Where a model gives a non-concave region (right), the homogeneous system is unstable. It separates into two phases whose states lie on the common tangent (dotted), which forms the concave envelope.")

# ======================= Chapter 3 =========================================
ch = "03-mixtures-solutions-phases.qmd"
x = np.linspace(1e-4, 1 - 1e-4, 500)
gmix = lambda x, chi: x * np.log(x) + (1 - x) * np.log(1 - x) + chi * x * (1 - x)

fig, ax = figure(4.4, 3.2)
for chi in [0, 1.5, 2.0, 2.5, 3.0]:
    ax.plot(x, gmix(x, chi), label=rf"$\chi={chi:g}$")
ax.axhline(0, color="black", lw=0.6)
ax.set_xlabel("Mole fraction $x$"); ax.set_ylabel(r"$\Delta_\mathrm{mix}G/NRT$"); ax.legend(ncol=2)
save(fig, "ch03-regular-solution", ch, "### Excess functions and regular solutions",
     "Gibbs energy of mixing of a binary regular solution (@eq-regular-solution). For $\\chi<2$ the curve is convex and the solution is homogeneous at all compositions. For $\\chi>2$ a central region becomes non-convex and the mixture separates into two phases.")

# phase diagram: binodal & spinodal
def binodal(chi):
    f = lambda x: np.log(x / (1 - x)) + chi * (1 - 2 * x)  # dG/dx = 0 symmetric -> mu equality
    return brentq(f, 1e-12, 0.5 - 1e-9)
chis = np.linspace(2.0001, 4, 200)
xb = np.array([binodal(c) for c in chis]); xs_ = 0.5 * (1 - np.sqrt(1 - 2 / chis))
fig, ax = figure(4.4, 3.2)
ax.plot(xb, 1 / chis, color=C["blue"], label="binodal (coexistence)"); ax.plot(1 - xb, 1 / chis, color=C["blue"])
ax.plot(xs_, 1 / chis, "--", color=C["red"], label="spinodal"); ax.plot(1 - xs_, 1 / chis, "--", color=C["red"])
ax.plot(0.5, 0.5, "o", color="black"); ax.annotate("critical point", (0.5, 0.5), xytext=(8, 6), textcoords="offset points")
ax.text(0.5, 0.40, "two phases", ha="center"); ax.text(0.75, 0.565, "one phase", ha="center")
ax.set_xlabel("Mole fraction $x$"); ax.set_ylabel(r"$1/\chi$  ($\propto T$)"); ax.set_ylim(0.25, 0.6); ax.legend(loc="upper left", fontsize=8)
save(fig, "ch03-phase-diagram", ch, "### Phase separation in solutions",
     "Phase diagram of the regular solution. Inside the binodal (solid) two phases coexist. Between binodal and spinodal (dashed) the homogeneous mixture is metastable; inside the spinodal it is unstable. The curves meet at the critical point $x=\\frac12$, $\\chi=2$.")

# osmotic pressure with virial
fig, ax = figure(4.4, 3.0)
c = np.linspace(0, 1.5e-3, 200)  # mol/L protein
RT = 8.314 * 298
for B2, lab in [(0, "ideal (van 't Hoff)"), (200, r"$B_2>0$ (repulsion)"), (-200, r"$B_2<0$ (attraction)")]:
    ax.plot(c * 1e3, RT * (c * 1e3) * (1 + B2 * c) / 1e3, label=lab)
ax.set_xlabel("Protein concentration (mM)"); ax.set_ylabel(r"$\Pi$ (kPa)"); ax.legend()
save(fig, "ch03-osmotic-virial", ch, "### Osmotic pressure",
     "Osmotic pressure of a protein solution at 298 K. Deviations from van 't Hoff's law, $\\Pi/RT = c + B_2c^2 + \\cdots$, measure the net protein–protein interaction: repulsive ($B_2>0$) or attractive ($B_2<0$). The values of $B_2$ (±200 L mol$^{-1}$) are illustrative.")

# ======================= Chapter 4 =========================================
ch = "04-classical-statistical-mechanics.qmd"
rng = np.random.default_rng(1)
fig, ax = blank(5.0, 3.2, (0, 10), (0, 6.2))
th = np.linspace(0, 2 * np.pi, 200)
rx = 5 + 3.6 * np.cos(th) + 0.4 * np.cos(3 * th); ry = 3 + 2.4 * np.sin(th) + 0.3 * np.sin(2 * th)
ax.fill(rx, ry, fc="#EAF2FB", ec=C["blue"], lw=1.4)
for gx in np.arange(1.0, 9.1, 1.0): ax.plot([gx, gx], [0.3, 5.9], color=C["grey"], lw=0.4)
for gy in np.arange(0.3, 6.0, 0.8): ax.plot([1.0, 9.0], [gy, gy], color=C["grey"], lw=0.4)
from matplotlib.path import Path
poly = Path(np.c_[rx, ry]); pts = rng.uniform([1.3, 0.5], [8.7, 5.6], (400, 2))
pts = pts[poly.contains_points(pts)][:120]
ax.plot(pts[:, 0], pts[:, 1], ".", color=C["red"], ms=3)
ax.text(5, 6.05, r"region $\Omega_\Gamma$ compatible with $(U,V,N)$", ha="center", fontsize=9)
ax.text(9.3, 0.4, r"$q$", fontsize=10); ax.text(0.5, 5.8, r"$p$", fontsize=10)
save(fig, "ch04-phase-space", ch, "### Mesostates",
     "Micro-, meso- and macrostates in phase space. The macrostate fixes a region $\\Omega_\\Gamma$ (shaded). Each dot is the microstate of one member of the ensemble. A mesostate records only how many dots fall in each cell of the grid.")

# Maxwell–Boltzmann speed distribution
fig, ax = figure(4.4, 3.0)
kB = 1.380649e-23; amu = 1.66054e-27
v = np.linspace(0, 2500, 400)
for m, T, lab in [(18, 310, r"H$_2$O, 310 K"), (32, 310, r"O$_2$, 310 K"), (180, 310, r"glucose, 310 K")]:
    mm = m * amu; p = 4 * np.pi * v ** 2 * (mm / (2 * np.pi * kB * T)) ** 1.5 * np.exp(-mm * v ** 2 / (2 * kB * T))
    ax.plot(v, p * 1e3, label=lab)
ax.set_xlabel(r"Speed $v$ (m s$^{-1}$)"); ax.set_ylabel(r"$p(v)$ (10$^{-3}$ s m$^{-1}$)"); ax.legend()
save(fig, "ch04-maxwell", ch, "## The Maxwell–Boltzmann distribution",
     "Maxwell–Boltzmann speed distributions at body temperature for molecules of different mass. Heavier molecules move more slowly, but all share the same mean kinetic energy, $\\frac32k_\\mathrm BT$.")

# relative fluctuations 1/sqrt(n)
fig, ax = figure(4.4, 3.0)
n = np.logspace(0, 24, 200); ax.loglog(n, 1 / np.sqrt(n), color=C["blue"])
for nn, lab, off in [(1, "single molecule", (8, 0)), (1e2, "transcription factors", (8, 2)), (1e4, "abundant proteins", (8, 2)), (6e23, "1 mol", (-30, 8))]:
    ax.plot(nn, 1 / np.sqrt(nn), "o", color=C["red"]); ax.annotate(lab, (nn, 1 / np.sqrt(nn)), xytext=off, textcoords="offset points", fontsize=8)
ax.set_xlabel("Number of molecules $n$"); ax.set_ylabel("Relative fluctuation")
save(fig, "ch04-fluctuations", ch, "## Energy fluctuations and the equivalence of ensembles",
     "Relative fluctuations scale as $1/\\sqrt n$ (@eq-relative-fluct). They are negligible for macroscopic samples but of order 10–100 % for the molecule numbers typical of regulatory proteins in a cell.")

# ======================= Chapter 5 =========================================
ch = "05-quantum-statistical-mechanics.qmd"
fig, ax = figure(4.4, 3.0)
e = np.linspace(-3, 4, 400)
ax.plot(e, 1 / (np.exp(e) + 1), label="Fermi–Dirac")
eb = e[e > 0.02]; ax.plot(eb, 1 / (np.exp(eb) - 1), label="Bose–Einstein")
ax.plot(e, np.exp(-e), "--", label="Maxwell–Boltzmann")
ax.set_ylim(0, 2); ax.set_xlabel(r"$(\varepsilon-\mu)/k_\mathrm{B}T$"); ax.set_ylabel(r"$\bar n(\varepsilon)$"); ax.legend()
save(fig, "ch05-occupations", ch, "### Occupation-number representation",
     "Mean occupation numbers of a single-particle state (@eq-fd-be). The three distributions coincide when $\\varepsilon-\\mu\\gg k_\\mathrm BT$ (the classical limit). Fermions never exceed one particle per state; bosonic occupation diverges as $\\varepsilon\\to\\mu$.")

fig, ax = figure(4.4, 3.0)
t = np.linspace(0.01, 1.5, 300)
cE = lambda t: (1 / t) ** 2 * np.exp(1 / t) / (np.exp(1 / t) - 1) ** 2
from scipy.integrate import quad
def cD(t):
    xd = 1 / t
    return 3 * t ** 3 * quad(lambda x: x ** 4 * np.exp(x) / (np.exp(x) - 1) ** 2, 0, xd)[0]
ax.plot(t, cE(t), label=r"Einstein ($T/\Theta_\mathrm{E}$)")
ax.plot(t, [cD(tt) for tt in t], label=r"Debye ($T/\Theta_\mathrm{D}$)")
ax.axhline(1, ls=":", color=C["grey"]); ax.text(1.05, 1.03, "Dulong–Petit", color=C["grey"])
ax.set_xlabel(r"Reduced temperature $T/\Theta$"); ax.set_ylabel(r"$c_V/3R$"); ax.legend(loc="lower right")
save(fig, "ch05-heat-capacity", ch, "### Lattice vibrations",
     "Molar heat capacity of a crystal in the Einstein and Debye models, as a fraction of the classical value $3R$. Both approach Dulong–Petit at high temperature. At low temperature the Einstein model decays exponentially, while the Debye model gives the observed $T^3$ law.")

fig, ax = figure(4.4, 3.0)
h = 6.62607e-34; c0 = 2.998e8
lam = np.linspace(100e-9, 3000e-9, 500)
for T, col in [(5800, C["orange"]), (3000, C["red"])]:
    B = 2 * h * c0 ** 2 / lam ** 5 / (np.exp(h * c0 / (lam * kB * T)) - 1)
    ax.plot(lam * 1e9, B / B.max(), color=col, label=f"{T} K")
ax.axvspan(400, 700, color=C["yellow"], alpha=0.25, lw=0); ax.text(550, 1.03, "visible", ha="center", fontsize=8)
ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("Spectral radiance (normalized)"); ax.legend()
save(fig, "ch05-planck", ch, "### Black-body radiation",
     "Planck spectra (each normalized to its maximum) of black bodies at 5800 K (the solar surface) and 3000 K. The solar spectrum peaks in the visible range used by photosynthesis and vision.")

# ======================= Chapter 6 =========================================
ch = "06-interacting-systems-solutions.qmd"
fig, ax = figure(4.4, 3.0)
r = np.linspace(0.3, 4, 300); lB = 0.71
for I, col in [(0.01, C["sky"]), (0.15, C["blue"]), (1.0, C["purple"])]:
    kap = np.sqrt(I) / 0.304; ax.plot(r, lB / r * np.exp(-kap * r), color=col, label=f"$I$ = {I:g} M")
ax.plot(r, lB / r, "--", color="black", label="unscreened")
ax.set_ylim(0, 2.5); ax.set_xlabel("Distance $r$ (nm)"); ax.set_ylabel(r"$e\psi/k_\mathrm{B}T$ (unit charge)"); ax.legend()
save(fig, "ch06-screening", ch, "### Poisson–Boltzmann equation",
     "Electrostatic potential of a unit charge in water at 298 K, unscreened and screened by electrolyte at three ionic strengths (point-charge Debye–Hückel form). At physiological ionic strength (≈0.15 M) interactions are cut off beyond about 1 nm.")

fig, ax = figure(4.4, 3.0)
sI = np.linspace(0, 0.6, 200)
for z in [1, 2, 3, 4]:
    ax.plot(sI ** 2, np.exp(-1.1758 * z ** 2 * sI / (1 + 1.6 * sI)), label=f"$|z|$ = {z}")
ax.set_xlabel("Ionic strength $I$ (M)"); ax.set_ylabel(r"Activity coefficient $\gamma$"); ax.set_yscale("log"); ax.legend()
save(fig, "ch06-activity", ch, "### Activity coefficients",
     "Activity coefficients from the extended Debye–Hückel equation used in biochemical tables ($A = 1.1758$ M$^{-1/2}$, $Ba = 1.6$ M$^{-1/2}$, 298 K). Because $\\ln\\gamma\\propto z^2$, multiply charged species such as ATP$^{4-}$ deviate strongly from ideality.")

fig, ax = figure(4.4, 3.2)
def fh_binodal(L):
    phi = np.concatenate([np.logspace(-8, -2, 400), np.linspace(0.01, 0.999999, 4000)])
    chic = 0.5 * (1 + 1 / np.sqrt(L)) ** 2; pc = 1 / (1 + np.sqrt(L))
    out = []
    for chi in np.linspace(chic * 1.0005, chic + 1.0, 80):
        g = (1 - phi) * np.log(1 - phi) + phi / L * np.log(phi) + chi * phi * (1 - phi)
        # lower convex hull (Andrew's monotone chain)
        hull = []
        for i in range(len(phi)):
            while len(hull) >= 2:
                i1, i2 = hull[-2], hull[-1]
                if (phi[i2]-phi[i1])*(g[i]-g[i1]) - (g[i2]-g[i1])*(phi[i]-phi[i1]) <= 0: hull.pop()
                else: break
            hull.append(i)
        gaps = [(hull[k], hull[k+1]) for k in range(len(hull)-1) if hull[k+1]-hull[k] > 5]
        if gaps:
            a, b = max(gaps, key=lambda p: phi[p[1]]-phi[p[0]])
            out.append((chi, phi[a], phi[b]))
    return np.array(out), pc, chic
for L, col in [(1, C["blue"]), (10, C["orange"]), (100, C["green"])]:
    arr, pc, chic = fh_binodal(L)
    ax.plot(np.r_[arr[::-1, 1], pc, arr[:, 2]], np.r_[arr[::-1, 0], chic, arr[:, 0]], color=col, label=f"$L$ = {L}")
ax.invert_yaxis(); ax.set_xlabel(r"Polymer volume fraction $\phi$"); ax.set_ylabel(r"$\chi$  (increases as $T$ falls)"); ax.legend()
save(fig, "ch06-flory-huggins", ch, "### Polymers: Flory–Huggins theory",
     "Coexistence curves of the Flory–Huggins model for chains of $L$ segments. The $\\chi$ axis is inverted so that low temperature (large $\\chi$) is at the bottom. Longer chains phase-separate at smaller $\\chi$ and lower volume fractions, which is why weakly interacting biopolymers readily form condensates.")

fig, ax = figure(4.4, 3.0)
T = np.linspace(240, 350, 400); Tm, Hm, Cp = 333, 400, 8
dG = Hm * (1 - T / Tm) + Cp * (T - Tm - T * np.log(T / Tm))
ax.plot(T - 273.15, dG, color=C["blue"]); ax.axhline(0, color="black", lw=0.6)
ax.set_xlabel("Temperature (°C)"); ax.set_ylabel(r"$\Delta G_\mathrm{unf}$ (kJ mol$^{-1}$)")
ax.annotate("heat\ndenaturation", (Tm - 273.15, 0), xytext=(-55, -45), textcoords="offset points", arrowprops=dict(arrowstyle="->"))
i0 = np.where(np.diff(np.sign(dG)))[0][0]
ax.annotate("cold\ndenaturation", (T[i0] - 273.15, 0), xytext=(10, -45), textcoords="offset points", arrowprops=dict(arrowstyle="->"))
save(fig, "ch06-cold-denaturation", ch, "### The hydrophobic effect",
     "Stability curve of a protein with a large heat-capacity change of unfolding (parameters of Exercise 6). Stability is maximal at an intermediate temperature and is lost both on heating and on cooling.")

# ======================= Chapter 7 =========================================
ch = "07-macromolecules.qmd"
fig, ax = figure(4.8, 3.0)
x, y = smooth_landscape([0, 1, 2, 3, 4], [1.5, 0, 3.0, 0.8, 2.2])
ax.plot(x, y, color="black")
ax.annotate("", (1, 3.0), (1, 0), arrowprops=dict(arrowstyle="<->", color=C["red"]))
ax.text(0.93, 2.2, r"$G^\ddagger - G_A$", color=C["red"], ha="right")
ax.annotate("", (3, 3.0), (3, 0.8), arrowprops=dict(arrowstyle="<->", color=C["blue"]))
ax.text(3.08, 2.6, r"$G^\ddagger - G_B$", color=C["blue"], ha="left")
ax.plot([1, 3], [3.0, 3.0], ":", color=C["grey"])
ax.text(1, -0.35, "A", ha="center"); ax.text(3, 0.45, "B", ha="center"); ax.text(2, 3.15, "‡", ha="center")
ax.set_xticks([]); ax.set_xlabel("Reaction coordinate"); ax.set_ylabel(r"Free energy $G$ (units of $RT$)")
save(fig, "ch07-landscape", ch, "## Energy landscapes, rates and chemical potentials {#sec-landscape}",
     "Free-energy landscape of a two-state molecule. Rates out of each basin depend on the barrier measured from that basin (@eq-landscape-rates). Their ratio depends only on $G_B-G_A$ (detailed balance).")

fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.8))
T = np.linspace(300, 360, 400); Tm, H = 330, 350e3
K = np.exp(-H / 8.314 * (1 / T - 1 / Tm)); PU = K / (1 + K)
axs[0].plot(T - 273.15, PU, color=C["blue"]); axs[0].set_xlabel("Temperature (°C)"); axs[0].set_ylabel("Fraction unfolded")
axs[1].plot(T - 273.15, H ** 2 / (8.314 * T ** 2) * PU * (1 - PU) / 1e3, color=C["red"])
axs[1].set_xlabel("Temperature (°C)"); axs[1].set_ylabel(r"Excess $C_P$ (kJ mol$^{-1}$K$^{-1}$)")
save(fig, "ch07-unfolding", ch, "### Thermal unfolding and the van 't Hoff analysis",
     "Thermal unfolding of a two-state protein ($T_m = 330$ K, $\\Delta H = 350$ kJ mol$^{-1}$, $\\Delta C_P$ neglected). Left: fraction unfolded. Right: excess heat capacity measured by differential scanning calorimetry; the area under the peak is $\\Delta H$.")

fig, ax = figure(4.4, 3.0)
lns = np.linspace(-0.3, 0.3, 300); s = np.exp(lns)
for sig in [1, 1e-2, 1e-4]:
    lam = (1 + s + np.sqrt((1 - s) ** 2 + 4 * sig * s)) / 2
    th = np.gradient(np.log(lam), lns); ax.plot(lns, th, label=rf"$\sigma = 10^{{{int(np.log10(sig))}}}$" if sig < 1 else r"$\sigma = 1$")
ax.set_xlabel(r"$\ln s$"); ax.set_ylabel(r"Fractional helicity $\theta$"); ax.legend()
save(fig, "ch07-helix-coil", ch, "## The helix–coil transition",
     "Zimm–Bragg helix–coil transition for a long chain. Smaller nucleation parameters $\\sigma$ make the transition sharper: the slope at the midpoint is $1/(4\\sqrt\\sigma)$.")

fig, ax = figure(4.4, 3.0)
xr = np.linspace(0, 0.97, 300)
for lp, lab in [(50, "dsDNA, $\\ell_p$ = 50 nm"), (0.4, "unfolded protein, $\\ell_p$ = 0.4 nm")]:
    f = 4.11 / lp * (1 / (4 * (1 - xr) ** 2) - 0.25 + xr)
    ax.plot(xr, f, label=lab)
ax.set_yscale("log"); ax.set_ylim(1e-2, 1e3)
ax.set_xlabel(r"Relative extension $x/L_c$"); ax.set_ylabel("Force (pN)"); ax.legend()
save(fig, "ch07-wlc", ch, "### Worm-like chain",
     "Force–extension curves of the worm-like chain (Marko–Siggia interpolation) at 298 K. Stiff DNA extends at sub-piconewton forces. Flexible polypeptides require forces a hundred times larger for the same relative extension.")

write_registry()
print("Part I–II figures done")
