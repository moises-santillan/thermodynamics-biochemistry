"""Figures for Parts III and IV (Chapters 8–13)."""
import numpy as np
from figstyle import (plt, C, figure, save, blank, box, node, arrow,
                      smooth_landscape, write_registry)

RT298 = 8.314e-3 * 298  # kJ/mol

# ======================= Chapter 8 =========================================
ch = "08-chemical-equilibrium.qmd"
fig, ax = figure(4.4, 3.0)
xi = np.linspace(1e-4, 1 - 1e-4, 400)
for dG0, lab in [(-1.4, r"$\Delta_\mathrm{r}G^\circ = -1.4RT$ ($K=4$)"), (0, r"$\Delta_\mathrm{r}G^\circ = 0$"), (1.4, r"$\Delta_\mathrm{r}G^\circ = +1.4RT$")]:
    G = (1 - xi) * np.log(1 - xi) + xi * np.log(xi) + dG0 * xi
    l, = ax.plot(xi, G, label=lab); i = np.argmin(G); ax.plot(xi[i], G[i], "o", color=l.get_color())
ax.set_xlabel(r"Extent of reaction $\xi$ (fraction converted)"); ax.set_ylabel(r"$G/NRT$ (relative)"); ax.legend(fontsize=8)
save(fig, "ch08-G-extent", ch, "## Stoichiometry and extent of reaction",
     "Gibbs energy of an ideal isomerization $A\\rightleftharpoons B$ as a function of the extent of reaction. The slope is $\\Delta_\\mathrm rG$; equilibrium (dots) is the minimum, where $\\Delta_\\mathrm rG = 0$ and $\\bar c_B/\\bar c_A = K$.")

fig, ax = figure(4.6, 3.0)
labels = ["glucose + P$_\\mathrm{i}$\n→ G6P", "ATP → ADP\n+ P$_\\mathrm{i}$", "glucose + ATP\n→ G6P + ADP"]
vals = [14, -31, -17]
bars = ax.bar(range(3), vals, color=[C["red"], C["blue"], C["green"]], width=0.6)
for b, v in zip(bars, vals): ax.text(b.get_x() + b.get_width() / 2, v + (1.5 if v > 0 else -4), f"{v:+d}", ha="center")
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel(r"$\Delta_\mathrm{r}G'^\circ$ (kJ mol$^{-1}$)"); ax.set_ylim(-38, 22)
save(fig, "ch08-coupling", ch, "## Coupled reactions",
     "Coupling in hexokinase. Glucose phosphorylation by inorganic phosphate is unfavourable; coupled to ATP hydrolysis by the enzyme, the overall reaction has $\\Delta_\\mathrm rG'^\\circ\\approx-17$ kJ mol$^{-1}$ (approximate standard transformed values at pH 7).")

fig, ax = figure(4.4, 3.0)
a = np.linspace(0, 6, 300)
ax.plot(a, 1 - np.exp(-a), color=C["blue"])
ax.set_xlabel(r"Affinity $\mathrm{A}/RT$"); ax.set_ylabel(r"Net / forward flux, $1-e^{-\mathrm{A}/RT}$")
for av in [1, 2.3]:
    ax.plot(av, 1 - np.exp(-av), "o", color=C["red"]); ax.annotate(f"{100*(1-np.exp(-av)):.0f} %", (av, 1 - np.exp(-av)), xytext=(8, -14), textcoords="offset points")
ax2 = ax.twiny(); ax2.set_xlim(np.array(ax.get_xlim()) * 2.577); ax2.set_xlabel(r"$-\Delta_\mathrm{r}G$ at 310 K (kJ mol$^{-1}$)")
save(fig, "ch08-flux-ratio", ch, "## Mass action from kinetics",
     "Fraction of the one-way forward flux that survives as net flux, $1-e^{-\\mathcal A/RT}$ (@eq-flux-ratio). Reactions within about $RT$ of equilibrium waste most of their catalytic activity; beyond about $5RT$ ($\\approx13$ kJ mol$^{-1}$) they are effectively irreversible.")

fig, ax = figure(4.4, 3.0)
ratio = np.logspace(-2, 3, 300)
for pi, col in [(1e-3, C["sky"]), (5e-3, C["blue"]), (20e-3, C["purple"])]:
    dG = -32 - 2.577 * np.log(ratio / pi)  # ADP*Pi/ATP = Pi/ratio
    ax.semilogx(ratio, -dG, color=col, label=f"[P$_\\mathrm{{i}}$] = {pi*1e3:g} mM")
ax.axhline(32, ls=":", color=C["grey"]); ax.text(200, 33.5, r"$-\Delta_\mathrm{r}G'^\circ$", color=C["grey"])
ax.axvline(10, ls="--", color=C["grey"], lw=0.8)
ax.set_xlabel("[ATP]/[ADP]"); ax.set_ylabel(r"$-\Delta_\mathrm{r}G'$ of hydrolysis (kJ mol$^{-1}$)"); ax.legend(fontsize=8)
save(fig, "ch08-atp", ch, "### How much free energy does ATP hydrolysis deliver?",
     "Free energy released by ATP hydrolysis as a function of the ATP/ADP ratio at 310 K, taking $\\Delta_\\mathrm rG'^\\circ = -32$ kJ mol$^{-1}$. At typical cytosolic ratios (dashed line, ≈10) and millimolar phosphate, hydrolysis releases 50–55 kJ mol$^{-1}$, far more than the standard value.")

# ======================= Chapter 9 =========================================
ch = "09-binding-cooperativity.qmd"
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.8))
c = np.logspace(-2, 2, 400)
for n, lab in [(1, "Langmuir ($n_\\mathrm{H}$ = 1)"), (2, "Hill, $n_\\mathrm{H}$ = 2"), (4, "Hill, $n_\\mathrm{H}$ = 4")]:
    th = c ** n / (1 + c ** n)
    axs[0].plot(c[c <= 5], th[c <= 5], label=lab); axs[1].semilogx(c, th)
axs[0].set_xlabel(r"$c/K_{1/2}$"); axs[0].set_ylabel(r"Saturation $\theta$"); axs[0].legend(fontsize=8)
axs[1].set_xlabel(r"$c/K_{1/2}$ (log scale)")
for a_ in axs: a_.axhline(0.5, ls=":", color=C["grey"], lw=0.8)
save(fig, "ch09-hill", ch, "### Two identical sites: the Hill equation",
     "Hyperbolic (non-cooperative) and cooperative binding curves on linear (left) and logarithmic (right) concentration axes. On the log axis the slope at half saturation equals the variance of occupancy (@eq-binding-polynomial), which cooperativity enhances.")

fig, ax = blank(4.6, 3.6, (0, 8), (0, 6.4))
pos = {"R": (1.4, 1.0), "RX": (6.6, 1.0), "RY": (1.4, 5.2), "RXY": (6.6, 5.2)}
for k, (x, y) in pos.items(): box(ax, x, y, k, w=1.5, h=0.8)
arrow(ax, pos["R"], pos["RX"], r"$K_X$", off=(0, -0.35)); arrow(ax, pos["RX"], pos["R"], rad=0.0)
arrow(ax, pos["R"], pos["RY"], r"$K_Y$", off=(-0.5, 0)); arrow(ax, pos["RY"], pos["R"])
arrow(ax, pos["RY"], pos["RXY"], r"$K_X/\omega$", off=(0, 0.35)); arrow(ax, pos["RXY"], pos["RY"])
arrow(ax, pos["RX"], pos["RXY"], r"$K_Y/\omega$", off=(0.65, 0)); arrow(ax, pos["RXY"], pos["RX"])
ax.text(4, 3.1, r"$\Delta G^\circ_{XY} = \Delta G^\circ_X + \Delta G^\circ_Y - RT\ln\omega$", ha="center", fontsize=9)
save(fig, "ch09-cycle", ch, "### Two different ligands",
     "Thermodynamic cycle for a receptor with two binding sites. Detailed balance around the square requires the product of dissociation constants to be path-independent. Cooperativity appears as an interaction free energy $-RT\\ln\\omega$ that makes the doubly bound state more ($\\omega>1$) or less ($\\omega<1$) stable than additivity predicts.")

fig, ax = figure(4.4, 3.0)
c = np.logspace(-1, 3, 400); L, KR, KT, n = 1e4, 1.0, 100.0, 4
PR = (1 + c / KR) ** n; PT = L * (1 + c / KT) ** n
theta = (c / KR * (1 + c / KR) ** (n - 1) + L * c / KT * (1 + c / KT) ** (n - 1)) / (PR + PT)
ax.semilogx(c, theta, color="black", label=r"saturation $\theta$")
ax.semilogx(c, PR / (PR + PT), "--", color=C["red"], label="fraction in R")
ax.semilogx(c, c / (KR + c), ":", color=C["blue"], label="pure R")
ax.semilogx(c, c / (KT + c), ":", color=C["green"], label="pure T")
ax.set_xlabel(r"Ligand concentration ($\mu$M)"); ax.set_ylabel("Fraction"); ax.legend(fontsize=8)
save(fig, "ch09-mwc", ch, "## Allostery: the MWC model",
     "Monod–Wyman–Changeux model with four sites ($L = 10^4$, $K_R = 1\\ \\mu$M, $K_T = 100\\ \\mu$M). Binding pulls the protein from the low-affinity T state into the high-affinity R state (dashed). The resulting saturation curve (solid) switches from the pure-T to the pure-R hyperbola over a narrow range, producing cooperativity.")

# ======================= Chapter 10 ========================================
ch = "11-electrochemistry-membranes.qmd"
fig, ax = figure(4.4, 3.0)
ions = ["K$^+$", "Cl$^-$", "Na$^+$", "Ca$^{2+}$"]; E = [-89, -89, 67, 132]
cols = [C["blue"], C["green"], C["orange"], C["purple"]]
ax.bar(range(4), E, color=cols, width=0.6)
ax.axhline(-70, ls="--", color=C["red"]); ax.text(3.45, -64, r"$V_m$ = −70 mV", color=C["red"], ha="right", fontsize=9)
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(range(4)); ax.set_xticklabels(ions); ax.set_ylabel("Nernst potential (mV)")
save(fig, "ch11-nernst", ch, "## The Nernst equation",
     "Nernst potentials of the main ions in a typical mammalian cell at 310 K, compared with the resting membrane potential. The vertical distance between each bar and $V_m$ is the driving force $V_m - E_X$, proportional to the free energy per mole of ion moved (@eq-driving-force).")

fig, ax = figure(4.4, 3.0)
r = np.logspace(-3, 2, 300); Ko, Ki, Nao, Nai, Clo, Cli, PCl = 5, 140, 145, 12, 110, 4, 0.45
V = 26.7 * np.log((Ko + r * Nao + PCl * Cli) / (Ki + r * Nai + PCl * Clo))
ax.semilogx(r, V, color="black")
ax.axhline(-89, ls=":", color=C["blue"]); ax.text(1.2e-3, -85, r"$E_\mathrm{K}$", color=C["blue"])
ax.axhline(67, ls=":", color=C["orange"]); ax.text(1.2e-3, 59, r"$E_\mathrm{Na}$", color=C["orange"])
ax.axvline(0.05, ls="--", color=C["grey"], lw=0.8); ax.text(0.055, 20, "rest", color=C["grey"], fontsize=8)
ax.set_xlabel(r"$P_\mathrm{Na}/P_\mathrm{K}$"); ax.set_ylabel(r"$V_m$ (mV)")
save(fig, "ch11-ghk", ch, "## Beyond equilibrium: the Goldman–Hodgkin–Katz equation",
     "Steady membrane potential from the GHK equation (@eq-ghk) as a function of the Na$^+$/K$^+$ permeability ratio, with $P_\\mathrm{Cl}/P_\\mathrm K = 0.45$ and the concentrations of the table, at 310 K. At rest $V_m$ lies near $E_\\mathrm K$; increasing $P_\\mathrm{Na}$, as during an action potential, drives it toward $E_\\mathrm{Na}$.")

fig, ax = figure(4.4, 3.0)
fixed = np.linspace(0, 300, 300); cs = 150
cKi = fixed / 2 + np.sqrt((fixed / 2) ** 2 + cs ** 2); cCli = cs ** 2 / cKi
ax.plot(fixed, 26.7 * np.log(cs / cKi), color=C["blue"], label=r"$V_m$ (mV)")
ax.set_xlabel(r"Impermeant anionic charge $|z_P|c_P$ (mM)"); ax.set_ylabel("Donnan potential (mV)", color=C["blue"])
ax2 = ax.twinx(); ax2.plot(fixed, (cKi + cCli - 2 * cs) * 8.314 * 310 / 1e3, color=C["red"])
ax2.set_ylabel(r"Excess osmotic pressure (kPa), small ions only", color=C["red"]); ax2.spines["right"].set_visible(True)
save(fig, "ch11-donnan", ch, "## Donnan equilibrium",
     "Donnan equilibrium with 150 mM KCl outside, at 310 K. Impermeant intracellular anions generate a negative equilibrium potential (blue) and an excess of small ions inside, whose osmotic pressure (red, not counting the macromolecules themselves) would swell a wall-less cell.")

# ======================= Chapter 11 ========================================
ch = "12-chemical-kinetics.qmd"
fig, ax = figure(4.4, 3.0)
t = np.linspace(0, 3, 300)
for kab, kba in [(1, 2), (3, 6), (2, 1)]:
    cA = kba / (kab + kba) + (1 - kba / (kab + kba)) * np.exp(-(kab + kba) * t)
    ax.plot(t, cA, label=rf"$k_{{AB}}={kab},\ k_{{BA}}={kba}$")
ax.set_xlabel("Time"); ax.set_ylabel(r"$c_A/c_T$"); ax.legend(fontsize=8)
save(fig, "ch12-relaxation", ch, "### First-order relaxation: $A\\rightleftharpoons B$",
     "Relaxation of $A\\rightleftharpoons B$ from pure $A$ (@eq-relaxation-AB). The first two cases share the same equilibrium (ratio of rate constants) but relax at different rates (sum of rate constants).")

fig, ax = figure(4.4, 3.0)
dG = np.linspace(20, 120, 300); k = 6.2e12 * np.exp(-dG / RT298)
ax.semilogy(dG, k, color="black")
for tt, lab in [(1e-6, "1 μs"), (1e-3, "1 ms"), (1, "1 s"), (3600, "1 h"), (3.15e7, "1 yr")]:
    ax.axhline(np.log(2) / tt, ls=":", color=C["grey"], lw=0.7); ax.text(21, np.log(2) / tt * 1.8, f"t½ = {lab}", ha="left", fontsize=7, color=C["grey"])
ax.set_xlabel(r"$\Delta G^\ddagger$ (kJ mol$^{-1}$)"); ax.set_ylabel(r"Rate constant $k$ (s$^{-1}$)")
save(fig, "ch12-eyring", ch, "### Arrhenius and transition-state theory",
     "Rate constants predicted by the Eyring equation at 298 K ($\\kappa = 1$, unimolecular) as a function of the activation free energy. Each 5.7 kJ mol$^{-1}$ changes the rate tenfold; the range from microseconds to years spans only about 70 kJ mol$^{-1}$.")

fig, ax = figure(4.4, 3.0)
r = np.linspace(1, 8, 300)
ax.plot(r, 1 - 1 / r, color=C["blue"], label="perfect absorber")
for kr_kd, col in [(1, C["orange"]), (0.2, C["green"])]:
    ax.plot(r, 1 - (1 / (1 + 1 / kr_kd)) / r, color=col, label=rf"$k_\mathrm{{r}}/k_\mathrm{{D}} = {kr_kd:g}$")
ax.axhline(1, ls=":", color=C["grey"]); ax.set_xlabel(r"Distance $r/R$"); ax.set_ylabel(r"$\rho(r)/\rho_\infty$"); ax.legend(fontsize=8)
save(fig, "ch12-smoluchowski", ch, "### Diffusion-limited association",
     "Steady-state concentration of $B$ around a reactive $A$ molecule. For a perfectly absorbing target ($\\rho(R) = 0$) the encounter rate is Smoluchowski's $k_\\mathrm D$. With a finite intrinsic rate $k_\\mathrm r$ the depletion is partial and $1/k = 1/k_\\mathrm D + 1/k_\\mathrm r$.")

# ======================= Chapter 12 ========================================
ch = "13-linear-irreversible-thermodynamics.qmd"
fig, ax = figure(4.4, 3.0)
for q in [1.0, 0.99, 0.95, 0.8, 0.5]:
    x = np.linspace(-q, 0, 400); eta = -x * (x + q) / (q * x + 1)
    ax.plot(-x / q, eta, label=f"$q$ = {q:g}")
ax.set_xlabel(r"Load, $-x/q$ (0 = no load, 1 = stall)"); ax.set_ylabel(r"Efficiency $\eta$"); ax.legend(fontsize=8, ncol=2)
save(fig, "ch13-efficiency", ch, "### Energy converters and the degree of coupling",
     "Efficiency of a linear energy converter as a function of load for several degrees of coupling $q$. Only perfectly coupled converters approach $\\eta = 1$, and then only near stall; for $q<1$ the maximal efficiency @eq-eta-max is reached at intermediate load.")

fig, ax = figure(4.4, 3.0)
x = np.linspace(-1, 0, 300); q = 1.0
P = -x * (x + q); eta = -x * (x + q) / (q * x + 1)
ax.plot(-x, P / P.max(), label="output power (normalized)"); ax.plot(-x, eta, label="efficiency")
ax.axvline(0.5, ls=":", color=C["grey"]); ax.text(0.52, 1.02, r"max power: $\eta = 1/2$", fontsize=8)
ax.set_xlabel("Load (fraction of stall)"); ax.legend(fontsize=8, loc="lower center")
save(fig, "ch13-power", ch, "### Energy converters and the degree of coupling",
     "Power–efficiency trade-off of a perfectly coupled linear converter. Power is maximal at half the stall load, where the efficiency is $1/2$; efficiency approaches 1 only as power vanishes.")

fig, ax = figure(4.4, 3.0)
X1 = np.linspace(-2, 1, 300); L11, L12, L22, X2 = 1.0, 0.6, 1.0, 1.0
sig = L11 * X1 ** 2 + 2 * L12 * X1 * X2 + L22 * X2 ** 2; J1 = L11 * X1 + L12 * X2
ax.plot(X1, sig, label=r"entropy production $\sigma$"); ax.plot(X1, J1, "--", label="free flux $J_1$")
ax.axhline(0, color="black", lw=0.6); x0 = -L12 * X2 / L11; ax.plot(x0, L11 * x0 ** 2 + 2 * L12 * x0 + L22, "o", color="black")
ax.set_xlabel(r"Free force $X_1$ (fixed $X_2$)"); ax.legend(fontsize=8)
save(fig, "ch13-min-entropy", ch, "## Minimum entropy production",
     "Prigogine's minimum entropy production in the linear regime. With $X_2$ held fixed, $\\sigma$ is a parabola in the free force $X_1$; its minimum (dot) is exactly where the free flux $J_1$ vanishes, i.e. at the steady state. (Illustrative coefficients $L_{11} = L_{22} = 1$, $L_{12} = 0.6$.)")

# ======================= Chapter 13 ========================================
ch = "14-nonequilibrium-steady-states.qmd"
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.8), sharey=True)
for ax, (mus, title) in zip(axs, [((0, 0, 0), "closed: equilibrium"), ((3, 1.6, 0), "open: steady state with flux")]):
    for i, (mu, lab) in enumerate(zip(mus, ["S", "M", "W"])):
        ax.plot([i - 0.3, i + 0.3], [mu, mu], color="black", lw=2.5); ax.text(i, mu + 0.2, rf"$\mu_{lab}$", ha="center")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["S", "M", "W"]); ax.set_title(title); ax.set_xlim(-0.6, 2.6)
    if mus[0] > 0:
        ax.annotate("", (2, 0.6), (0, 2.6), arrowprops=dict(arrowstyle="->", color=C["red"], lw=1.5)); ax.text(1.05, 2.4, "flux $J$", color=C["red"])
axs[0].set_ylabel("Chemical potential (units of $RT$)"); axs[0].set_ylim(-0.6, 3.8)
save(fig, "ch14-closed-open", ch, "### Free-energy balance",
     "Chemical potentials along the pathway $S\\rightleftharpoons M\\rightleftharpoons W$. Left, closed system: the three potentials are equal and no net flux flows. Right, source and sink held by reservoirs: $\\mu_M$ settles between $\\mu_S$ and $\\mu_W$, a steady flux runs downhill, and free energy is dissipated at the rate $J\\,\\Delta\\mu$.")

fig, ax = blank(4.2, 4.0, (-0.6, 6.6), (-0.6, 5.6))
p = {1: (1, 1), 2: (5, 1), 3: (3, 4.4)}
for k, (x, y) in p.items(): node(ax, x, y, str(k), r=0.42)
for (i, j, lab, off) in [(1, 2, r"$k_{12}$", (0, -0.75)), (2, 3, r"$k_{23}$", (0.8, 0.35)), (3, 1, r"$k_{31}$", (-0.8, 0.35))]:
    arrow(ax, p[i], p[j], lab, rad=0.35, off=off, color=C["blue"])
    arrow(ax, p[j], p[i], None, rad=0.0, color=C["grey"])
ax.text(3, 2.25, r"$\mathrm{A}_C = RT\ln\dfrac{k_{12}k_{23}k_{31}}{k_{21}k_{32}k_{13}}$", ha="center", fontsize=9)
save(fig, "ch14-cycle", ch, "### Steady states via the matrix-tree theorem",
     "A three-state cycle. Forward transitions (blue) have rates $k_{12},k_{23},k_{31}$; backward transitions (grey, straight) have rates $k_{21},k_{32},k_{13}$. The cycle affinity is the logarithm of the ratio of the rate products around the cycle. It vanishes (Wegscheider condition) if and only if the stationary state is an equilibrium.")

fig, ax = figure(4.4, 3.0)
A = np.linspace(-4, 8, 300)
for Sig, lab in [(1, "fast machine"), (3, "slow machine")]:
    ax.plot(A, (np.exp(A) - 1) / Sig / np.exp(A / 2) / 4, label=lab)  # illustrative symmetric split
ax.axhline(0, color="black", lw=0.6); ax.axvline(0, color="black", lw=0.6)
ax.set_xlabel(r"Cycle affinity $\mathrm{A}_C/RT$"); ax.set_ylabel(r"Cycle flux $J_C$ (arb. units)"); ax.legend(fontsize=8)
save(fig, "ch14-flux-affinity", ch, "### Cycle decomposition",
     "Cycle flux as a function of cycle affinity for a model in which the drive is split symmetrically between forward and backward rates. The flux has the sign of the affinity and is linear in it only near equilibrium; the kinetic factor (here two values of the spanning-tree sum $\\Sigma$) sets its magnitude.")

fig, ax = blank(4.6, 3.2, (0, 8), (0, 5))
box(ax, 1.6, 2.5, "E", w=1.2); box(ax, 6.4, 2.5, "E–P", w=1.4)
arrow(ax, (1.6, 2.9), (6.4, 2.9), None, rad=-0.45, color=C["red"])
ax.text(4, 4.35, "kinase\nATP → ADP", ha="center", fontsize=9, color=C["red"])
arrow(ax, (6.4, 2.1), (1.6, 2.1), None, rad=-0.45, color=C["blue"])
ax.text(4, 0.35, "phosphatase\nE–P + H$_2$O → E + P$_\\mathrm{i}$", ha="center", fontsize=9, color=C["blue"])
ax.text(4, 2.5, r"$\mathrm{A}_C = \Delta G_\mathrm{ATP}\approx 20RT$", ha="center", fontsize=9)
save(fig, "ch14-phospho-cycle", ch, "### Phosphorylation–dephosphorylation cycles",
     "A phosphorylation–dephosphorylation cycle. One turn hydrolyses one ATP. Because the cycle affinity is large, the phosphorylated fraction is set by the kinase and phosphatase activities rather than by equilibrium thermodynamics, which makes it regulatable.")

write_registry()
print("Part III–IV figures done")
