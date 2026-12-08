"""Second figure pass: additional figures for chapters that had few (fixed random seeds)."""
import numpy as np
from scipy.stats import gamma as gamma_dist
from figstyle import plt, C, figure, save, write_registry

rng = np.random.default_rng(7)

# ---------------- Chapter 4: concentration of the energy distribution ------------
ch = "04-classical-statistical-mechanics.qmd"
fig, ax = figure(4.6, 3.0)
e = np.linspace(0, 3, 600)
for N, col in [(10, C["sky"]), (100, C["blue"]), (1000, C["green"])]:
    k = 1.5 * N  # energy of N ideal-gas molecules: Gamma(3N/2), mean 3N kT/2
    ax.plot(e, gamma_dist.pdf(e, k, scale=1 / k), color=col, label=f"$N$ = {N}")
ax.set_xlabel(r"Energy per molecule, $E/\langle E\rangle$"); ax.set_ylabel("Probability density"); ax.legend(fontsize=8)
save(fig, "ch04-energy-concentration", ch, "## Energy fluctuations and the equivalence of ensembles",
     "Canonical distribution of the total energy of $N$ classical ideal-gas molecules, scaled by its mean. The relative width falls as $\\sqrt{2/3N}$; for a macroscopic system the canonical energy is as sharp as the microcanonical one, which is why the ensembles agree.")

# ---------------- Chapter 10 (membranes chapter): Overton ---------------------------
ch = "10-self-assembly-membranes.qmd"
fig, ax = figure(4.6, 3.0)
dG = np.linspace(-10, 80, 200)                 # transfer free energy water -> core, kJ/mol
RT = 2.577; Dm, d = 1e-6, 3e-7                  # cm^2/s, cm (3 nm core)
P = np.exp(-dG / RT) * Dm / d
ax.semilogy(dG, P, color=C["blue"], label=r"$P = K_pD_m/d$")
for x, lab in [(0, "O$_2$, CO$_2$"), (21, "water"), (45, "glucose"), (74, "small ions")]:
    y = np.exp(-x / RT) * Dm / d; ax.plot(x, y, "o", color=C["red"])
    ax.annotate(lab, (x, y), xytext=(6, 4), textcoords="offset points", fontsize=8)
ax.set_xlabel(r"Free energy of transfer to the core, $\Delta G_\mathrm{tr}$ (kJ mol$^{-1}$)")
ax.set_ylabel(r"Permeability $P$ (cm s$^{-1}$)"); ax.legend(fontsize=8, loc="upper right")
save(fig, "ch10-overton", ch, "## Permeability: partition and diffusion",
     "Solubility–diffusion model of passive permeability ($D_m = 10^{-6}$ cm$^2$ s$^{-1}$, core thickness 3 nm, 310 K). Each 6 kJ mol$^{-1}$ of transfer free energy lowers $P$ about tenfold. The points mark the transfer free energies that reproduce the orders of magnitude quoted in the text for gases, water, glucose and small ions; they are not measured values.")

# ---------------- Chapter 11 (electrochemistry): protons per ATP ------------------
ch = "11-electrochemistry-membranes.qmd"
fig, ax = figure(4.6, 3.0)
dp = np.linspace(0, 250, 200); F = 96.485e-3  # kJ mol^-1 mV^-1
for n, col in [(2.7, C["sky"]), (3.7, C["blue"]), (4.3, C["green"])]:
    ax.plot(dp, n * F * dp, color=col, label=f"$n$ = {n:g} H$^+$/ATP")
ax.axhspan(45, 55, color=C["orange"], alpha=0.2, lw=0); ax.text(5, 50, r"$\Delta G_\mathrm{synth}$ in vivo", va="center", fontsize=8)
ax.axvline(200, ls=":", color=C["grey"]); ax.text(203, 5, r"typical $\Delta p$", fontsize=8, color=C["grey"])
ax.set_xlabel(r"Proton-motive force $\Delta p$ (mV)"); ax.set_ylabel(r"$nF\Delta p$ (kJ mol$^{-1}$)"); ax.legend(fontsize=8, loc="upper left")
save(fig, "ch11-pmf-atp", ch, "## Proton-motive force and chemiosmotic coupling",
     "Free energy delivered by $n$ protons crossing the inner mitochondrial membrane, compared with the free energy needed to make ATP in vivo (shaded band, approximate). Synthesis is possible only where a line lies above the band; the number of protons per ATP fixes the minimal proton-motive force.")

# ---------------- Chapter 12 (kinetics): Gibbs energy as Lyapunov function ---------
ch = "12-chemical-kinetics.qmd"
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.6, 2.6))
kf, kb = 2.0, 1.0; t = np.linspace(0, 1.5, 400)
for a0, col in [(0.95, C["blue"]), (0.05, C["orange"])]:
    a = kb / (kf + kb) + (a0 - kb / (kf + kb)) * np.exp(-(kf + kb) * t); b = 1 - a
    a, b = np.clip(a, 1e-9, None), np.clip(b, 1e-9, None)
    g = a * np.log(a) + b * np.log(b * kb / kf)           # G/RT per total amount, mu_B0 - mu_A0 = -RT ln(kf/kb)
    s = (kf * a - kb * b) * np.log(kf * a / (kb * b))
    ax.plot(t, g - g[-1], color=col, label=f"$c_A(0)/c_T$ = {a0:g}"); ax2.plot(t, s, color=col)
ax.set_xlabel("Time"); ax.set_ylabel(r"$[G(t) - G_\mathrm{eq}]/RTN_T$"); ax.legend(fontsize=8)
ax2.set_xlabel("Time"); ax2.set_ylabel(r"$T\sigma/RTc_T$ (entropy production)")
save(fig, "ch12-lyapunov", ch, "## The second law for reaction kinetics",
     "Relaxation of $A\\rightleftharpoons B$ ($k_+ = 2$, $k_- = 1$) from two initial conditions on opposite sides of equilibrium. Left: the Gibbs energy decreases monotonically to its minimum. Right: the entropy production rate, $(v^+-v^-)\\ln(v^+/v^-)$, is positive throughout and vanishes only at equilibrium.")

# ---------------- Chapter 13 (LIT): Kedem–Katchalsky volume flux -------------------
ch = "13-linear-irreversible-thermodynamics.qmd"
fig, ax = figure(4.6, 3.0)
dP = np.linspace(-1, 2, 100); dPi = 1.0
for sr, col in [(1.0, C["blue"]), (0.5, C["orange"]), (0.0, C["green"])]:
    ax.plot(dP, dP - sr * dPi, color=col, label=rf"$\sigma_{{\mathrm{{r}}}}$ = {sr:g}")
ax.axhline(0, color="black", lw=0.6); ax.axvline(0, color="black", lw=0.6)
ax.set_xlabel(r"Hydrostatic pressure difference $\Delta P/\Delta\Pi$"); ax.set_ylabel(r"Volume flux $J_v/(L_p\Delta\Pi)$"); ax.legend(fontsize=8)
save(fig, "ch13-kk-flux", ch, "## Coupled transport across membranes",
     "Kedem–Katchalsky volume flux at a fixed osmotic difference $\\Delta\\Pi$. Flow stops when $\\Delta P = \\sigma_\\mathrm r\\Delta\\Pi$: a perfectly reflecting membrane ($\\sigma_\\mathrm r = 1$) supports the full van 't Hoff pressure, a leaky one supports only a fraction, and a membrane that does not discriminate ($\\sigma_\\mathrm r = 0$) supports none.")

# ---------------- Chapter 20 (enzymes): reversible Michaelis–Menten ----------------
ch = "20-enzymes.qmd"
fig, ax = figure(4.6, 3.0)
s = np.linspace(0, 20, 400); Ks, Kp, Vf, Keq = 1.0, 2.0, 1.0, 10.0
Vr = Vf * Kp / (Keq * Ks)                     # Haldane
for p, col in [(0, C["blue"]), (20, C["orange"]), (100, C["green"])]:
    v = (Vf * s / Ks - Vr * p / Kp) / (1 + s / Ks + p / Kp)
    ax.plot(s, v, color=col, label=f"$p$ = {p}")
    if p: ax.plot(p / Keq, 0, "o", color=col)
ax.axhline(0, color="black", lw=0.6)
ax.set_xlabel(r"Substrate $s/K_S^M$"); ax.set_ylabel(r"Net rate $v/V_{\mathrm{f}}$"); ax.legend(fontsize=8, title=r"product ($K_S^M$ units)", title_fontsize=8)
save(fig, "ch20-reversible-mm", ch, "### Reversible Michaelis–Menten and the Haldane relation",
     "Reversible Michaelis–Menten kinetics with $K_\\mathrm{eq} = 10$ and the reverse parameters fixed by the Haldane relation. With product present, the net rate changes sign at $s = p/K_\\mathrm{eq}$ (dots), where the reaction is at equilibrium, whatever the enzyme's kinetic constants.")

write_registry()
