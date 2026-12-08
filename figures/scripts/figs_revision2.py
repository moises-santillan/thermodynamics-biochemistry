"""Figures added in the second revision: new sections and schematic molecular illustrations."""
import numpy as np
from scipy.integrate import solve_ivp
from matplotlib.patches import Circle, Ellipse, Rectangle, FancyArrowPatch
from figstyle import plt, C, figure, save, blank, write_registry

# ---------------- Chapter 7: duplex melting at several strand concentrations -------
ch = "07-macromolecules.qmd"
fig, ax = figure(4.6, 3.0)
dH, dS = -300.0, -0.85          # kJ/mol, kJ/(mol K): an illustrative 10-12-bp duplex
T = np.linspace(290, 370, 400); R = 8.314e-3
for CT, col in [(1e-6, C["sky"]), (1e-5, C["blue"]), (1e-4, C["green"])]:
    K = np.exp(-(dH - T * dS) / (R * T)); a = K * CT / 2       # theta/(1-theta)^2 = K C_T/2
    theta = ((2 * a + 1) - np.sqrt(4 * a + 1)) / (2 * a)
    Tm = dH / (dS + R * np.log(CT / 4))
    ax.plot(T - 273.15, 1 - theta, color=col, label=f"$C_T$ = {CT*1e6:g} µM ($T_m$ = {Tm-273.15:.1f} °C)")
ax.axhline(0.5, ls=":", color=C["grey"])
ax.set_xlabel("Temperature (°C)"); ax.set_ylabel("Fraction of strands single-stranded"); ax.legend(fontsize=7, loc="lower right")
save(fig, "ch07-duplex-melting", ch, "### Melting of short duplexes",
     "Two-state melting of a short non-self-complementary DNA duplex ($\\Delta H^\\circ = -300$ kJ mol$^{-1}$, $\\Delta S^\\circ = -0.85$ kJ mol$^{-1}$K$^{-1}$, illustrative values) at three total strand concentrations. Because duplex formation is bimolecular, $T_m$ rises with concentration as @eq-duplex-tm predicts, about 7 K per tenfold.")

# ---------------- Chapter 10 (file 09b): packing-parameter cartoon ---------------------
ch = "10-self-assembly-membranes.qmd"
fig, ax = blank(7.0, 2.8, (0, 14), (0, 5.6))
def lipid(x, y, ang, tails=1, L=0.9, col=C["blue"]):
    hx, hy = x + 0 * np.cos(ang), y + 0 * np.sin(ang)
    ax.add_patch(Circle((hx, hy), 0.17, fc=col, ec="none"))
    for k in range(tails):
        off = (k - (tails - 1) / 2) * 0.12
        ox, oy = -np.sin(ang) * off, np.cos(ang) * off
        ax.plot([hx + ox, hx + ox + L * np.cos(ang)], [hy + oy, hy + oy + L * np.sin(ang)], color=C["grey"], lw=1.6)
# micelle: single-tail cones pointing inward
cx, cy, r = 2.3, 2.7, 1.25
for a in np.linspace(0, 2 * np.pi, 18, endpoint=False):
    lipid(cx + r * np.cos(a), cy + r * np.sin(a), a + np.pi, tails=1, L=1.0)
ax.text(cx, 0.35, "micelle\n(cone: $p<1/3$)", ha="center", fontsize=9)
# bilayer: two-tail cylinders
for i in range(9):
    x = 5.3 + i * 0.38
    lipid(x, 3.9, -np.pi / 2, tails=2, L=1.0, col=C["orange"]); lipid(x, 1.5, np.pi / 2, tails=2, L=1.0, col=C["orange"])
ax.text(6.8, 0.35, "bilayer\n(cylinder: $p\\approx1$)", ha="center", fontsize=9)
ax.annotate("", (9.0, 4.1), (9.0, 1.3), arrowprops=dict(arrowstyle="<->", lw=0.8))
ax.text(9.15, 2.7, "≈ 4–5 nm", fontsize=8, va="center")
# vesicle
vx, vy, vr = 12.0, 2.75, 1.55
for a in np.linspace(0, 2 * np.pi, 22, endpoint=False):
    lipid(vx + vr * np.cos(a), vy + vr * np.sin(a), a + np.pi, tails=2, L=0.5, col=C["green"])
for a in np.linspace(0, 2 * np.pi, 13, endpoint=False):
    lipid(vx + (vr - 1.15) * np.cos(a), vy + (vr - 1.15) * np.sin(a), a, tails=2, L=0.5, col=C["green"])
ax.text(vx, 0.35, "vesicle\n(closed bilayer)", ha="center", fontsize=9)
save(fig, "ch10-packing-cartoon", ch, "### Geometry decides shape: the packing parameter",
     "Schematic (not to scale) of how molecular shape selects the aggregate. Single-chain amphiphiles with large head groups are cone-shaped and pack into micelles; two-chain lipids are roughly cylindrical and pack into bilayers, which close into vesicles to eliminate their exposed edges. Heads are drawn as circles, hydrocarbon chains as lines.")

# ---------------- Chapter 20 (file 19): bisubstrate double-reciprocal plots -----------
ch = "20-enzymes.qmd"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.8, 2.8), sharey=True)
inv_a = np.linspace(-1.5, 4, 100); KA, KB, KiA, V = 1.0, 1.0, 1.0, 1.0
for b, col in [(0.5, C["sky"]), (1.0, C["blue"]), (4.0, C["green"])]:
    seq = (KA + KiA * KB / b) / V * inv_a + (1 + KB / b) / V
    pp = KA / V * inv_a + (1 + KB / b) / V
    ax1.plot(inv_a, seq, color=col, label=f"$b/K_B$ = {b:g}"); ax2.plot(inv_a, pp, color=col)
for ax, title in [(ax1, "sequential (ternary complex)"), (ax2, "ping-pong")]:
    ax.axhline(0, color="black", lw=0.6); ax.axvline(0, color="black", lw=0.6); ax.set_title(title, fontsize=9)
    ax.set_xlabel(r"$1/a$ (units of $1/K_A$)"); ax.set_ylim(-2, 12)
ax1.set_ylabel(r"$1/v$ (units of $1/V_\mathrm{max}$)"); ax1.legend(fontsize=7, loc="upper left")
save(fig, "ch20-bisubstrate", ch, "## Two-substrate reactions",
     "Double-reciprocal plots of initial rates against the concentration $a$ of the first substrate, at three concentrations $b$ of the second. Sequential mechanisms (@eq-bisubstrate-sequential, here with $K_{iA} = K_A = K_B$) give lines that intersect; ping-pong mechanisms (@eq-pingpong) give parallel lines.")

# ---------------- Chapter 22 (file 21): Hodgkin–Huxley action potential ---------------
ch = "22-ion-channels-transport.qmd"
an = lambda V: 0.01 * (V + 55) / (1 - np.exp(-(V + 55) / 10)); bn = lambda V: 0.125 * np.exp(-(V + 65) / 80)
am = lambda V: 0.1 * (V + 40) / (1 - np.exp(-(V + 40) / 10)); bm = lambda V: 4 * np.exp(-(V + 65) / 18)
ah = lambda V: 0.07 * np.exp(-(V + 65) / 20); bh = lambda V: 1 / (1 + np.exp(-(V + 35) / 10))
gNa, gK, gL, ENa, EK, EL = 120.0, 36.0, 0.3, 50.0, -77.0, -54.387
def rhs(t, y):
    V, m, h, n = y; I = 10.0 if 1 < t < 2 else 0.0
    return [I - gNa * m ** 3 * h * (V - ENa) - gK * n ** 4 * (V - EK) - gL * (V - EL),
            am(V) * (1 - m) - bm(V) * m, ah(V) * (1 - h) - bh(V) * h, an(V) * (1 - n) - bn(V) * n]
V0 = -65.0; y0 = [V0] + [f(V0) / (f(V0) + g(V0)) for f, g in [(am, bm), (ah, bh), (an, bn)]]
sol = solve_ivp(rhs, (0, 15), y0, max_step=0.01); t = sol.t; V, m, h, n = sol.y
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(5.2, 4.0), sharex=True)
ax1.plot(t, V, color="black"); ax1.axhline(ENa, ls=":", color=C["red"]); ax1.axhline(EK, ls=":", color=C["blue"])
ax1.text(14.8, ENa - 9, r"$E_\mathrm{Na}$", ha="right", color=C["red"], fontsize=8); ax1.text(0.2, EK + 4, r"$E_\mathrm{K}$", ha="left", color=C["blue"], fontsize=8)
ax1.set_ylabel(r"$V_m$ (mV)")
ax2.plot(t, gNa * m ** 3 * h, color=C["red"], label=r"$g_\mathrm{Na}$ ($\propto m^3h$)")
ax2.plot(t, gK * n ** 4, color=C["blue"], label=r"$g_\mathrm{K}$ ($\propto n^4$)")
ax2.set_ylabel(r"Conductance (mS cm$^{-2}$)"); ax2.set_xlabel("Time (ms)"); ax2.legend(fontsize=8)
save(fig, "ch22-hodgkin-huxley", ch, "### The Hodgkin–Huxley model",
     "Action potential of the Hodgkin–Huxley model (squid axon parameters at 6.3 °C, 1 ms stimulus of 10 µA cm$^{-2}$). Top: membrane potential, which approaches but does not reach $E_\\mathrm{Na}$ and undershoots towards $E_\\mathrm K$. Bottom: the Na$^+$ conductance rises and inactivates within about a millisecond; the K$^+$ conductance rises later and repolarizes the membrane. The overlap of the two currents sets the metabolic cost of the spike.")

# ---------------- Chapter 23 (file 22): kinesin stepping cartoon ----------------------
ch = "23-molecular-motors.qmd"
fig, ax = blank(6.6, 2.4, (0, 13), (0, 4.6))
for i in range(13):                                  # microtubule protofilament: alternating tubulin subunits
    ax.add_patch(Rectangle((i * 1.0, 0.6), 0.96, 0.6, fc="#DDE7F0" if i % 2 else "#BFD3E6", ec="white"))
ax.text(12.9, 0.25, "microtubule (8 nm per αβ-tubulin dimer)", ha="right", fontsize=8)
def head(x, col, lab):
    ax.add_patch(Ellipse((x, 1.6), 0.9, 0.7, fc=col, ec="black", lw=0.8)); ax.text(x, 1.6, lab, ha="center", va="center", fontsize=7)
head(4.0, "#F6D7B0", "ADP"); head(6.0, "#B8E0C8", "ATP")
ax.plot([4.0, 5.0, 6.0], [1.95, 3.0, 1.95], color="black", lw=1.2); ax.plot([5.0, 5.0], [3.0, 3.9], color="black", lw=1.2)
ax.add_patch(Circle((5.0, 4.1), 0.25, fc=C["grey"], ec="none")); ax.text(5.4, 4.1, "cargo", fontsize=8, va="center")
ax.add_patch(FancyArrowPatch((4.0, 2.2), (8.0, 2.2), connectionstyle="arc3,rad=-0.5", arrowstyle="-|>", mutation_scale=12, color=C["red"], lw=1.4))
ax.text(8.3, 3.5, "rear head swings forward: 16 nm\n(centre of mass moves $d$ = 8 nm per ATP)", ha="left", fontsize=8, color=C["red"])
ax.annotate("", (8.0, 1.05), (6.0, 1.05), arrowprops=dict(arrowstyle="<->", lw=0.8)); ax.text(7.0, 1.3, "8 nm", ha="center", fontsize=8)
ax.annotate("", (11.5, 1.6), (9.6, 1.6), arrowprops=dict(arrowstyle="<-", lw=1.4)); ax.text(10.55, 1.85, "load $f$", ha="center", fontsize=8)
save(fig, "ch23-kinesin-cartoon", ch, "## A minimal chemomechanical cycle",
     "Schematic of kinesin walking hand over hand along a microtubule protofilament (not to scale). The ATP-bound head is attached; the rear head, after releasing phosphate, detaches and swings 16 nm forward, so the cargo advances $d = 8$ nm per ATP hydrolysed. An opposing load $f$ does work $fd$ against each step, which enters the cycle affinity @eq-motor-ldb.")

write_registry()
