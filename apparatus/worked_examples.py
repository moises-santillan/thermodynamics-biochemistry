"""Worked numerical examples, one per chapter, inserted just before each chapter's Summary.

Numbers were computed with the script's companion check (see the comments); re-run this
script after editing to re-insert the blocks (idempotent).
"""
import re
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from latexfix import fix

CH = Path(__file__).resolve().parents[1] / "chapters"
START, END = "<!-- worked:start -->", "<!-- worked:end -->"

WE = {
"01-concepts-and-laws": ("Warming a litre of water to body temperature",
r"""One kilogram of water at 20 °C is placed in contact with a large reservoir at 37 °C until it reaches 37 °C. Take $c_P = 4.184$ J g$^{-1}$K$^{-1}$, constant.

- Heat absorbed: $Q = mc_P\Delta T = 1000\times4.184\times17 = 71.1$ kJ.
- Entropy change of the water, along any reversible path between the same states: $\Delta S_\mathrm{w} = mc_P\ln(T_2/T_1) = 4184\ln(310.15/293.15) = +235.9$ J K$^{-1}$.
- Entropy change of the reservoir, which gives up $Q$ at constant temperature: $\Delta S_\mathrm{res} = -71{,}128/310.15 = -229.3$ J K$^{-1}$.
- Total: $\Delta S_\mathrm{univ} = +6.5$ J K$^{-1}>0$, as the second law requires.

The entropy produced is small compared with each term because the temperature difference is small compared with $T$: to second order, $\Delta S_\mathrm{univ}\approx mc_P(\Delta T)^2/2T^2$, which gives 6.3 J K$^{-1}$ here."""),
"02-formal-structure": ("How much does pressure change the entropy of water?",
r"""Deep-sea organisms live at up to 110 MPa. How much does such a pressure change the molar entropy of water at 25 °C? The Maxwell relation $(\partial S/\partial P)_T = -(\partial V/\partial T)_P = -V\alpha$ turns this into a question about thermal expansion, which is easy to measure. With $V = 18.07$ cm$^3$ mol$^{-1}$ and $\alpha = 2.57\times10^{-4}$ K$^{-1}$, and neglecting the pressure dependence of $V\alpha$,
$$
\Delta S\approx-V\alpha\,\Delta P = -(18.07\times10^{-6})(2.57\times10^{-4})(1.0\times10^{8}) = -0.46\ \text{J K}^{-1}\text{mol}^{-1}.
$$
The corresponding $T\Delta S\approx-0.14$ kJ mol$^{-1}$ is small. Pressure affects proteins not through the entropy of bulk water but through the volume change of unfolding, $\Delta G(P)\approx\Delta G(0) + \Delta V\,\Delta P$, which follows from $(\partial G/\partial P)_T = V$."""),
"03-mixtures-solutions-phases": ("Osmotic pressure of the cytoplasm",
r"""The cytoplasm of a mammalian cell has an osmolarity of about 300 mOsm L$^{-1}$. If a red blood cell is placed in pure water, what pressure would be needed to stop water entering it? By van 't Hoff's law, at 37 °C,
$$
\Pi = cRT = (300\ \text{mol m}^{-3})(8.314)(310.15) = 7.7\times10^5\ \text{Pa}\approx7.6\ \text{atm}.
$$
A lipid bilayer ruptures at an area expansion of a few per cent, far below the swelling this pressure would cause (@sec-membranes), so the cell lyses. This is why intravenous fluids are isotonic (0.9 % NaCl, about 308 mOsm L$^{-1}$), and why walled cells (plants and bacteria) can live in fresh water: the wall sustains turgor pressures of several atmospheres."""),
"04-classical-statistical-mechanics": ("The free-energy cost of concentrating a metabolite",
r"""Cells often hold metabolites at concentrations far above those outside. What is the minimum free energy needed to move one mole of an ideal solute from 1 µM to 1 mM at 37 °C? From the ideal-solute chemical potential derived in this chapter, $\mu = \mu^\circ + RT\ln(c/c^\circ)$, the standard part cancels and
$$
\Delta\mu = RT\ln\frac{1\ \text{mM}}{1\ \mu\text{M}} = (8.314)(310.15)\ln1000 = 17.8\ \text{kJ mol}^{-1}.
$$
This is purely entropic: it is the reduction in translational freedom, $k_\mathrm B\ln1000$ per molecule, multiplied by $T$. It amounts to roughly a third of the free energy of ATP hydrolysis in vivo, which is why one ATP can drive accumulation of a solute by about $10^{8}$-fold only if the transport mechanism uses it efficiently."""),
"05-quantum-statistical-mechanics": ("Which vibrations are frozen at body temperature?",
r"""A vibrational mode of wavenumber $\tilde\nu$ has characteristic temperature $\Theta = hc\tilde\nu/k_\mathrm B = (1.4388\ \text{cm K})\,\tilde\nu$.

- **Carbonyl stretch**, $\tilde\nu = 1700$ cm$^{-1}$: $\Theta = 2446$ K. At 310 K the fraction of molecules in the first excited level is $e^{-\Theta/T} = 3.8\times10^{-4}$. The mode is frozen: it contributes zero-point energy but almost nothing to the heat capacity or entropy.
- **Backbone torsion**, $\tilde\nu = 100$ cm$^{-1}$: $\Theta = 144$ K, and $q_\mathrm{vib} = 1/(1-e^{-\Theta/T}) = 2.69$ (measuring energies from the ground level). The mode is active and nearly classical.

This is why the large heat capacity change of protein unfolding comes from soft, low-frequency motions and from the solvent, not from bond stretching."""),
"06-interacting-systems-solutions": ("Electrostatic screening in physiological saline",
r"""At an ionic strength of 0.15 M (25 °C), the Debye length is
$$
\kappa^{-1} = \frac{0.304\ \text{nm}}{\sqrt{I/\text{M}}} = \frac{0.304}{\sqrt{0.15}} = 0.78\ \text{nm}.
$$
Electrostatic interactions between charged groups are therefore screened beyond a few ångströms. That is shorter than the diameter of a small protein, so only charges in direct or near contact interact strongly.

For a monovalent ion, the Debye–Hückel limiting law gives $\log_{10}\gamma = -0.509\sqrt{0.15}$, i.e. $\gamma = 0.64$. The extended law, $\log_{10}\gamma = -0.509\sqrt I/(1+\sqrt I)$, gives $\gamma = 0.72$, close to the measured mean activity coefficient of NaCl (about 0.75). Using concentrations instead of activities in an equilibrium constant that involves two monovalent ions therefore introduces an error of roughly a factor $\gamma^2\approx0.5$."""),
"07-macromolecules": ("A protein stability curve",
r"""A protein has $T_m = 60$ °C (333.15 K), $\Delta H_m = 400$ kJ mol$^{-1}$ and $\Delta C_P = 8$ kJ mol$^{-1}$K$^{-1}$. Using the Gibbs–Helmholtz stability curve,
$$
\Delta G_\mathrm{unf}(T) = \Delta H_m\left(1 - \frac{T}{T_m}\right) + \Delta C_P\left(T - T_m - T\ln\frac{T}{T_m}\right),
$$
at 25 °C the first term gives 42.0 kJ mol$^{-1}$ and the heat-capacity term $-15.2$ kJ mol$^{-1}$, so $\Delta G_\mathrm{unf} = 26.8$ kJ mol$^{-1}$. The fraction unfolded is $1/(1+e^{\Delta G/RT}) = 2.0\times10^{-5}$.

Solving numerically, the curve has its maximum, 28.6 kJ mol$^{-1}$, at 13.6 °C, and crosses zero again at $-30$ °C (cold denaturation). Note how much the $\Delta C_P$ term matters: without it the stability at 25 °C would be overestimated by more than half."""),
"08-chemical-equilibrium": ("The free energy of ATP hydrolysis in muscle",
r"""In resting skeletal muscle, typical concentrations are [ATP] = 8 mM, [ADP] = 10 µM (free) and [P$_\mathrm i$] = 4 mM. With $\Delta_\mathrm rG'^\circ = -30.5$ kJ mol$^{-1}$ (the value most often quoted for pH 7 and physiological Mg$^{2+}$; the $-32$ kJ mol$^{-1}$ given above refers to slightly different conditions) and $T = 310$ K,
$$
\Delta_\mathrm rG' = -30.5 + RT\ln\frac{(10^{-5})(4\times10^{-3})}{8\times10^{-3}} = -30.5 + 2.579\ln(5\times10^{-6}) = -30.5 - 31.5 = -62\ \text{kJ mol}^{-1}.
$$
The in vivo driving force is twice the standard value, entirely because the cell keeps ADP extremely low. The creatine kinase system buffers [ADP] during exercise. When it is exhausted, $\Delta_\mathrm rG'$ rises towards $-50$ kJ mol$^{-1}$, which is close to the minimum some ATPases (for example the Ca$^{2+}$ pump) need to work against their gradients."""),
"09-binding-cooperativity": ("Ligand depletion",
r"""A receptor at 50 nM is mixed with 50 nM of a ligand with $K_d = 10$ nM. The naive estimate of occupancy uses the *total* ligand concentration: $\theta = 50/(10+50) = 0.83$. But the receptor binds a large share of the ligand, so the free concentration is much lower than the total. The exact bound concentration solves $x^2 - (R_t + L_t + K_d)x + R_tL_t = 0$:
$$
x = \frac{110 - \sqrt{110^2 - 4\times50\times50}}{2} = \frac{110 - 45.8}{2} = 32.1\ \text{nM},
$$
so $\theta = 0.64$ and the free ligand is only 17.9 nM. A $K_d$ fitted with the naive formula would be wrong by a factor of about three. The rule of thumb: the simple hyperbola is safe only if the receptor concentration is well below $K_d$, which is the regime of low $c$ in ITC (@fig-ch09-itc)."""),
"10-self-assembly-membranes": ("What the CMC of SDS tells us",
r"""Sodium dodecyl sulfate has a CMC of about 8 mM at 25 °C. In mole-fraction units, $X_\mathrm{cmc} = 8\times10^{-3}/55.5 = 1.4\times10^{-4}$. For large micelles, $\mu_M^\circ - \mu_1^\circ\approx RT\ln X_\mathrm{cmc}$, so the standard free energy of transferring one surfactant molecule from water into a micelle is
$$
\Delta\mu^\circ\approx(8.314)(298.15)\ln(1.4\times10^{-4}) = -22\ \text{kJ mol}^{-1}.
$$
This is less than the transfer free energy of a dodecane chain into bulk hydrocarbon, about $-36$ kJ mol$^{-1}$ (roughly 3 kJ mol$^{-1}$ per CH$_2$ group). The difference is paid by the electrostatic repulsion between the sulfate head groups crowded at the micelle surface, and by the residual contact of the chains with water. Added salt screens the repulsion and lowers the CMC, as observed."""),
"11-electrochemistry-membranes": ("The resting potential of a neuron",
r"""Typical mammalian concentrations (inside/outside, mM) are K$^+$ 140/5, Na$^+$ 15/145 and Cl$^-$ 10/110. At 37 °C, $RT/F = 26.7$ mV, and the Nernst potentials are $E_\mathrm K = -89$ mV, $E_\mathrm{Na} = +61$ mV and $E_\mathrm{Cl} = -64$ mV. With relative permeabilities $P_\mathrm K:P_\mathrm{Na}:P_\mathrm{Cl} = 1:0.05:0.45$, the GHK voltage equation gives
$$
V_m = 26.7\ \text{mV}\times\ln\frac{5 + 0.05\times145 + 0.45\times10}{140 + 0.05\times15 + 0.45\times110} = -65\ \text{mV}.
$$
The membrane sits close to, but 24 mV above, $E_\mathrm K$, because of the small Na$^+$ leak. That leak, and the K$^+$ current it drives, flow continuously at rest, so the Na$^+$/K$^+$-ATPase must run continuously to keep the gradients: the resting potential is a nonequilibrium steady state (@sec-ness)."""),
"12-chemical-kinetics": ("How long does a tight complex last?",
r"""A protein–ligand complex has $K_d = 1$ nM and forms with a typical, near-diffusion-limited association constant $k_+ = 10^8$ M$^{-1}$s$^{-1}$. Detailed balance fixes the dissociation rate:
$$
k_- = K_dk_+ = 10^{-9}\times10^{8} = 0.1\ \text{s}^{-1},
$$
so the complex lasts 10 s on average. At 1 µM ligand, binding has pseudo-first-order rate $k_+c = 100$ s$^{-1}$, and the approach to equilibrium has rate $k_+c + k_- = 100.1$ s$^{-1}$ (about 10 ms). At 1 nM ligand, it takes $1/(0.1+0.1) = 5$ s.

Two practical lessons follow. Affinity is usually controlled by the off-rate, since on-rates vary much less. And equilibration of high-affinity binders at low concentrations is slow, which must be allowed for in binding assays."""),
"13-linear-irreversible-thermodynamics": ("Sizing a protein from its diffusion coefficient",
r"""Fluorescence correlation spectroscopy gives $D = 87$ µm$^2$ s$^{-1}$ for GFP in buffer at 25 °C. Inverting the Stokes–Einstein relation (a consequence of the Einstein relation $D = k_\mathrm BT/\zeta$ with Stokes friction),
$$
r_h = \frac{k_\mathrm BT}{6\pi\eta D} = \frac{4.12\times10^{-21}}{6\pi(0.89\times10^{-3})(8.7\times10^{-11})} = 2.8\ \text{nm},
$$
which matches the GFP barrel (about 2.4 nm across and 4.2 nm long) with its hydration shell. In the cytoplasm of *E. coli* the measured $D$ is about ten times smaller. That is not because the viscosity of water is different, but because of crowding and transient binding: the effective $\zeta$ includes interactions that the Einstein relation lumps into one friction coefficient."""),
"14-nonequilibrium-steady-states": ("Where is the free energy dissipated?",
r"""Take the pathway $S\rightleftharpoons M\rightleftharpoons W$ with $k_1 = 10$, $k_{-1} = 1$, $k_2 = 1$ and $k_{-2} = 0.1$ (s$^{-1}$), and clamp $c_S = c_W = 1$ (in units of $c^\circ$).

- Intermediate: $\bar c_M = (k_1c_S + k_{-2}c_W)/(k_{-1}+k_2) = 10.1/2 = 5.05$.
- Flux: $J = k_1c_S - k_{-1}\bar c_M = 4.95$ s$^{-1}$.
- Step affinities: $\mathcal A_1/RT = \ln(k_1c_S/k_{-1}\bar c_M) = 0.68$ and $\mathcal A_2/RT = \ln(k_2\bar c_M/k_{-2}c_W) = 3.92$. Their sum, 4.61, equals $\ln(k_1k_2c_S/k_{-1}k_{-2}c_W) = \ln100$, as it must.

So 85 % of the free energy is dissipated in the second step, the slower one, and $\mu_M$ sits close to $\mu_S$. Speeding up step 2 tenfold would increase $J$, while speeding up step 1 would barely change it: the slow, far-from-equilibrium step controls the flux (compare the metabolic control analysis of @sec-enzymes)."""),
"15-markov-processes": ("No transcript in a cell cycle",
r"""A weak promoter initiates transcription as a Poisson process at 0.1 min$^{-1}$. What fraction of cells make no transcript of this gene during a 20-minute cell cycle? The expected number of events is $\lambda t = 2$, and
$$
P(0) = e^{-2} = 0.135 .
$$
About one cell in seven never expresses the gene in a given generation, even though all cells are genetically identical and the "average" cell makes two transcripts. Conversely, $P(n\ge5) = 1-\sum_{n=0}^{4}e^{-2}2^n/n! = 0.053$. A population of genetically identical cells therefore spans a wide range of expression, purely because initiation events are rare."""),
"16-chemical-master-equation": ("Concentrations and copy numbers in a bacterium",
r"""An *E. coli* cell has a volume of about 1 fL, so $\Omega = N_\mathrm AV = 6.0\times10^{8}$ L mol$^{-1}$. A concentration of 1 nM therefore corresponds to $10^{-9}\times6.0\times10^{8} = 0.6$ molecules per cell. A transcription factor at "1 nM" is present as zero, one or two copies, and a statement about its concentration only makes sense as an average over cells or over time.

Suppose a protein is made at $\lambda = 2$ min$^{-1}$ and diluted by growth at $\gamma = 0.02$ min$^{-1}$ (a doubling time of about 35 min). The birth–death result gives a Poisson distribution with mean $\lambda/\gamma = 100$ copies (about 170 nM) and a coefficient of variation of $1/\sqrt{100} = 10\,\%$. This is a lower bound on the noise: bursty translation (@sec-gene) usually makes it considerably larger."""),
"17-brownian-motion": ("Diffusion across a bacterium",
r"""GFP diffuses in the *E. coli* cytoplasm with $D\approx7$ µm$^2$ s$^{-1}$. How long does it take to cross the cell?

- Along the 2 µm long axis: $\langle x^2\rangle = 2Dt$ gives $t = L^2/2D = 4/14 = 0.29$ s.
- Across the 1 µm short axis: $t = 0.07$ s.

A small metabolite with $D\approx300$ µm$^2$ s$^{-1}$ crosses the long axis in about 7 ms. Diffusion is therefore fast enough to keep a bacterium well mixed for processes on the scale of seconds. In a 20 µm eukaryotic cell, it takes a protein of this size about 30 s to cross, and along a 1 m motor-neuron axon, about $7\times10^{10}$ s, or two thousand years. This is why long-range transport in large cells is done by motors (@sec-motors)."""),
"18-time-scale-separation": ("When does the quasi-steady-state approximation fail?",
r"""The deterministic QSSA requires $e_T\ll c_S + K_M$.

- **Metabolic enzyme:** $e_T = 1$ µM, $K_M = 10$ µM and $c_S = 5$ µM give $e_T/(c_S+K_M) = 0.07$. The approximation is excellent.
- **Signalling kinase acting on a scaffold-bound substrate:** $e_T = 1$ µM, $K_M = 0.2$ µM and $c_S = 0.5$ µM give $e_T/(c_S+K_M) = 1.4$. The enzyme sequesters a large fraction of its substrate, and the Michaelis–Menten rate law overestimates the free substrate. Here one must keep the complex explicitly or use the total QSSA, in which the slow variable is total substrate (free plus bound) rather than free substrate.

The same check applies to transcription factors and promoters, with one difference: a promoter is present in one copy, so the relevant comparison is between time scales, not concentrations (@sec-gene)."""),
"19-stochastic-thermodynamics": ("Information and ATP",
r"""Landauer's bound says that erasing one bit costs at least $k_\mathrm BT\ln2 = 2.97\times10^{-21}$ J at 37 °C. One ATP hydrolysed in vivo releases about 50 kJ mol$^{-1}$, or $8.3\times10^{-20}$ J per molecule. One ATP could therefore pay for erasing at most about 28 bits.

Real biochemical information processing is far less efficient. A sensory receptor that resets its methylation state, or a kinase that phosphorylates and is later dephosphorylated, typically uses at least one ATP per elementary event and stores well under a bit. The gap of more than an order of magnitude is not a failure: Landauer's bound applies only to infinitely slow operation, and the thermodynamic uncertainty relation (@eq-tur) shows that fast, precise operation requires dissipating many $k_\mathrm BT$ per event."""),
"20-enzymes": ("Flux control in a two-enzyme pathway",
r"""In the two-step pathway $S\xrightarrow{1}X\xrightarrow{2}P$, suppose enzyme 1 operates close to equilibrium with $\mathcal A_1 = 0.1RT$, and its rate law is otherwise linear in the metabolites, so that its elasticity towards $X$ is $\varepsilon^1_x = -1/(e^{0.1}-1) = -9.5$. Enzyme 2 is far from equilibrium and first order in $X$: $\varepsilon^2_x = 1$. By the summation and connectivity theorems,
$$
C^J_1 = \frac{1}{1+9.5} = 0.095,\qquad C^J_2 = \frac{9.5}{1+9.5} = 0.905 .
$$
Doubling enzyme 1 would raise the flux by only about 7 % ($2^{0.095} = 1.07$), while doubling enzyme 2 would nearly double it. A drug or a mutation that halves the activity of a near-equilibrium enzyme can therefore have almost no effect on the pathway, a common observation in metabolic engineering."""),
"21-gene-expression": ("Reading burst parameters from a protein distribution",
r"""Single-cell fluorescence of a constitutively expressed protein gives a mean of 500 molecules and a variance of $1.3\times10^4$. The Fano factor is $1.3\times10^4/500 = 26$. Interpreting the distribution as negative binomial (@eq-negative-binomial),
$$
b = \mathrm{Fano} - 1 = 25\ \text{proteins per burst},\qquad a = \frac{\langle n\rangle}{b} = 20\ \text{bursts per protein lifetime}.
$$
If the protein is stable and diluted by growth with a 30-minute doubling time ($\gamma_P = \ln2/30$ min$^{-1}$, lifetime 43 min), mRNAs are made at $a\gamma_P\approx0.46$ min$^{-1}$, about one every two minutes. If the mRNA lifetime is 2 min, each mRNA is translated $b\gamma_M = 25\times0.5 = 12.5$ times per minute.

These numbers assume that all the noise is intrinsic. Extrinsic noise (@sec-gene) inflates the Fano factor, so in practice the dual-reporter method is needed to separate the two."""),
"22-ion-channels-transport": ("Ions through one open channel",
r"""A K$^+$ channel with single-channel conductance 20 pS is open in a neuron at $V_m = -70$ mV, with $E_\mathrm K = -90$ mV. The single-channel current is
$$
i = g(V_m - E_\mathrm K) = (20\times10^{-12})(20\times10^{-3}) = 0.40\ \text{pA},
$$
an outward flow of $0.40\times10^{-12}/1.60\times10^{-19} = 2.5\times10^{6}$ ions per second. A typical opening of 2 ms therefore passes about 5000 ions.

Each ion carries free energy $F(V_m - E_\mathrm K) = 1.9$ kJ mol$^{-1}$ down its electrochemical gradient. One ATP used by the Na$^+$/K$^+$-ATPase (50 kJ mol$^{-1}$) moves 2 K$^+$ in and 3 Na$^+$ out, about 25 times the free energy a single K$^+$ ion releases here. The pump is thermodynamically comfortable at rest, but must work harder after intense activity, when the gradients have partly run down."""),
"23-molecular-motors": ("The torque of F$_1$-ATPase",
r"""F$_1$-ATPase rotates its central shaft in 120° steps, one per ATP hydrolysed. Under conditions where $\Delta\mu_\mathrm{ATP}\approx90$ pN nm per molecule (about 54 kJ mol$^{-1}$), perfect conversion of chemical free energy into rotation would give a stall torque
$$
\tau_\mathrm{stall} = \frac{\Delta\mu}{2\pi/3} = \frac{90}{2.09} = 43\ \text{pN nm}.
$$
Single-molecule measurements with attached actin filaments or beads give torques of about 40 pN nm, so F$_1$ converts the free energy of ATP into mechanical work with nearly 100 % efficiency at stall. For comparison, kinesin stalls at about half of its maximal possible force (Exercise 3). This difference reflects the tight coupling of the rotary mechanism, and is the reason ATP synthase can run backwards and make ATP when driven by the proton flow through F$_o$."""),
}


def main():
    for f in sorted(CH.glob("*.qmd")):
        key = f.stem
        s = f.read_text()
        s = re.sub(re.escape(START) + r".*?" + re.escape(END) + r"\n*", "", s, flags=re.S)
        if key in WE:
            title, body = WE[key]
            block = f"{START}\n\n::: {{.callout-tip}}\n## Worked example: {title}\n\n{body}\n\n:::\n\n{END}\n\n"
            i = s.index("\n## Summary")
            s = s[:i + 1] + block + s[i + 1:]
        f.write_text(fix(s))
        print(key, "ok")


if __name__ == "__main__":
    main()
