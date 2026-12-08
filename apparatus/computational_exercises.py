"""Computational exercises appended to each chapter's exercise list.

The exercises are language-agnostic (Python, Julia, MATLAB, R...): the book itself contains no code.
Reference solutions for the exercises marked [S] are in computational/solutions.py.
Running this script (re)inserts a "### Computational exercises" block at the end of each chapter;
it is idempotent.
"""
import re
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from latexfix import fix

CH = Path(__file__).resolve().parents[1] / "chapters"
START, END = "<!-- computational:start -->", "<!-- computational:end -->"

EX = {
"01-concepts-and-laws": [
 "Integrate the Carnot cycle of an ideal gas numerically for $T_1 = 400$ K, $T_2 = 300$ K and $\\gamma = 5/3$, computing $Q$ and $W$ on each branch. Check that $\\oint\\delta Q/T = 0$ to numerical precision, and repeat for an irreversible cycle in which the isothermal expansion is replaced by a free expansion to the same volume.",
 "Compute the entropy of mixing of $n$ species with random mole fractions and verify numerically that it never exceeds $R\\ln n$."],
"02-formal-structure": [
 "Perform the Legendre transform of $U(S,V,N)$ for the ideal gas numerically on a grid (maximize $TS - U$ over $S$ at fixed $T$) and compare with the analytic $F(T,V,N)$.",
 "For the van der Waals equation, compute isotherms below $T_c$, locate the spinodal, and construct the coexistence pressure with the Maxwell equal-area rule. Plot the resulting phase diagram."],
"03-mixtures-solutions-phases": [
 "[S] For the regular solution, compute the binodal and spinodal curves for $2<\\chi<4$ by solving the common-tangent conditions, and reproduce @fig-ch03-phase-diagram.",
 "Solve the Donnan equilibrium for a cell containing impermeant anions as a function of external salt (10–300 mM) and plot the Donnan potential and the excess osmotic pressure."],
"04-classical-statistical-mechanics": [
 "[S] Draw $N$ velocities from the Maxwell–Boltzmann distribution, compute the kinetic energy of each sample of $N$ molecules, and verify that its relative standard deviation is $\\sqrt{2/3N}$ for $N = 10$ to $10^5$.",
 "Find the maximum-entropy distribution over 10 energy levels subject to a fixed mean energy by numerical constrained optimization, and verify that it is the Boltzmann distribution with the $\\beta$ fixed by the constraint."],
"05-quantum-statistical-mechanics": [
 "Compute the rotational partition function of CO and of H$_2$ by direct summation over $J$ at 50–1000 K and compare with the high-temperature approximation $T/\\sigma\\Theta_\\mathrm{rot}$.",
 "Evaluate the Debye heat capacity integral numerically and compare with the Einstein model and with $T^3$ behaviour at low temperature."],
"06-interacting-systems-solutions": [
 "Compute the second virial coefficient of a Lennard-Jones fluid by numerical quadrature and find the Boyle temperature.",
 "[S] Compute the titration curve of two interacting acidic sites with intrinsic p$K_a$ 4.5 and 5.0 and interaction energies 0–6 kJ mol$^{-1}$; plot the apparent Hill coefficient of the titration as a function of the interaction."],
"07-macromolecules": [
 "[S] Compute the Zimm–Bragg helicity of chains of $L = 10$, 50 and 500 residues by multiplying transfer matrices, and compare with the infinite-chain result.",
 "Fit a two-state model with $\\Delta C_P$ to a synthetic DSC trace (generate it with noise from known parameters) by nonlinear least squares and report the uncertainties of $T_m$, $\\Delta H_m$ and $\\Delta C_P$."],
"08-chemical-equilibrium": [
 "Find the equilibrium of a network of three coupled reactions by minimizing $G$ numerically subject to element conservation, and check that the result satisfies mass action for each reaction.",
 "Compute $\\Delta_\\mathrm rG'^\\circ$ of ATP hydrolysis as a function of pH and pMg from the species' standard Gibbs energies and dissociation constants (values from @Alberty2003)."],
"09-binding-cooperativity": [
 "[S] Generate synthetic ITC data for $c = 1$, 10, 100 and 1000 with 1 % noise and fit them for $K$, $\\Delta H$ and $n$. Show how the uncertainty of $K$ depends on $c$.",
 "Fit the MWC model and the Hill equation to the same synthetic hemoglobin-like saturation curve and compare the fitted parameters and residuals."],
"10-self-assembly-membranes": [
 "Solve the multiple-equilibrium aggregation model with a micelle size distribution $\\mu_N^\\circ$ that has a minimum at $N = 60$, and compute the size distribution above the CMC.",
 "Compute the heat capacity of the lipid main transition in a one-dimensional Ising-like model by transfer matrices and show how the cooperative unit controls the peak width."],
"11-electrochemistry-membranes": [
 "Solve the GHK equation for the membrane potential of a cell with K$^+$, Na$^+$ and Cl$^-$ as $P_\\mathrm{Na}/P_\\mathrm K$ varies, and find where $V_m$ crosses $-40$ mV.",
 "Compute the minimum proton-motive force needed for ATP synthesis as a function of the ATP/ADP ratio for $n = 2.7$, 3.7 and 4.3 protons per ATP."],
"12-chemical-kinetics": [
 "[S] Integrate the mass-action equations of a reversible network (for example $A+B\\rightleftharpoons C$, $C\\rightleftharpoons D$) from several initial conditions and verify numerically that $G(t)$ decreases monotonically and that the entropy production is non-negative.",
 "Fit Eyring parameters $\\Delta H^\\ddagger$ and $\\Delta S^\\ddagger$ to synthetic rate constants at five temperatures and discuss the correlation between the two estimates."],
"13-linear-irreversible-thermodynamics": [
 "Solve the time-dependent diffusion equation across a membrane separating two finite compartments and compare the relaxation with the two-compartment exponential.",
 "Solve the Nernst–Planck equation numerically across a membrane with a constant field and verify the GHK flux equation."],
"14-nonequilibrium-steady-states": [
 "[S] Compute the steady state of a random 6-state Markov network both by solving $\\mathsf W\\mathbf P = 0$ and by the matrix-tree theorem, and decompose the entropy production into cycle contributions.",
 "Solve the max–min driving force problem for a linear pathway of five reactions by linear programming, with concentration bounds 1 µM–10 mM, and identify the bottleneck reactions.",
 "Integrate Sel'kov's model and map the region of the parameter plane where sustained oscillations occur. Compare with the Hopf condition."],
"15-markov-processes": [
 "[S] Simulate the two-state process with the Gillespie algorithm, build the dwell-time histograms, and recover $\\alpha$ and $\\beta$ by maximum likelihood. How long must the record be to estimate each rate to 5 %?",
 "Simulate a three-state chain $C_1\\rightleftharpoons C_2\\rightleftharpoons O$ and show that the closed-time distribution is a sum of two exponentials. Fit it with one and with two exponentials and compare."],
"16-chemical-master-equation": [
 "[S] Implement the Gillespie algorithm for a general reaction network given its stoichiometry matrix and propensity functions. Use it to compute the stationary distribution of dimerization $2A\\rightleftharpoons D$ and compare with a direct numerical solution of the truncated CME.",
 "For the birth–death process, compare the LNA variance and the exact variance with simulations for a nonlinear degradation $A+A\\to\\varnothing$ at mean copy numbers 5, 50 and 500."],
"17-brownian-motion": [
 "[S] Integrate the overdamped Langevin equation in a double-well potential (Euler–Maruyama) and measure the mean escape time for barriers of 3–8 $k_\\mathrm BT$. Compare with Kramers' formula.",
 "Simulate a receptor binding and unbinding a ligand and estimate the concentration from the time-averaged occupancy. Verify that the relative error scales as $T^{-1/2}$."],
"18-time-scale-separation": [
 "[S] Simulate the full enzyme model ($E$, $ES$, $P$) and the reduced birth–death model for $P$ over a range of $k_\\mathrm{cat}$ and $\\gamma$, and quantify the error of the reduced model in the mean and the Fano factor.",
 "For a four-state model with one fast pair of states, compute the entropy production of the full and of the coarse-grained process and verify the inequality of @sec-timescales as the time-scale ratio varies."],
"19-stochastic-thermodynamics": [
 "[S] Simulate a Brownian particle in a harmonic trap dragged at constant speed, compute the work distribution for forward and reverse protocols, and verify the Crooks relation and the Jarzynski equality. How many trajectories are needed for a 0.5 $k_\\mathrm BT$ estimate of $\\Delta F$?",
 "Simulate a driven three-state cycle and verify the thermodynamic uncertainty relation for the cycle current at several affinities."],
"20-enzymes": [
 "Fit the reversible Michaelis–Menten equation to synthetic initial-rate data with product present, and check whether the fitted parameters satisfy the Haldane relation.",
 "[S] Simulate single-enzyme turnovers for the Michaelis–Menten scheme, compute the randomness parameter $r = \\operatorname{Var}(\\tau)/\\langle\\tau\\rangle^2$, and show how it depends on substrate concentration."],
"21-gene-expression": [
 "[S] Simulate the telegraph model with translation and compare the protein distribution with the negative binomial for slow, intermediate and fast promoter switching.",
 "Simulate negative autoregulation with Hill-type repression and compare the noise with an unregulated gene of the same mean."],
"22-ion-channels-transport": [
 "Simulate a patch containing 20 channels gated by the four-state ligand model, compute the mean current and its variance, and estimate $N$ and $i$ by noise analysis.",
 "Integrate the Hodgkin–Huxley equations and compute the free energy dissipated by Na$^+$ and K$^+$ currents during one action potential."],
"23-molecular-motors": [
 "[S] Simulate the minimal two-state motor under load, measure velocity and diffusion coefficient, and compare the TUR bound with the observed precision as the load approaches stall.",
 "Simulate a flashing ratchet with a sawtooth potential and find the switching rate that maximizes the drift velocity."],
}


def main():
    for f in sorted(CH.glob("*.qmd")):
        key = f.stem
        s = f.read_text()
        s = re.sub(re.escape(START) + r".*?" + re.escape(END) + r"\n*", "", s, flags=re.S).rstrip("\n") + "\n"
        if key in EX:
            items = "\n".join(f"{i}. {t}" for i, t in enumerate(EX[key], 1))
            s += (f"\n{START}\n\n### Computational exercises\n\n"
                  "These exercises can be done in any language. Those marked [S] have reference solutions in "
                  "`computational/solutions.py` in the book's repository.\n\n"
                  f"{items}\n\n{END}\n")
        f.write_text(fix(s))
        print(key, "ok")


if __name__ == "__main__":
    main()
