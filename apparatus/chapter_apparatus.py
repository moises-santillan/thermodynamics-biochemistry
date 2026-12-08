"""Learning objectives and annotated further reading for every chapter.

Running this script (re)inserts, in each chapter:
  - a "Learning objectives" callout right after the chapter title;
  - a "## Further reading" section right before "## Exercises".
It is idempotent: previously inserted blocks are removed first.
Edit the dictionaries below and re-run to change the text.
"""
import re
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from latexfix import fix

CH = Path(__file__).resolve().parents[1] / "chapters"

OBJ = {
"01-concepts-and-laws": [
 "define system, surroundings, state variables and equilibrium, and classify walls and contacts;",
 "state the zeroth, first, second and third laws and apply them to simple processes;",
 "distinguish heat and work as process quantities from energy and entropy as state functions;",
 "convert between molar and molecular quantities using $R = N_\\mathrm A k_\\mathrm B$;",
 "compute entropy changes for heating, expansion and mixing."],
"02-formal-structure": [
 "write the fundamental equation and derive equations of state from it;",
 "use the extremum principles to decide which state a constrained system adopts;",
 "construct thermodynamic potentials by Legendre transformation and say which conditions each is minimized under;",
 "derive and use Maxwell relations and response functions;",
 "state the stability conditions and relate them to measurable response functions."],
"03-mixtures-solutions-phases": [
 "define partial molar quantities and use the Gibbs–Duhem relation;",
 "explain the origin of the $RT\\ln c$ term and the meaning of a standard chemical potential;",
 "use activities to describe non-ideal solutions;",
 "derive phase-equilibrium conditions and colligative properties;",
 "calculate osmotic pressure and Donnan equilibria."],
"04-classical-statistical-mechanics": [
 "connect microstates to entropy through the Boltzmann and Gibbs formulas;",
 "derive the microcanonical, canonical and grand canonical ensembles from maximum entropy;",
 "compute thermodynamic quantities from a partition function;",
 "derive the ideal-solute chemical potential and its standard part from molecular properties;",
 "relate energy and particle-number fluctuations to response functions."],
"05-quantum-statistical-mechanics": [
 "use the density matrix to define quantum ensembles and the von Neumann entropy;",
 "derive Bose–Einstein and Fermi–Dirac distributions;",
 "compute molecular partition functions and decide which degrees of freedom are frozen at room temperature;",
 "explain why quantum effects are needed to fix the classical entropy and heat capacities."],
"06-interacting-systems-solutions": [
 "write the configurational partition function and define the potential of mean force;",
 "apply mean-field lattice theory to mixing and phase separation;",
 "derive the Debye–Hückel activity coefficient and its limits;",
 "describe solvation and the hydrophobic effect thermodynamically;",
 "estimate electrostatic p$K_a$ shifts in proteins and interpret titration curves of interacting sites."],
"07-macromolecules": [
 "treat conformational states as free-energy basins and analyse two-state folding;",
 "extract $\\Delta H$, $\\Delta S$ and $\\Delta C_P$ of unfolding from thermal and calorimetric data;",
 "relate rates to barrier heights and read the chemical potential as an effective barrier;",
 "solve the Zimm–Bragg model of the helix–coil transition;",
 "use freely jointed and worm-like chain models to interpret force–extension data."],
"08-chemical-equilibrium": [
 "derive the equilibrium condition from Gibbs-energy minimization;",
 "relate equilibrium constants to standard chemical potentials and to partition functions;",
 "show that mass-action equilibrium follows from detailed balance in kinetics;",
 "use transformed (apparent) Gibbs energies at fixed pH and pMg;",
 "analyse coupled reactions and explain how ATP hydrolysis drives unfavourable steps."],
"09-binding-cooperativity": [
 "derive binding isotherms from thermodynamics, the binding polynomial and stochastic kinetics;",
 "show that independent sites imply additive binding free energies;",
 "quantify cooperativity and compute Hill coefficients;",
 "apply the MWC model of allostery;",
 "analyse isothermal titration calorimetry data, including ligand depletion and buffer ionization."],
"10-self-assembly-membranes": [
 "derive the critical micelle concentration from the thermodynamics of aggregation;",
 "explain from molecular shape why lipids form bilayers;",
 "use the Helfrich energy to describe membrane bending and vesicle formation;",
 "interpret the main lipid phase transition and domain formation;",
 "estimate passive permeabilities with the solubility–diffusion model."],
"11-electrochemistry-membranes": [
 "define the electrochemical potential and decide when electric potentials are measurable;",
 "derive the Nernst and Donnan equations;",
 "derive the Goldman–Hodgkin–Katz equation and explain resting potentials;",
 "compute the proton-motive force and the free energy available for ATP synthesis;",
 "relate redox potentials to Gibbs energies of electron transfer."],
"12-chemical-kinetics": [
 "write rate equations from mass action for arbitrary networks;",
 "derive rate constants from transition-state and landscape arguments;",
 "state detailed balance and explain why it is required at equilibrium;",
 "use the flux–force relation $J_+/J_- = e^{\\mathcal A/RT}$;",
 "prove that entropy production in reaction kinetics is non-negative."],
"13-linear-irreversible-thermodynamics": [
 "formulate local equilibrium and balance equations for mass, energy and entropy;",
 "write entropy production as a sum of fluxes times forces;",
 "use Onsager's reciprocal relations;",
 "derive the Einstein and Nernst–Planck relations;",
 "analyse coupled membrane transport with the Kedem–Katchalsky equations and energy converters."],
"14-nonequilibrium-steady-states": [
 "distinguish equilibrium from nonequilibrium steady states in open systems;",
 "compute steady states of Markov networks with the matrix-tree theorem and decompose fluxes into cycles;",
 "apply the loop law and thermodynamic constraints to metabolic networks;",
 "compute the max–min driving force of a pathway;",
 "explain why sustained oscillations, switches and proofreading require dissipation."],
"15-markov-processes": [
 "justify Markov descriptions of molecular events;",
 "solve the two-state, Poisson and pure-decay processes;",
 "use generating functions to solve linear master equations;",
 "relate dwell-time distributions to the structure of a Markov model;",
 "write the general master equation and state detailed balance for it."],
"16-chemical-master-equation": [
 "formulate the chemical master equation with propensities in molecule numbers;",
 "implement and justify the stochastic simulation algorithm;",
 "derive the deterministic limit and its domain of validity;",
 "solve the birth–death process and interpret its time scales;",
 "derive and apply the linear noise approximation."],
"17-brownian-motion": [
 "derive diffusion from random walks and from the Langevin equation;",
 "state the fluctuation–dissipation theorem and the Einstein relation;",
 "derive and use the Smoluchowski equation and its Boltzmann stationary state;",
 "compute escape rates with Kramers' theory;",
 "estimate physical limits to chemical sensing and reduce diffusion to discrete jumps."],
"18-time-scale-separation": [
 "eliminate fast variables from a master equation by the quasi-stationary approximation;",
 "derive Michaelis–Menten kinetics as a stochastic coarse-graining;",
 "average fast regulatory binding into effective rates;",
 "show that coarse-graining can only underestimate entropy production."],
"19-stochastic-thermodynamics": [
 "define heat, work and entropy along single stochastic trajectories;",
 "derive integral and detailed fluctuation theorems;",
 "use the Jarzynski and Crooks relations to extract free energies from nonequilibrium experiments;",
 "state the Landauer bound and its biological meaning;",
 "apply thermodynamic uncertainty relations to the cost of precision."],
"20-enzymes": [
 "explain catalysis as a modification of the free-energy landscape;",
 "derive Michaelis–Menten kinetics and its reversible (Haldane) form;",
 "analyse inhibition with binding polynomials;",
 "relate enzymatic flux to affinity and dissipation;",
 "interpret single-enzyme turnover statistics."],
"21-gene-expression": [
 "model transcription and translation as stochastic processes;",
 "distinguish fast and slow promoter regulation by their noise signatures;",
 "derive the negative binomial distribution of proteins produced in bursts;",
 "separate intrinsic and extrinsic noise;",
 "estimate the free-energy cost of gene expression."],
"22-ion-channels-transport": [
 "analyse single-channel records and macroscopic currents;",
 "derive Boltzmann activation curves for voltage-gated channels;",
 "reduce ligand-gated channel models and impose thermodynamic consistency;",
 "compute the dissipation of passive transport;",
 "analyse secondary active transporters and pumps as free-energy converters."],
"23-molecular-motors": [
 "explain why motors operate at low Reynolds number and how this shapes their mechanics;",
 "analyse a chemomechanical cycle: velocity, stall force and efficiency;",
 "distinguish Brownian ratchets from power strokes;",
 "relate motor fluctuations to dissipation through the uncertainty relation;",
 "describe ATP synthase as a reversible free-energy converter."],
}

FR = {
"01-concepts-and-laws": [
 ("Fermi1956", "a short, lucid classic; the clearest first account of the laws."),
 ("Callen1985", "the postulational approach used from @sec-formal onwards."),
 ("Planck1945", "the historical source of much of the classical presentation.")],
"02-formal-structure": [
 ("Callen1985", "Chapters 1–8 develop the fundamental equation, Legendre transforms and stability in exactly this spirit."),
 ("KondepudiPrigogine1998", "a modern text that leads naturally into irreversible thermodynamics.")],
"03-mixtures-solutions-phases": [
 ("DillBromberg2011", "solutions, colligative properties and osmosis with molecular intuition."),
 ("Alberty2003", "the authoritative treatment of chemical potentials in biochemical solutions.")],
"04-classical-statistical-mechanics": [
 ("Jaynes1957", "the maximum-entropy foundation of the ensembles, short and influential."),
 ("Sethna2006", "a modern, compact graduate text with excellent exercises."),
 ("Kardar2007", "rigorous and economical; good for the classical ideal gas and fluctuations.")],
"05-quantum-statistical-mechanics": [
 ("PathriaBeale2011", "a standard reference for quantum statistics."),
 ("McQuarrie2000", "molecular partition functions in the detail a chemist needs."),
 ("LandauLifshitz1980", "the classic, for the reader who wants depth.")],
"06-interacting-systems-solutions": [
 ("Hill1960", "lattice models and solution theory from a master of the subject."),
 ("Israelachvili2011", "intermolecular forces, solvation and the hydrophobic effect."),
 ("Chandler2005", "a short review of the length-scale dependence of hydrophobicity.")],
"07-macromolecules": [
 ("DillBromberg2011", "polymer elasticity, helix–coil theory and folding at an accessible level."),
 ("Fersht1999", "folding kinetics and thermodynamics from the experimental side."),
 ("Bryngelson1995", "the origin of the funnel picture of folding landscapes.")],
"08-chemical-equilibrium": [
 ("Alberty2003", "transformed Gibbs energies and biochemical standard states in full."),
 ("BeardQian2008", "biochemical thermodynamics and its use in modelling cellular systems.")],
"09-binding-cooperativity": [
 ("WymanGill1990", "the definitive treatment of binding polynomials and linkage."),
 ("Phillips2013", "binding, allostery and gene regulation in statistical-mechanical language."),
 ("MWC1965", "the original allosteric model, still worth reading.")],
"10-self-assembly-membranes": [
 ("Tanford1980", "the classic account of micelle and bilayer formation."),
 ("Israelachvili2011", "packing parameters and self-assembly."),
 ("Boal2012", "membrane elasticity and mechanics.")],
"11-electrochemistry-membranes": [
 ("Hille2001", "the standard reference on channels, permeation and membrane potentials."),
 ("NichollsFerguson2013", "chemiosmotic coupling and bioenergetics."),
 ("KeenerSneyd2009", "membrane potentials and electrodiffusion from a modelling perspective.")],
"12-chemical-kinetics": [
 ("Laidler1987", "a comprehensive text on rate theory and experimental kinetics."),
 ("Hanggi1990", "the definitive review of reaction-rate theory."),
 ("BeardQian2008", "kinetics and thermodynamics of biochemical networks together.")],
"13-linear-irreversible-thermodynamics": [
 ("deGrootMazur1984", "the standard reference; balance equations and Onsager relations in full generality."),
 ("KatchalskyCurran1965", "irreversible thermodynamics applied to membranes and biological transport."),
 ("KondepudiPrigogine1998", "an accessible introduction including minimum entropy production.")],
"14-nonequilibrium-steady-states": [
 ("Hill1977", "cycle kinetics and free-energy transduction; the foundation of this chapter."),
 ("Schnakenberg1976", "network theory of master equations and cycle decomposition."),
 ("Qian2007", "open chemical systems and the energetics of cellular signalling."),
 ("Palsson2015", "constraint-based analysis of metabolic networks.")],
"15-markov-processes": [
 ("VanKampen1992", "the classic text on master equations; clear on their physical justification."),
 ("Gardiner2009", "a handbook of methods for stochastic processes.")],
"16-chemical-master-equation": [
 ("VanKampen1992", "the system-size expansion behind the linear noise approximation."),
 ("Gillespie1977", "the original stochastic simulation algorithm, with a careful derivation."),
 ("Kurtz1972", "the rigorous link between stochastic and deterministic kinetics.")],
"17-brownian-motion": [
 ("Berg1993", "a short, physical introduction to diffusion in biology."),
 ("Risken1996", "methods for Fokker–Planck equations."),
 ("Nelson2004", "diffusion, friction and low-Reynolds-number life for biologists."),
 ("Bialek2012", "physical limits to sensing and signalling.")],
"18-time-scale-separation": [
 ("RaoArkin2003", "the quasi-steady-state approximation in stochastic kinetics."),
 ("SantillanQian2011", "entropy production under coarse-graining of multiscale stochastic systems."),
 ("CornishBowden2012", "steady-state and rapid-equilibrium enzyme kinetics in depth.")],
"19-stochastic-thermodynamics": [
 ("Seifert2012", "the standard review of the field."),
 ("PelitiPigolotti2021", "a textbook introduction at graduate level."),
 ("Sekimoto2010", "stochastic energetics from the Langevin side."),
 ("Ritort2006", "single-molecule experiments that test the theory.")],
"20-enzymes": [
 ("CornishBowden2012", "the standard text on enzyme kinetics."),
 ("Fersht1999", "catalytic mechanism and its energetics."),
 ("Hill1977", "enzyme cycles as free-energy transducers.")],
"21-gene-expression": [
 ("RajvanOudenaarden2008", "a review of stochastic gene expression and its consequences."),
 ("Paulsson2004", "a compact framework for noise propagation in gene networks."),
 ("Alon2019", "design principles of gene circuits, including feedback."),
 ("Phillips2013", "the thermodynamic model of transcriptional regulation.")],
"22-ion-channels-transport": [
 ("Hille2001", "the standard reference on ion channels."),
 ("KeenerSneyd2009", "models of channels, transporters and excitability."),
 ("Hill1977", "transporters and pumps as cycles.")],
"23-molecular-motors": [
 ("Howard2001", "mechanics and biochemistry of motor proteins."),
 ("Julicher1997", "a review of motor models, including ratchets."),
 ("KolomeiskyFisher2007", "discrete stochastic models of motors and their fluctuations.")],
}

OBJ_START, OBJ_END = "<!-- objectives:start -->", "<!-- objectives:end -->"
FR_START, FR_END = "<!-- further-reading:start -->", "<!-- further-reading:end -->"


def strip(s, a, b):
    return re.sub(re.escape(a) + r".*?" + re.escape(b) + r"\n*", "", s, flags=re.S)


def main():
    for f in sorted(CH.glob("*.qmd")):
        key = f.stem
        s = f.read_text()
        s = strip(strip(s, OBJ_START, OBJ_END), FR_START, FR_END)
        if key in OBJ:
            lines = s.split("\n")
            i = next(k for k, l in enumerate(lines) if l.startswith("# "))
            block = [OBJ_START, "", '::: {.callout-note appearance="simple"}', "## Learning objectives", "",
                     "After working through this chapter you should be able to:", ""]
            block += [f"- {o}" for o in OBJ[key]] + ["", ":::", "", OBJ_END, ""]
            lines[i + 1:i + 1] = [""] + block
            s = "\n".join(lines)
        if key in FR:
            block = [FR_START, "", "## Further reading", ""]
            block += [f"- @{k}: {txt}" for k, txt in FR[key]] + ["", FR_END, "", ""]
            j = s.index("\n## Exercises")
            s = s[:j + 1] + "\n".join(block) + s[j + 1:]
        s = re.sub(r"\n{3,}", "\n\n", s)
        f.write_text(fix(s))
        print(key, "ok")


if __name__ == "__main__":
    main()
