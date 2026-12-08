"""Reference solutions to the computational exercises marked [S] in the book.

Each function solves one exercise, prints its main result and returns the data.
Run all of them with

    python solutions.py            # quick versions (seconds)
    python solutions.py --full     # larger samples, closer to the exercise statements

or a single one with  python solutions.py ch17_kramers.
Requires numpy and scipy (matplotlib optional, for plots you may add).
The solutions favour clarity over speed.
"""
import sys
import numpy as np
from scipy.optimize import brentq, curve_fit
from scipy.stats import nbinom

FULL = "--full" in sys.argv
rng = np.random.default_rng(2026)
R = 8.314462618e-3  # kJ mol^-1 K^-1


# ----------------------------------------------------------------------------- utilities
def gillespie(x0, stoich, propensities, t_max, rng=rng, max_events=10_000_000):
    """Exact stochastic simulation (direct method).

    x0: initial state (array of copy numbers); stoich: (n_reactions, n_species) array;
    propensities: function x -> array of propensities. Returns event times and states.
    """
    x = np.array(x0, dtype=float); t = 0.0
    T, X = [t], [x.copy()]
    for _ in range(max_events):
        a = propensities(x); a0 = a.sum()
        if a0 <= 0:
            break
        t += rng.exponential(1 / a0)
        if t > t_max:
            break
        k = np.searchsorted(np.cumsum(a), rng.random() * a0)
        x += stoich[k]; T.append(t); X.append(x.copy())
    return np.array(T), np.array(X)


def time_weighted_hist(T, X, t_end, n_max):
    """Stationary distribution from a trajectory, weighting each state by its dwell time."""
    dt = np.diff(np.r_[T, t_end]); h = np.bincount(X.astype(int), weights=dt, minlength=n_max + 1)[:n_max + 1]
    return h / h.sum()


# --- Chapter 3
def ch03_regular_solution():
    """Binodal and spinodal of the regular solution, chi in (2, 4)."""
    chis = np.linspace(2.01, 4, 50)
    binodal = [brentq(lambda x: np.log(x / (1 - x)) + c * (1 - 2 * x), 1e-12, 0.5 - 1e-9) for c in chis]
    spinodal = 0.5 * (1 - np.sqrt(1 - 2 / chis))
    print(f"ch03: at chi = 2.5 binodal x = {binodal[np.argmin(abs(chis-2.5))]:.3f}, spinodal x = {spinodal[np.argmin(abs(chis-2.5))]:.3f}")
    return chis, np.array(binodal), spinodal


# --- Chapter 4
def ch04_energy_fluctuations():
    """Relative fluctuation of the kinetic energy of N Maxwell-Boltzmann molecules."""
    out = []
    for N in [10, 100, 1000] + ([10_000, 100_000] if FULL else []):
        samples = 2000 if N <= 1000 else 200
        v = rng.normal(size=(samples, N, 3))        # units m = kT = 1
        E = 0.5 * (v ** 2).sum(axis=(1, 2))
        out.append((N, E.std() / E.mean(), np.sqrt(2 / (3 * N))))
    for N, sim, th in out:
        print(f"ch04: N = {N:6d}  simulated {sim:.4f}  theory {th:.4f}")
    return out


# --- Chapter 6
def ch06_titration(pKa1=4.5, pKa2=5.0, W_list=(0, 2, 4, 6), T=298.15):
    """Two interacting acidic sites: titration curve and apparent Hill coefficient."""
    pH = np.linspace(1, 9, 2001); res = []
    for W in W_list:
        w = np.exp(-W / (R * T))                     # repulsion between the two charged (deprotonated) sites
        x1, x2 = 10 ** (pH - pKa1), 10 ** (pH - pKa2)
        P = 1 + x1 + x2 + w * x1 * x2
        theta = (x1 + x2 + 2 * w * x1 * x2) / (2 * P)
        logit = np.log(theta / (1 - theta)) / np.log(10)
        i = np.argmin(abs(theta - 0.5)); nH = np.gradient(logit, pH)[i]
        res.append((W, nH)); print(f"ch06: W = {W} kJ/mol  apparent Hill coefficient at half titration = {nH:.2f}")
    return res


# --- Chapter 7
def ch07_zimm_bragg(s=1.05, sigma=1e-3, lengths=(10, 50, 500)):
    """Fractional helicity of finite chains by transfer matrices (h = helix, c = coil)."""
    def helicity(L, s):
        M = lambda s: np.array([[s, 1.0], [sigma * s, 1.0]])   # rows: previous state h, c; cols: next state h, c
        start = np.array([sigma * s, 1.0])                     # first residue: helix needs nucleation
        Z = lambda s: start @ np.linalg.matrix_power(M(s), L - 1) @ np.ones(2)
        ds = 1e-6 * s
        return (np.log(Z(s + ds)) - np.log(Z(s - ds))) / (np.log(s + ds) - np.log(s - ds)) / L
    lam = 0.5 * (1 + s + np.sqrt((1 - s) ** 2 + 4 * sigma * s))
    theta_inf = 0.5 + 0.5 * (s - 1) / np.sqrt((1 - s) ** 2 + 4 * sigma * s)
    for L in lengths:
        print(f"ch07: L = {L:4d}  helicity = {helicity(L, s):.3f}")
    print(f"ch07: infinite chain helicity = {theta_inf:.3f} (largest eigenvalue {lam:.4f})")
    return theta_inf


# --- Chapter 9
def ch09_itc(n_inj=25, noise=0.01):
    """Fit synthetic ITC isotherms (Wiseman) for several c values; report the error of K."""
    Mt, V0, dv = 1.0, 1.0, 0.004                       # receptor concentration units, cell volume, injection fraction
    def heats(K, dH, n, Lsyr=25.0):
        q, prev = [], 0.0
        for i in range(1, n_inj + 1):
            frac = i * dv; L = Lsyr * frac / (1 + frac); M = Mt / (1 + frac)
            b = n * M + L + 1 / K; bound = (b - np.sqrt(b * b - 4 * n * M * L)) / 2
            q.append(dH * (bound * (1 + frac) - prev)); prev = bound * (1 + frac)
        return np.array(q)
    out = []
    for c in [1, 10, 100, 1000]:
        K = c / Mt; true = heats(K, -1.0, 1.0)
        errs = []
        for _ in range(20):
            data = true + noise * abs(true).max() * rng.normal(size=n_inj)
            try:
                model = lambda _, lgK, dH, n: heats(10 ** lgK, dH, n)
                p, cov = curve_fit(model, np.arange(n_inj), data, p0=[np.log10(K) + 0.3, -0.8, 0.9], maxfev=20000)
                errs.append(abs(p[0] - np.log10(K)))
            except (RuntimeError, ValueError):
                errs.append(np.nan)
        out.append((c, np.nanmedian(errs))); print(f"ch09: c = {c:5d}  median |log10 K_fit/K| = {np.nanmedian(errs):.3f}")
    return out


# --- Chapter 12
def ch12_lyapunov():
    """A+B <-> C, C <-> D: G(t) decreases and entropy production is non-negative."""
    from scipy.integrate import solve_ivp
    k1, km1, k2, km2 = 2.0, 1.0, 1.0, 0.5
    mu0 = np.array([0.0, 0.0, -np.log(k1 / km1), -np.log(k1 / km1) - np.log(k2 / km2)])   # mu0/RT, c0 = 1
    def rhs(t, c):
        A, B, Cc, D = c; v1 = k1 * A * B - km1 * Cc; v2 = k2 * Cc - km2 * D
        return [-v1, -v1, v1 - v2, v2]
    ok = True
    for c0 in [[1, 1, 0, 0], [0.1, 2, 0, 1], [0, 0, 0, 1]]:
        sol = solve_ivp(rhs, (0, 10), c0, t_eval=np.linspace(0, 10, 500), rtol=1e-10, atol=1e-12)
        c = np.clip(sol.y, 1e-15, None)
        G = (c * (mu0[:, None] + np.log(c) - 1)).sum(axis=0)
        ok &= np.all(np.diff(G) <= 1e-10)
    print(f"ch12: G(t) monotonically non-increasing for all initial conditions: {ok}")
    return ok


# --- Chapter 14
def ch14_matrix_tree(n=6):
    """Steady state of a random Markov network by linear algebra and by the matrix-tree theorem."""
    import itertools
    K = rng.uniform(0.1, 2, (n, n)) * (rng.random((n, n)) < 0.6); np.fill_diagonal(K, 0)
    K = K + (np.roll(np.eye(n), 1, axis=1) * 0.5)               # make sure the graph is strongly connected
    W = K.T - np.diag(K.sum(axis=1))                              # dP/dt = W P, K[i,j] = rate i -> j
    w, v = np.linalg.eig(W); P = np.real(v[:, np.argmin(abs(w))]); P /= P.sum()
    # matrix-tree theorem: P_i is proportional to the sum over spanning trees directed towards i
    edges = [(i, j) for i in range(n) for j in range(n) if K[i, j] > 0]
    def tree_weight(root):
        total = 0.0
        for choice in itertools.product(*[[e for e in edges if e[0] == i] for i in range(n) if i != root]):
            parent = {i: j for i, j in choice}; good = True
            for s in parent:                                      # each non-root state must reach the root
                seen, x = set(), s
                while x != root:
                    if x in seen: good = False; break
                    seen.add(x); x = parent[x]
                if not good: break
            if good: total += np.prod([K[i, j] for i, j in choice])
        return total
    if n <= 6:
        T = np.array([tree_weight(i) for i in range(n)]); T /= T.sum()
        print(f"ch14: max |P_linear - P_tree| = {abs(P - T).max():.2e}")
    J = K * P[:, None] - (K * P[:, None]).T
    with np.errstate(divide="ignore", invalid="ignore"):
        sig = np.nansum(np.where(K * K.T > 0, 0.5 * J * np.log((K * P[:, None]) / (K * P[:, None]).T), 0.0))
    print(f"ch14: entropy production (units of k_B per unit time) = {sig:.4f} (>= 0)")
    return P


# --- Chapter 15
def ch15_dwell_mle(alpha=0.5, beta=2.0):
    """Maximum-likelihood rates from dwell times; record length for 5 % precision."""
    T, X = gillespie([1], np.array([[1], [-1]]), lambda x: np.array([beta * (x[0] == 0), alpha * (x[0] == 1)]),
                     4000 if FULL else 800)
    d = np.diff(T); s = X[:-1, 0]
    a_hat, b_hat = 1 / d[s == 1].mean(), 1 / d[s == 0].mean()
    n_needed = int(np.ceil(1 / 0.05 ** 2))   # MLE of an exponential rate from n dwells has relative error 1/sqrt(n)
    print(f"ch15: alpha = {a_hat:.3f} (true {alpha}), beta = {b_hat:.3f} (true {beta}); "
          f"~{n_needed} dwells per state, i.e. a record of ~{n_needed*(1/alpha+1/beta):.0f} time units, for 5 %")
    return a_hat, b_hat


# --- Chapter 16
def ch16_dimerization(k_f=0.01, k_b=1.0, n_tot=40):
    """2A <-> D: Gillespie versus truncated CME (state = number of dimers)."""
    stoich = np.array([[-2, 1], [2, -1]])
    props = lambda x: np.array([k_f * x[0] * (x[0] - 1) / 2, k_b * x[1]])
    t_end = 4000 if FULL else 800
    T, X = gillespie([n_tot, 0], stoich, props, t_end)
    sim = time_weighted_hist(T, X[:, 1], t_end, n_tot // 2)
    m = np.arange(n_tot // 2 + 1); a = n_tot - 2 * m
    W = np.zeros((m.size, m.size))
    for i in range(m.size):
        f = k_f * a[i] * (a[i] - 1) / 2; b = k_b * m[i]
        if i + 1 < m.size: W[i + 1, i] += f; W[i, i] -= f
        if i > 0: W[i - 1, i] += b; W[i, i] -= b
    w, v = np.linalg.eig(W); P = np.real(v[:, np.argmin(abs(w))]); P /= P.sum()
    print(f"ch16: mean dimers simulated {np.dot(m, sim):.2f}, CME {np.dot(m, P):.2f}; total variation distance {0.5*abs(sim-P).sum():.3f}")
    return sim, P


# --- Chapter 17
def ch17_kramers(barriers=(3, 4, 5), dt=1e-3):
    """Mean escape time over a quartic double-well barrier versus Kramers' formula (zeta = kT = 1)."""
    out = []
    for Eb in barriers:
        U = lambda x: Eb * (x ** 2 - 1) ** 2; dU = lambda x: 4 * Eb * x * (x ** 2 - 1)
        k_a, k_b = 8 * Eb, 4 * Eb                                  # curvatures at the minimum and at the barrier
        kramers = np.sqrt(k_a * k_b) / (2 * np.pi) * np.exp(-Eb)
        n_traj = 200 if FULL else 60; times = []
        x = -np.ones(n_traj); t = np.zeros(n_traj); alive = np.ones(n_traj, bool)
        while alive.any():
            x[alive] += -dU(x[alive]) * dt + np.sqrt(2 * dt) * rng.normal(size=alive.sum())
            t[alive] += dt; done = alive & (x > 0.9); alive &= ~done
            if t.max() > 5e4: break
        tau = t.mean(); out.append((Eb, tau, 1 / kramers))
        print(f"ch17: barrier {Eb} kT  simulated tau = {tau:8.1f}  Kramers 1/k = {1/kramers:8.1f}")
    return out


# --- Chapter 18
def ch18_reduced_model(n_T=4, k1c=50.0, km1=50.0, kcat=2.0, gam=0.05):
    """Full enzyme model versus reduced birth-death model: mean and Fano factor of the product."""
    stoich = np.array([[1, 0], [-1, 0], [-1, 1], [0, -1]])
    props = lambda x: np.array([k1c * (n_T - x[0]), km1 * x[0], kcat * x[0], gam * x[1]])
    t_end = 6000 if FULL else 1500
    T, X = gillespie([0, 0], stoich, props, t_end)
    keep = T > 200; dt = np.diff(np.r_[T, t_end])[keep]; n = X[keep, 1]
    mean = np.average(n, weights=dt); var = np.average((n - mean) ** 2, weights=dt)
    lam = kcat * n_T * k1c / (k1c + km1 + kcat)
    print(f"ch18: full model mean {mean:.1f}, Fano {var/mean:.2f}; reduced model mean {lam/gam:.1f}, Fano 1")
    return mean, var / mean


# --- Chapter 19
def ch19_jarzynski(v=1.0, kappa=1.0, L=2.0, dt=1e-3):
    """Dragged harmonic trap: work distributions, Jarzynski and Crooks (zeta = kT = 1, Delta F = 0)."""
    n = 4000 if FULL else 1000; steps = int(L / v / dt)
    def run(direction):
        lam = 0.0 if direction > 0 else L; x = lam + rng.normal(scale=1 / np.sqrt(kappa), size=n); W = np.zeros(n)
        for _ in range(steps):
            W += -kappa * (x - lam) * (direction * v * dt)         # dW = dU/dlambda dlambda
            lam += direction * v * dt
            x += -kappa * (x - lam) * dt + np.sqrt(2 * dt) * rng.normal(size=n)
        return W
    Wf, Wr = run(+1), run(-1)
    dF_jar = -np.log(np.mean(np.exp(-Wf)))
    print(f"ch19: <W> = {Wf.mean():.3f}, Jarzynski Delta F = {dF_jar:.3f} (exact 0); "
          f"mean reverse work {Wr.mean():.3f}; std of W = {Wf.std():.3f}")
    return Wf, Wr


# --- Chapter 20
def ch20_randomness(k1=1.0, km1=1.0, kcat=1.0, s_values=(0.1, 1, 10, 100)):
    """Randomness parameter of single-enzyme turnover times for Michaelis-Menten kinetics."""
    out = []
    for s in s_values:
        n = 20000 if FULL else 5000; taus = np.zeros(n)
        for i in range(n):
            t = 0.0
            while True:
                t += rng.exponential(1 / (k1 * s))                       # E -> ES
                t_es = rng.exponential(1 / (km1 + kcat)); t += t_es
                if rng.random() < kcat / (km1 + kcat): break             # catalysis; otherwise unbind and retry
            taus[i] = t
        r = taus.var() / taus.mean() ** 2; out.append((s, r))
        print(f"ch20: s/K_M = {s/((km1+kcat)/k1):6.2f}  randomness r = {r:.3f}")
    return out


# --- Chapter 21
def ch21_telegraph_protein(lam_m=10.0, gm=1.0, kp=10.0, gp=0.05, switching=(0.02, 0.2, 2.0)):
    """Telegraph promoter with translation: protein distribution versus negative binomial."""
    stoich = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])
    out = []
    for k in switching:   # k_on = k_off = k
        props = lambda x, k=k: np.array([k * (1 - x[0]), k * x[0], lam_m * x[0], gm * x[1], kp * x[1], gp * x[2]])
        t_end = 3000 if FULL else 800
        T, X = gillespie([1, 0, 0], stoich, props, t_end)
        keep = T > 100; dt = np.diff(np.r_[T, t_end])[keep]; n = X[keep, 2]
        mean = np.average(n, weights=dt); fano = np.average((n - mean) ** 2, weights=dt) / mean
        b = kp / gm; nb_fano = 1 + b                                   # constitutive bursts, same burst size
        out.append((k, mean, fano)); print(f"ch21: switching rate {k:5.2f}  mean {mean:7.1f}  Fano {fano:6.1f}  (constitutive bursting: {nb_fano:.0f})")
    return out


# --- Chapter 23
def ch23_motor_tur(kp=20.0, km=1.0, d=8.0, dmu=None, loads=(0.0, 0.5, 0.8, 0.95)):
    """Two-state motor (single-step random walk) under load: velocity, diffusion and the TUR."""
    dmu = np.log(kp / km) if dmu is None else dmu          # affinity per step at zero load (kT units)
    out = []
    for f in loads:                                         # f as a fraction of the stall force
        a = f * dmu; kpf, kmf = kp * np.exp(-a / 2), km * np.exp(a / 2)
        t_end = 200.0; n = 20000
        steps = rng.poisson(kpf * t_end, n) - rng.poisson(kmf * t_end, n)
        V = d * steps.mean() / t_end; D = d ** 2 * steps.var() / (2 * t_end)
        sigma = (kpf - kmf) * (dmu - a)                     # entropy production per unit time (k_B)
        tur = (2 * D / V ** 2) * sigma if V else np.inf     # Var(X)/<X>^2 * Delta S_tot / k_B, bound 2
        exact = (kpf + kmf) / (kpf - kmf) * (dmu - a)        # same product computed from the exact V and D
        out.append((f, V, D, tur)); print(f"ch23: load {f:.2f} stall  V = {V:7.2f} nm/s  D = {D:8.1f} nm^2/s  "
                                          f"TUR product = {tur:.2f} (exact {exact:.2f}, bound 2)")
    return out


ALL = [ch03_regular_solution, ch04_energy_fluctuations, ch06_titration, ch07_zimm_bragg, ch09_itc,
       ch12_lyapunov, ch14_matrix_tree, ch15_dwell_mle, ch16_dimerization, ch17_kramers, ch18_reduced_model,
       ch19_jarzynski, ch20_randomness, ch21_telegraph_protein, ch23_motor_tur]

if __name__ == "__main__":
    names = [a for a in sys.argv[1:] if not a.startswith("--")]
    for fn in ALL:
        if not names or fn.__name__ in names:
            fn()
