"""Vulnerability model of Poudyal, Soriano-Panos & Ghoshal, Commun. Phys. 8, 250 (2025)."""
import numpy as np
import pandas as pd


# ---- data -----------------------------------------------------------------
def load_cali(folder):
    """Return R, n, m, a. R[i, j] is the share of trips leaving commune i that end in j."""
    p = pd.read_csv(f"{folder}/cali_patches_2018.csv").sort_values("comuna")
    trips = pd.read_csv(f"{folder}/cali_trips.csv")
    N = len(p)
    T = np.zeros((N, N))
    T[trips["origin"] - 1, trips["destination"] - 1] = trips["trips"]
    R = T / T.sum(axis=1, keepdims=True)
    return R, p["population"].to_numpy(float), p["mosquitoes"].to_numpy(float), p["area_m2"].to_numpy(float)


# ---- LouBar ---------------------------------------------------------------
def loubar(density):
    """Hotspots and suburbs (index arrays), as in Methods and Supplementary Fig. 2.

    The tangent to the Lorenz curve at the densest patch meets the x-axis between two patches.
    The next patch is the threshold patch, and hotspots are strictly denser than it.
    """
    from scipy.interpolate import splev, splrep
    density = np.asarray(density, float)
    order = np.argsort(density)
    x = np.arange(len(density), dtype=float)
    spline = splrep(x, np.cumsum(density[order]))
    x0 = x[-1] - splev(x[-1], spline) / splev(x[-1], spline, der=1)
    threshold = int(np.clip(np.ceil(x0), 0, len(x) - 2))
    return order[threshold + 1:], order[:threshold + 1]


# ---- vulnerability on the full network --------------------------------------
def nu_abd(R, n, a):
    """Largest eigenvalue of C_ij = n_j sum_l R_il R_jl / a_l (Eq. S3)."""
    return np.linalg.eigvals((R / a) @ R.T * n).real.max()


def nu_vbd(R, n, m):
    """Square root of the largest eigenvalue of C_ij = n_j sum_l R_il R_jl m_l / neff_l^2 (Eq. S13)."""
    neff = n @ R
    w = np.divide(m, neff**2, out=np.zeros_like(neff), where=neff > 0)
    return np.sqrt(np.linalg.eigvals((R * w) @ R.T * n).real.max())


# ---- one hub, one leaf --------------------------------------------------------
def _leading(s, p):
    return (s + np.sqrt(np.maximum(s**2 - 4 * p, 0))) / 2


def nu_abd_hub_leaf(k, d, alpha, gamma):
    """Eq. 1 / S26."""
    hub, leaf = k**2 + alpha * (1 - d) ** 2, (1 - k) ** 2 + alpha * d**2
    return _leading(hub + leaf / gamma, alpha / gamma * (1 - k - d) ** 2)


def nu_vbd_hub_leaf(k, d, alpha, beta):
    """Eq. 2 / S30."""
    nh, nl = k + alpha * (1 - d), (1 - k) + alpha * d  # effective populations
    with np.errstate(divide="ignore", invalid="ignore"):
        hub = np.where(nh > 0, (k**2 + alpha * (1 - d) ** 2) / nh**2, 0)
        leaf = np.where(nl > 0, ((1 - k) ** 2 + alpha * d**2) / nl**2, 0)
        cross = np.where(nh * nl > 0, (1 - k - d) ** 2 / (nh * nl) ** 2, 0)
    return np.sqrt(_leading(hub + beta * leaf, alpha * beta * cross))


# ---- interventions on Cali ----------------------------------------------------
def coarse_grain(R, n, m, a, H, S):
    """Table 1 values."""
    return {"alpha": n[S].sum() / n[H].sum(), "beta": m[S].sum() / m[H].sum(), "gamma": a[S].sum() / a[H].sum(),
            "kappa": R[np.ix_(H, H)].sum() / len(H), "delta": R[np.ix_(S, S)].sum() / len(S)}


def kappa_zero(R, H, S, rng):
    """Fig. 1b: the outflow of every hotspot is redistributed over the suburbs.

    The redistribution is redrawn in each realisation, and the total outflow of each hotspot
    stays constant.
    """
    Q = R.copy()
    w = rng.random((len(H), len(S)))
    Q[H] = 0
    Q[np.ix_(H, S)] = w / w.sum(axis=1, keepdims=True)
    return Q


def _blocks(N, H, S, hh, hs, ss, sh):
    Q = np.zeros((N, N))
    Q[np.ix_(H, H)], Q[np.ix_(H, S)] = hh / len(H), hs / len(S)
    Q[np.ix_(S, S)], Q[np.ix_(S, H)] = ss / len(S), sh / len(H)
    return Q / Q.sum(axis=1, keepdims=True)


def strategy_one(R, H, S, rng):
    """Supplementary Note 8: delta ~ U(0, 1), kappa = 1 - delta, spread equally within each group."""
    d = rng.random()
    return _blocks(len(R), H, S, 1 - d, d, d, 1 - d)


def strategy_two(R, H, S, rng, gamma, sd=0.2):
    """Supplementary Note 8: entries drawn around kappa = 1/(1+gamma), delta = gamma/(1+gamma)."""
    k, d, h, s = 1 / (1 + gamma), gamma / (1 + gamma), len(H), len(S)
    draw = lambda mean, shape: np.clip(rng.normal(mean, sd, shape), 0, None)
    return _blocks(len(R), H, S, draw(k, (h, h)), draw(1 - k, (h, s)), draw(d, (s, s)), draw(1 - d, (s, h)))


def intervene(rule, R, n, m, a, H, S, rng, iterations=1000, **kw):
    """nu_mod / nu for `iterations` realisations: (ABD ratios, VBD ratios)."""
    abd, vbd = nu_abd(R, n, a), nu_vbd(R, n, m)
    out = np.array([(nu_abd(Q, n, a) / abd, nu_vbd(Q, n, m) / vbd)
                    for Q in (rule(R, H, S, rng, **kw) for _ in range(iterations))])
    return out[:, 0], out[:, 1]


# ---- Fig. 4 -------------------------------------------------------------------
def synthetic(strategy, rng, size=1000, gamma_range=(0.1, 10)):
    """nu_mod / nu for random hub-leaf networks: (ABD ratios, VBD ratios).

    alpha, beta, kappa and delta are drawn from U(0, 1) and gamma from U(*gamma_range).
    """
    alpha, beta, k, d = rng.random((4, size))
    gamma = rng.uniform(*gamma_range, size)
    k2, d2 = (k, 1 - k) if strategy == 1 else (1 / (1 + gamma), gamma / (1 + gamma))
    return (nu_abd_hub_leaf(k2, d2, alpha, gamma) / nu_abd_hub_leaf(k, d, alpha, gamma),
            nu_vbd_hub_leaf(k2, d2, alpha, beta) / nu_vbd_hub_leaf(k, d, alpha, beta))
