__version__ = "0.2.0"

import random as _rnd

def hardy_weinberg(p):
    q = 1 - p
    return {"AA": p * p, "Aa": 2 * p * q, "aa": q * q}

def allele_freq(n_AA, n_Aa, n_aa):
    tot = n_AA + n_Aa + n_aa
    if tot == 0:
        raise ValueError("need at least one genotype count")
    p = (2 * n_AA + n_Aa) / (2.0 * tot)
    return p, 1 - p

def selection(p, w_AA, w_Aa, w_aa):
    """One generation of viability selection; returns new allele freq p'."""
    q = 1 - p
    w_bar = p * p * w_AA + 2 * p * q * w_Aa + q * q * w_aa
    if w_bar == 0:
        raise ValueError("mean fitness is zero, p' is undefined")
    return (p * p * w_AA + p * q * w_Aa) / w_bar

def drift(p, n_diploid, generations, seed=None):
    rng = _rnd.Random(seed)
    traj = [p]
    n = 2 * n_diploid
    for _ in range(generations):
        copies = sum(1 for _ in range(n) if rng.random() < p)
        p = copies / n
        traj.append(p)
        if p in (0.0, 1.0):
            break
    return traj

def fst(p1, p2):
    p_bar = (p1 + p2) / 2
    h_s = (2 * p1 * (1 - p1) + 2 * p2 * (1 - p2)) / 2
    h_t = 2 * p_bar * (1 - p_bar)
    return (h_t - h_s) / h_t if h_t else 0.0
