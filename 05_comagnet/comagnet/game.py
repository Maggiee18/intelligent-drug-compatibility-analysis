"""Cooperative coalition game (Step 4). Exact enumeration of at most 16 subsets."""
from dataclasses import dataclass, field
from itertools import combinations
import math

ORDER = ("E", "M", "C", "U")


@dataclass
class Config:
    tau: float = 0.25    # nomination cost
    beta: float = 0.30   # cooperation reward
    delta: float = 0.50  # opposition penalty
    mu: float = 0.15     # PPI context weight
    compatible: frozenset = field(default_factory=lambda: frozenset({frozenset({"E", "C"})}))

    def K(self, i, j):
        return 1.0 if frozenset({i, j}) in self.compatible else 0.0


def powerset(items):
    items = list(items)
    for r in range(len(items) + 1):
        for S in combinations(items, r):
            yield S


def opposition(n: dict) -> float:
    """F(h) = sum_i n_i(g,h) / 4 (Eq. 9), all four agents, inside or outside S."""
    return sum(n.values()) / 4.0


def coalition_value(S, p: dict, F: float, H: float, cfg: Config) -> float:
    """v(S,h) (Eq. 8). Empty coalition has value 0."""
    if not S:
        return 0.0
    v = sum(p[i] - cfg.tau for i in S) / 4.0
    v += cfg.beta * sum(cfg.K(i, j) * math.sqrt(p[i] * p[j]) for i, j in combinations(S, 2)) / 6.0
    v -= cfg.delta * len(S) * F / 4.0
    v += cfg.mu * len(S) * H / 4.0
    return v


def best_coalition(p: dict, n: dict, H: float, cfg: Config):
    """S*(g,h) = argmax v over subsets of eligible agents (Eq. 10).
    Ties: fewer members first, then fixed modality order; empty set allowed."""
    eligible = [i for i in ORDER if p.get(i, 0.0) > 0]
    F = opposition(n)
    best_S, best_v = (), 0.0
    for S in powerset(eligible):          # powerset yields by size, then modality order
        val = coalition_value(S, p, F, H, cfg)
        if val > best_v + 1e-12:
            best_S, best_v = S, val
    marginal = {i: best_v - coalition_value(tuple(x for x in best_S if x != i), p, F, H, cfg)
                for i in best_S}
    return best_S, best_v, F, marginal
