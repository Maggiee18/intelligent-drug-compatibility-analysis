"""Exact Shapley explanation of the selected coalition (Step 5.2, Eq. 14).
Players are the members of S*; F and H stay fixed. Opposing agents are not
players and are reported separately through F."""
from itertools import combinations
from math import factorial
from .game import coalition_value


def shapley(S_star, p, F, H, cfg):
    S_star = tuple(S_star)
    k = len(S_star)
    phi = {}
    for i in S_star:
        others = [x for x in S_star if x != i]
        tot = 0.0
        for r in range(len(others) + 1):
            for A in combinations(others, r):
                w = factorial(len(A)) * factorial(k - len(A) - 1) / factorial(k)
                tot += w * (coalition_value(A + (i,), p, F, H, cfg) - coalition_value(A, p, F, H, cfg))
        phi[i] = tot
    return phi
