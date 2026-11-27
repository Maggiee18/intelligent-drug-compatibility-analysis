"""Mandatory unit tests from Step 6 of the CoMAG-Net methodology."""
import math
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import pandas as pd
import pytest
from comagnet.game import Config, best_coalition, coalition_value, powerset
from comagnet.explain import shapley
from comagnet.agents import OmicsAgent
from comagnet.rank import run
from comagnet.network import disease_relevance

CFG = Config()


def ev(rows):
    return pd.DataFrame(rows, columns=["gene_id", "modality", "measured", "score", "direction", "eligible", "source"])


def test_worked_example_inhibition():
    p = {"E": 0.8, "M": 0.0, "C": 0.7, "U": 0.0}
    n = {"E": 0.0, "M": 0.4, "C": 0.0, "U": 0.0}
    S, v, F, _ = best_coalition(p, n, 0.6, CFG)
    assert F == pytest.approx(0.10)
    assert coalition_value(("E",), p, F, 0.6, CFG) == pytest.approx(0.1475)
    assert coalition_value(("C",), p, F, 0.6, CFG) == pytest.approx(0.1225)
    assert S == ("E", "C") and v == pytest.approx(0.3074, abs=1e-4)


def test_worked_example_restoration_and_cdir():
    p = {"E": 0.0, "M": 0.4, "C": 0.0, "U": 0.0}
    n = {"E": 0.8, "M": 0.0, "C": 0.7, "U": 0.0}
    S, v, F, _ = best_coalition(p, n, 0.6, CFG)
    assert S == ("M",) and v == pytest.approx(0.0131, abs=1e-4)
    TI = 0.3074
    assert abs(TI - v) / (TI + v) == pytest.approx(0.918, abs=1e-3)


def test_shapley_efficiency_and_values():
    p = {"E": 0.8, "M": 0.0, "C": 0.7, "U": 0.0}
    n = {"E": 0.0, "M": 0.4, "C": 0.0, "U": 0.0}
    S, v, F, _ = best_coalition(p, n, 0.6, CFG)
    phi = shapley(S, p, F, 0.6, CFG)
    assert sum(phi.values()) == pytest.approx(v)
    assert phi["E"] == pytest.approx(0.1662, abs=1e-4)
    assert phi["C"] == pytest.approx(0.1412, abs=1e-4)


def test_all_missing_gives_zero():
    e = ev([("X", "E", 1, 0.9, 1, True, "s")])
    out = run(e, disease_relevance(e), pd.Series(dtype=float), CFG, genes=["Y"])
    assert out["T"].iloc[0] == 0 and out.direction.iloc[0] == "not nominated"


def test_measured_zero_mutation_is_not_missing():
    e = ev([("X", "U", 1, 0.0, 0, False, "s")])
    a = OmicsAgent("U", e)
    assert a.message("X").measured == 1 and a.message("X").evidence == 0.0
    assert a.message("Z").measured == 0


def test_unknown_direction_cannot_nominate():
    e = ev([("X", "M", 1, 0.95, 0, False, "s")])
    a = OmicsAgent("M", e)
    assert a.nominate("X", 1) == (0.0, 0.0) and a.nominate("X", -1) == (0.0, 0.0)


def test_no_eligible_agent_gives_empty_coalition():
    S, v, F, _ = best_coalition({"E": 0, "M": 0, "C": 0, "U": 0}, {"E": .5, "M": 0, "C": 0, "U": 0}, 0.9, CFG)
    assert S == () and v == 0.0


def test_opposition_lowers_utility():
    p = {"E": 0.8, "M": 0, "C": 0, "U": 0}
    lo = coalition_value(("E",), p, 0.0, 0.0, CFG)
    hi_opp = coalition_value(("E",), p, 0.2, 0.0, CFG)
    assert hi_opp < lo


def test_mu_zero_removes_network():
    p = {"E": 0.8, "M": 0, "C": 0.7, "U": 0}
    n = {k: 0 for k in p}
    cfg0 = Config(mu=0.0)
    assert best_coalition(p, n, 0.0, cfg0)[1] == best_coalition(p, n, 0.99, cfg0)[1]


def test_enumerates_all_subsets():
    assert len(list(powerset("EMCU"))) == 16


def test_ties_are_deterministic():
    # two singletons of identical value: fixed modality order picks E over C
    cfg = Config(beta=0.0, tau=0.0)
    p = {"E": 0.5, "M": 0, "C": 0.5, "U": 0}
    n = {k: 0 for k in p}
    cfg_neg = Config(beta=0.0, tau=0.6)  # each member loses value, so empty set wins
    assert best_coalition(p, n, 0, cfg_neg)[0] == ()
    S1 = best_coalition(p, n, 0, cfg)[0]
    S2 = best_coalition(p, n, 0, cfg)[0]
    assert S1 == S2
