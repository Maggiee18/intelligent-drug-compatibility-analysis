"""CoMAG-Net omics agents (Step 2 of the CoMAG-Net methodology).

Each agent owns the evidence of one molecular layer, scores it, attaches a
direction and exchanges a numerical message per gene. Missing observations
are masked (measured = 0) and never converted into zero evidence.
"""
from dataclasses import dataclass, asdict
import math
import pandas as pd

MODALITIES = ("E", "M", "C", "U")  # fixed modality order, also used to break ties


@dataclass(frozen=True)
class Message:
    gene_id: str
    modality: str
    measured: int        # m_i(g): 1 measured, 0 missing
    score: float         # s_i(g) in [0, 1]; NaN when missing
    quality: float       # c_i(g); 1.0 for observed evidence in the prototype
    direction: int       # d_i(g): +1 increased activity, -1 decreased, 0 unknown
    eligible: bool       # passes q and effect threshold AND has a direction
    source: str

    @property
    def evidence(self) -> float:
        """e_i(g) = m_i c_i s_i (Eq. 3); 0 contribution when unmeasured."""
        return self.measured * self.quality * self.score if self.measured else 0.0


class OmicsAgent:
    """One agent per layer; four instances share this class."""

    def __init__(self, modality: str, evidence: pd.DataFrame):
        if modality not in MODALITIES:
            raise ValueError(modality)
        self.modality = modality
        sub = evidence[evidence.modality == modality].set_index("gene_id")
        self._obs = sub.to_dict("index")
        self.accepted = {}

    def observe(self, g):
        return self._obs.get(g)

    def message(self, g) -> Message:
        o = self.observe(g)
        if o is None:
            return Message(g, self.modality, 0, math.nan, 0.0, 0, False, "not measured")
        return Message(g, self.modality, 1, float(o["score"]), 1.0,
                       int(o["direction"]), bool(o["eligible"]), str(o["source"]))

    def nominate(self, g, h: int):
        """Return (p, n) for hypothesis h (+1 = inhibition I, -1 = restoration R). Eqs. 4-5."""
        m = self.message(g)
        e = m.evidence
        p = e if (m.eligible and m.direction == h) else 0.0
        n = e if (m.eligible and m.direction == -h) else 0.0
        return p, n

    def accept(self, g, h, coalition):
        self.accepted[(g, h)] = self.modality in coalition


def build_agents(evidence: pd.DataFrame):
    return [OmicsAgent(m, evidence) for m in MODALITIES]


def mailbox(agents, g):
    """Shared gene-indexed mailbox: every agent posts its numerical record."""
    return [a.message(g) for a in agents]


def to_records(msgs):
    return [asdict(m) | {"evidence": m.evidence} for m in msgs]
