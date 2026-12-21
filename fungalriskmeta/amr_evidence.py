from __future__ import annotations

from typing import Optional


FUNGAMR_EVIDENCE_WEIGHTS = {
    1: 1.0,
    2: 0.8,
    3: 0.8,
    4: 0.8,
    5: 0.5,
    6: 0.5,
    7: 0.7,
    8: 0.4,
}


def _numeric_score(value: object) -> Optional[float]:
    if value is None:
        return None
    text = str(value).strip()
    if not text or text.upper() in {"NA", "NAN", "NONE"}:
        return None
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def resistance_evidence_weight(
    resistance_score: object,
    susceptibility_score: object = None,
) -> Optional[float]:
    """Map FungAMR evidence categories to monotonic resistance weights.

    A negative resistance or susceptibility confidence score indicates evidence
    against resistance and is excluded by returning ``None``. Missing or
    unrecognized positive categories receive the neutral weight 1.0.
    """
    resistance = _numeric_score(resistance_score)
    susceptibility = _numeric_score(susceptibility_score)
    if (resistance is not None and resistance < 0) or (
        susceptibility is not None and susceptibility < 0
    ):
        return None
    if resistance is None:
        return 1.0
    category = int(resistance)
    if resistance == category:
        return FUNGAMR_EVIDENCE_WEIGHTS.get(category, 1.0)
    return 1.0


__all__ = ["FUNGAMR_EVIDENCE_WEIGHTS", "resistance_evidence_weight"]
