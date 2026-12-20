"""Study-native response harmonisation.

Each cohort keeps the binary definition used by the source study or GEO deposit.
A single forced RECIST rule would silently relabel stable disease and would not
match the published cohorts.
"""

from __future__ import annotations

HUGO_RESPONDER = {"complete response", "partial response", "cr", "pr"}
HUGO_NONRESPONDER = {"progressive disease", "pd"}

RIAZ_RESPONDER = {"prcr", "cr", "pr", "pr/cr"}
RIAZ_NONRESPONDER = {"pd", "sd"}

GIDE_RESPONDER_RECIST = {"CR", "PR"}
GIDE_NONRESPONDER_RECIST = {"PD"}


def hugo_label(response: str) -> int | None:
    text = response.strip().lower()
    if text in HUGO_RESPONDER:
        return 1
    if text in HUGO_NONRESPONDER:
        return 0
    return None


def riaz_label(response: str) -> int | None:
    text = response.strip().lower()
    if text in RIAZ_RESPONDER:
        return 1
    if text in RIAZ_NONRESPONDER:
        return 0
    return None


def gide_label(recist: str, pfs_days: float | None) -> int | None:
    """Gide et al. 2019: CR/PR/SD>6 months vs PD/SD<=6 months."""
    code = recist.strip().upper()
    if code in GIDE_RESPONDER_RECIST:
        return 1
    if code in GIDE_NONRESPONDER_RECIST:
        return 0
    if code == "SD":
        if pfs_days is None:
            return None
        return 1 if float(pfs_days) > 182.5 else 0
    return None


def auslander_label(response: str) -> int | None:
    text = response.strip().upper()
    if text == "R":
        return 1
    if text == "NR":
        return 0
    return None
