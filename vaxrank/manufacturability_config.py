# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Peptide-synthesis difficulty rules + thresholds, as a standalone
config struct.

Pre-2.20 these knobs lived as flat fields on
:class:`vaxrank.vaccine_config.VaccineConfig`. Post-2.20 they live
on their own struct, attached to
:class:`vaxrank.peptide.PeptideConstructConfig` (peptide-only —
solid-phase synthesis rules don't apply to in-vivo-translated mRNA
constructs). The ranker pulls them in by accepting a
``manufacturability_config`` parameter alongside ``vaccine_config``;
when ``--vaccine-type`` doesn't include peptide, the parameter is
``None`` and the manufacturability sentinel inside
``ranking_rules`` is a no-op tie-break.
"""

from __future__ import annotations

import math
from typing import Any, Optional, Union

import msgspec

from .config.defaults import (
    DEFAULT_MANUFACTURABILITY_MAX_C_TERMINAL_HYDROPATHY,
    DEFAULT_MANUFACTURABILITY_MAX_KMER_HYDROPATHY_HIGH_PRIORITY,
    DEFAULT_MANUFACTURABILITY_MAX_KMER_HYDROPATHY_LOW_PRIORITY,
    DEFAULT_MANUFACTURABILITY_MIN_KMER_HYDROPATHY,
)
from .manufacturability import resolve_manufacturability_rules
from .spps_manufacturability import (
    SppsProcessProfile,
    normalize_process_profile_spec,
    resolve_spps_process_profile,
)


class ManufacturabilityConfig(
    msgspec.Struct, frozen=True, forbid_unknown_fields=True
):
    """Configuration for peptide-synthesis difficulty scoring.

    Attributes
    ----------
    max_c_terminal_hydropathy : float
        Maximum acceptable mean GRAVY score for the 7 C-terminal
        residues (used by the ``cterm_hydropathy`` rule).
    min_kmer_hydropathy : float
        Minimum acceptable max-7mer GRAVY score (used by ``min_hydropathy``).
    max_kmer_hydropathy_low_priority : float
        Low-priority upper bound on any 7-mer GRAVY window.
    max_kmer_hydropathy_high_priority : float
        High-priority upper bound on any 7-mer GRAVY window.
    rules : Optional[Union[str, tuple[str, ...]]]
        Ordered list of synthesis-difficulty rules or preset name
        (``'default'`` or ``'openvax-v1'``). ``None`` resolves to
        :data:`vaxrank.manufacturability.DEFAULT_MANUFACTURABILITY_RULES`.
    process_profile : Optional[Union[str, dict[str, Any], SppsProcessProfile]]
        SPPS synthesis and formulation profile preset name, custom mapping
        overriding any :class:`SppsProcessProfile` field, or an explicit
        :class:`SppsProcessProfile`. ``None`` defaults to ``'gmp_batch_wang'``.
    max_failure_probability : Optional[float]
        Optional high-risk cutoff in ``(0, 1]`` for calibrated failure
        probabilities (defaults to ``0.50`` on the active process profile).
    """

    max_c_terminal_hydropathy: float = (
        DEFAULT_MANUFACTURABILITY_MAX_C_TERMINAL_HYDROPATHY)
    min_kmer_hydropathy: float = DEFAULT_MANUFACTURABILITY_MIN_KMER_HYDROPATHY
    max_kmer_hydropathy_low_priority: float = (
        DEFAULT_MANUFACTURABILITY_MAX_KMER_HYDROPATHY_LOW_PRIORITY)
    max_kmer_hydropathy_high_priority: float = (
        DEFAULT_MANUFACTURABILITY_MAX_KMER_HYDROPATHY_HIGH_PRIORITY)
    rules: Optional[Union[str, tuple[str, ...]]] = None
    process_profile: Optional[Any] = None
    max_failure_probability: Optional[float] = None

    def __post_init__(self):
        if self.rules is not None:
            resolved_rules = resolve_manufacturability_rules(self.rules)
            msgspec.structs.force_setattr(self, "rules", resolved_rules)
        if self.process_profile is not None:
            normalized = normalize_process_profile_spec(self.process_profile)
            msgspec.structs.force_setattr(self, "process_profile", normalized)
        if self.max_failure_probability is not None:
            p = self.max_failure_probability
            if isinstance(p, bool) or not math.isfinite(p) or not (0.0 < p <= 1.0):
                raise ValueError(
                    f"max_failure_probability must be in (0, 1]; got {p!r}"
                )

    def resolved_process_profile(
        self,
        *,
        purity_spec_percent: Optional[float] = None,
    ) -> SppsProcessProfile:
        """Return the fully resolved :class:`SppsProcessProfile`."""
        return resolve_spps_process_profile(
            self.process_profile,
            purity_spec_percent=purity_spec_percent,
            max_failure_probability=self.max_failure_probability,
        )

    def thresholds_dict(self) -> dict[str, float]:
        """Convenience: the four threshold knobs as a dict, in the
        shape :class:`vaxrank.vaccine_peptide.VaccinePeptide`
        expects (``manufacturability_thresholds`` kwarg)."""
        return {
            "max_c_terminal_hydropathy": self.max_c_terminal_hydropathy,
            "min_kmer_hydropathy": self.min_kmer_hydropathy,
            "max_kmer_hydropathy_low_priority":
                self.max_kmer_hydropathy_low_priority,
            "max_kmer_hydropathy_high_priority":
                self.max_kmer_hydropathy_high_priority,
        }
