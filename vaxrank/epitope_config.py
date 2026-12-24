# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Configuration for epitope scoring and filtering.

This module defines the EpitopeConfig class which controls how epitopes
are scored based on MHC binding affinity and filtered for vaccine peptide
selection.

The default epitope scoring uses a logistic function to transform IC50
binding affinity values into a normalized score between 0 and 1:

    rescaled = (ic50 - midpoint) / width
    score = (1 / (1 + exp(rescaled))) / normalizer

Where normalizer ensures score ≈ 1.0 when ic50 ≈ 0:

    normalizer = 1 / (1 + exp(-midpoint / width))

Parameters:
- midpoint: IC50 value (nM) around which scores transition (default: 350 nM)
- width: Controls steepness of the scoring curve (default: 150)

Lower IC50 values indicate stronger binding and result in higher scores.

Users can override filtering and scoring with topiary DSL expressions via
``filter_expr`` and ``score_expr``. When either is omitted the scalar
fields above define the default via :mod:`vaxrank.epitope_dsl`.
"""

import math
from typing import Dict, Optional

import msgspec

from .allele_evidence import POLICY_ALL, SELECTION_AUTO

from .config.defaults import (
    DEFAULT_BINDING_AFFINITY_CUTOFF,
    DEFAULT_LOGISTIC_EPITOPE_SCORE_MIDPOINT,
    DEFAULT_LOGISTIC_EPITOPE_SCORE_WIDTH,
    DEFAULT_MIN_EPITOPE_SCORE,
    DEFAULT_PERCENTILE_RANK_CUTOFF,
)


class EpitopeConfig(msgspec.Struct, frozen=True, forbid_unknown_fields=True):
    """
    Configuration parameters for epitope scoring and filtering.

    Attributes
    ----------
    logistic_epitope_score_midpoint : float
        IC50 value (in nM) at which the epitope score equals 0.5.
        Default: 350.0 nM

    logistic_epitope_score_width : float
        Width parameter controlling the steepness of the logistic scoring
        function.
        Default: 150.0

    min_epitope_score : float
        Minimum normalized score threshold. Epitopes below this are excluded.
        Default: 0.00001

    binding_affinity_cutoff : float
        Maximum IC50 value (in nM) to consider.
        Default: 5000.0 nM

    scoring_mode : str
        How to score epitopes. Options:
        - "affinity": Use IC50 binding affinity with logistic scoring (default)
        - "percentile_rank": Use percentile rank directly (lower = better,
          inverted to produce higher scores for better binders)

    percentile_rank_cutoff : float
        The percentile rank at or above which an epitope is treated as a
        non-binder in percentile-rank scoring mode.

    filter_expr : str, optional
        Topiary DSL string used to drop epitope rows wholesale, e.g.
        ``"affinity <= 500 & affinity.rank <= 2.0"``. When omitted there
        is no row filter: scalar cutoffs mask the score, followed by the
        minimum-score gate. A selection_policy supplies its own rules.

    score_expr : str, optional
        Topiary DSL string producing a per-peptide-allele score, e.g.
        ``"affinity.logistic(350, 150)"``. When omitted the score node
        is synthesized from the logistic / percentile-rank scalar fields
        (preserving the ``1/(1+exp(-mid/width))`` normalizer that keeps
        default scores byte-identical with pre-5.0 topiary behavior).

    default_methods : dict[str, str], optional
        Map from canonical topiary Kind (``"pMHC_affinity"``,
        ``"pMHC_stability"``, ``"pMHC_presentation"``, ...) to the
        predictor method name that should resolve unqualified DSL
        references for that Kind. Required (or auto-populated from the
        detected predictor set) whenever an input source exposes more
        than one model for a Kind; otherwise topiary's ``Affinity``
        (unqualified) cannot resolve and raises "Ambiguous" at eval
        time. YAML example::

            epitope:
              default_methods:
                pMHC_affinity: mhcflurry
                pMHC_stability: netmhcstabpan

    allele_free_evidence : str
        Which alleles are credited with evidence that carries no allele —
        proteasome cleavage, TAP transport, ERAP trimming, mhcflurry's
        integrated processing score. One of:

        ``all``
            Every eligible allele (default). Declared typing takes precedence.
            Without it, use the occurrence's reported alleles. An unpaired
            occurrence can use the alleles inferred from its source report.
        ``selected``
            Only the best-ranked allele, on the axis named by
            ``allele_selection_axis``. Falls back to ``all`` when the
            selected axis has no finite values.
        ``top:N``
            Up to N rankable alleles. A partial ranking stays short. The
            same fallback applies when no allele is rankable.
        ``from_input``
            Only pairings the source file actually carried.

        Applies on both input paths — the native predictor pipeline and the
        external report readers.

    allele_selection_axis : str
        Which kind ranks alleles for ``selected`` / ``top:N``. ``auto``
        (default) prefers whichever of presentation and affinity covers more
        of the genotype, and presentation on a tie.

    comparison_reference : str
        ``annotation_reference`` (default) retains the annotated/supplied WT
        comparison. ``patient_background`` uses only exact Isovar paired cDNA
        contexts. Missing or ambiguous pairs remain unavailable; there is no
        annotation fallback. The default ranking score is unchanged.

    patient_background_baseline : str
        For patient-background comparisons, ``focal`` reverts the nominated
        somatic edit; ``supplied_somatic_haplotype`` reverts all supplied somatic
        edits on that RNA context. Germline and unexplained edits are retained.
    """

    logistic_epitope_score_midpoint: float = DEFAULT_LOGISTIC_EPITOPE_SCORE_MIDPOINT
    logistic_epitope_score_width: float = DEFAULT_LOGISTIC_EPITOPE_SCORE_WIDTH
    min_epitope_score: float = DEFAULT_MIN_EPITOPE_SCORE
    binding_affinity_cutoff: float = DEFAULT_BINDING_AFFINITY_CUTOFF
    scoring_mode: str = "affinity"
    percentile_rank_cutoff: float = DEFAULT_PERCENTILE_RANK_CUTOFF
    filter_expr: Optional[str] = None
    score_expr: Optional[str] = None
    default_methods: Optional[Dict[str, str]] = None
    allele_free_evidence: str = POLICY_ALL
    allele_selection_axis: str = SELECTION_AUTO
    selection_policy: Optional[dict] = None
    ms_evidence: Optional[dict] = None
    comparison_reference: str = 'annotation_reference'
    patient_background_baseline: str = 'focal'
    cta_sequence_bundle: Optional[str] = None
    cta_target_policy: Optional[str] = None

    @property
    def allele_policy(self):
        """The parsed :class:`~vaxrank.allele_evidence.AllelePolicy`."""
        from .allele_evidence import AllelePolicy

        return AllelePolicy.parse(
            self.allele_free_evidence, axis=self.allele_selection_axis)

    def __post_init__(self):
        if self.ms_evidence is not None:
            from .ms_evidence import validate_config
            validate_config(self.ms_evidence)
            if self.selection_policy is not None:
                raise ValueError('evidence.ms supplies ms-evidence-v1; use its base_score/soft_threshold '
                                 'and epitopes.filter_expr instead of a second selection_policy')
        if self.comparison_reference not in ('annotation_reference', 'patient_background'):
            raise ValueError('comparison_reference must be annotation_reference or patient_background')
        if self.patient_background_baseline not in ('focal', 'supplied_somatic_haplotype'):
            raise ValueError('patient_background_baseline must be focal or supplied_somatic_haplotype')
        if self.comparison_reference == 'annotation_reference' and self.patient_background_baseline != 'focal':
            raise ValueError('A patient-background reversion policy requires comparison_reference=patient_background')
        if self.cta_target_policy is not None:
            from .cta_targeting import validate_target_policy
            validate_target_policy(self.cta_target_policy)
            if self.cta_sequence_bundle is None:
                raise ValueError('cta_target_policy requires cta_sequence_bundle')
        if self.selection_policy is not None:
            from topiary import resolve_selection_policy
            policy = resolve_selection_policy(self.selection_policy)
            if policy.ascending:
                raise ValueError('Vaxrank requires higher-is-better epitope scores; transform score_by and set ascending=false')
            if self.filter_expr is not None or self.score_expr is not None:
                raise ValueError("Use selection_policy.filter_by/score_by instead of filter_expr/score_expr")
            msgspec.structs.force_setattr(self, "selection_policy", policy.to_dict())
            if policy.min_score is not None:
                msgspec.structs.force_setattr(self, "min_epitope_score", policy.min_score)
        # Parse eagerly so a typo fails at config time, not mid-run.
        self.allele_policy
        if (
            isinstance(self.logistic_epitope_score_midpoint, bool)
            or not math.isfinite(self.logistic_epitope_score_midpoint)
            or self.logistic_epitope_score_midpoint <= 0
        ):
            raise ValueError(
                f"logistic_epitope_score_midpoint must be finite and positive, "
                f"got {self.logistic_epitope_score_midpoint}"
            )
        if (
            isinstance(self.logistic_epitope_score_width, bool)
            or not math.isfinite(self.logistic_epitope_score_width)
            or self.logistic_epitope_score_width <= 0
        ):
            raise ValueError(
                f"logistic_epitope_score_width must be finite and positive, "
                f"got {self.logistic_epitope_score_width}"
            )
        if (
            isinstance(self.min_epitope_score, bool)
            or not math.isfinite(self.min_epitope_score)
            or self.min_epitope_score < 0
        ):
            raise ValueError(
                f"min_epitope_score must be finite and non-negative, "
                f"got {self.min_epitope_score}"
            )
        if (
            isinstance(self.binding_affinity_cutoff, bool)
            or not math.isfinite(self.binding_affinity_cutoff)
            or self.binding_affinity_cutoff <= 0
        ):
            raise ValueError(
                f"binding_affinity_cutoff must be finite and positive, "
                f"got {self.binding_affinity_cutoff}"
            )
        if self.scoring_mode not in ("affinity", "percentile_rank"):
            raise ValueError(
                f"scoring_mode must be 'affinity' or 'percentile_rank', "
                f"got '{self.scoring_mode}'"
            )
        if (
            isinstance(self.percentile_rank_cutoff, bool)
            or not math.isfinite(self.percentile_rank_cutoff)
            or self.percentile_rank_cutoff <= 0
            or self.percentile_rank_cutoff > 100
        ):
            raise ValueError(
                f"percentile_rank_cutoff must be finite and in (0, 100], "
                f"got {self.percentile_rank_cutoff}"
            )
        if self.filter_expr is not None or self.score_expr is not None:
            # Parse eagerly so malformed DSL strings fail at config load
            # rather than mid-pipeline when predict_epitopes runs.
            from topiary.ranking import parse as _topiary_parse
            for name, expr in (
                ("filter_expr", self.filter_expr),
                ("score_expr", self.score_expr),
            ):
                if expr is None:
                    continue
                try:
                    _topiary_parse(expr)
                except Exception as exc:
                    raise ValueError(
                        f"Invalid {name} {expr!r}: {exc}"
                    ) from exc
