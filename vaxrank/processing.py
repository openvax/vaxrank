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

"""Proteasomal cleavage credibility tagging for MHC ligand predictions.

For each predicted MHC ligand, build a
:class:`vaxrank.processing_prediction.ProcessingPrediction` record
keyed on ``(peptide, source_sequence, peptide_offset, predictor_name)``. Each carries
three scores:

  c_term_cleavage_prob              pepsickle's probability the
                                    proteasome cuts at the ligand's
                                    C-terminus (clean release)
  max_internal_cut_prob             peak cleavage probability strictly
                                    inside the ligand (a model-based
                                    warning, not proof of destruction)
  processing_score                  composite ``sqrt(c_term *
                                    (1 - max_internal))`` — the
                                    geometric mean of the two factors;
                                    not a calibrated probability of
                                    release, destruction or presentation.
                                    Geometric mean
                                    rather than the raw product so
                                    a balanced (0.6, 0.6) row scores
                                    ~0.6 instead of 0.36.

``ProcessingPrediction`` is the canonical record (see
:mod:`vaxrank.processing_prediction`). Report writers join in by
``(peptide, source, peptide_offset, predictor_name)`` at render time. Pre-2.22
vaxrank mutated pre-3.0 flat records in place with
``pepsickle_*`` fields; that mutation was removed in 2.23 (closes
#272). All readers consume the ``processing_predictions_by_key``
map returned here.

The annotations are purely additive — vaccine ranking is unaffected.
For complete site-resolved evidence, use ``audit_pepsickle_inputs`` and
``write_cleavage_profiles``. Those APIs distinguish actual internal peptide
bonds from a sequence endpoint; this legacy summary does not establish full
sequence coverage.
Reports surface the three columns when at least one prediction in
the per-VaccinePeptide list has been annotated.

Component extractors come from ``mhctools.processing_predictor``
(``ProcessingPredictor.c_term_prob`` / ``max_internal_prob``), so
the slicing semantics live in one place. The composite-score
formula is local: vaxrank uses the geometric mean of the two
factors rather than the raw product mhctools defaults to (which
is also offered there as ``score_cterm_anti_max_internal``).
Geometric mean is a gentler penalty when both factors are
mid-range, and matches how downstream readers interpret the
score as a "credibility tag" rather than a strict joint
probability.

MHCtools loads Pepsickle (Weeder et al., Bioinformatics 2021) in a
subprocess to avoid the macOS libomp clash with the host (#266). Its
runtime check identifies the selected model and weights before the
batch. The host need not have Pepsickle installed (#1128).

Issue: openvax/vaxrank#249.
"""

import logging
import math

from mhctools.processing_predictor import ProcessingPredictor

from .cleavage_inference import verified_pepsickle_batch
from .processing_prediction import ProcessingPrediction
from .cleavage_profile import _residue_scores

logger = logging.getLogger(__name__)


# Lowercase predictor identifier used in the ProcessingPrediction
# join key. Future per-position cleavage predictors (NetChop,
# PAProC, …) get their own constant. Public so report writers
# (``vaxrank.report.TemplateDataCreator._processing_prediction_for``)
# can build the same key without re-stringifying.
PEPSICKLE_PREDICTOR_NAME = 'pepsickle'


# ----------------------------------------------------------------------------
# Per-peptide arithmetic on a precomputed per-position cleavage array
# ----------------------------------------------------------------------------
#
# The component extractors and the composite ``c_term * (1 - max_internal)``
# formula live in ``mhctools.processing_predictor``; we just import them.
# Locally we only need to defend against out-of-range slicing (peptide
# extending past the source) — ``ProcessingPredictor.c_term_prob`` would
# IndexError, so we range-check first and return ``(None, None)`` to mean
# "no signal" upstream.

def processing_component_probabilities(seq_probs, start, length):
    """Return ``(c_term, max_internal)`` for a peptide at
    ``seq_probs[start:start+length]``, or ``(None, None)`` when the
    span doesn't fit. The final residue output is a sequence-end sentinel,
    not an actual C-boundary bond. At that endpoint return ``None`` for the
    C-boundary while retaining internal-bond evidence. The source can be a
    cropped context; this does not establish an exposed molecular terminus.
    """
    if length < 1 or start < 0 or start + length > len(seq_probs):
        return None, None
    c_term = (None if start + length == len(seq_probs) else
              float(ProcessingPredictor.c_term_prob(seq_probs, start, length)))
    max_internal = float(
        ProcessingPredictor.max_internal_prob(seq_probs, start, length))
    return c_term, max_internal


# ----------------------------------------------------------------------------
# Pepsickle invocation (delegates to mhctools' built-in subprocess isolation)
# ----------------------------------------------------------------------------

def pepsickle_installed(human_only=False):
    """Whether MHCtools can load the selected epitope model in its worker."""
    from mhctools import pepsickle_runtime_status
    return pepsickle_runtime_status("epitope", human_only=human_only).available


def load_default_processing_predictor(human_only=False, threshold=0.5, *, runtime_status=None):
    """Return an isolated epitope predictor after a successful MHCtools probe."""
    try:
        from mhctools import Pepsickle, pepsickle_runtime_status
    except ImportError:
        return None
    if runtime_status is None:
        runtime_status = pepsickle_runtime_status("epitope", human_only=human_only)
    if not runtime_status.available:
        logger.info("Skipping proteasome-cleavage annotation. %s", runtime_status.detail)
        return None
    return Pepsickle(human_only=human_only, threshold=threshold, isolate_subprocess=True)


def score_pepsickle_sources(predictor, sources, runtime_status):
    """Score Pepsickle-compatible source sequences in one verified batch.

    Source sequences rejected by
    :class:`mhctools.UnsupportedResidueError` (for example
    LENS ``pep_context`` strings containing stop-codon ``*`` markers) are
    removed and returned in ``skipped_unsupported`` so valid sources still
    receive proteasomal-cleavage scores. Runtime integrity errors propagate
    unchanged.

    Parameters
    ----------
    predictor : mhctools.Pepsickle
        Configured Pepsickle predictor instance.
    sources : iterable of str
        Unique non-empty source sequences.
    runtime_status : mhctools.PepsickleRuntimeStatus
        Availability probe for the requested Pepsickle model.

    Returns
    -------
    tuple
        ``(probs_by_source, identity, skipped_unsupported)`` where
        ``skipped_unsupported`` is a list of ``(source, residues)`` pairs for
        sources rejected as containing residues unsupported by Pepsickle.
    """
    from mhctools import UnsupportedResidueError

    remaining = list(dict.fromkeys(sources))
    skipped_unsupported: list[tuple[str, tuple[str, ...]]] = []
    while remaining:
        try:
            probs_by_source, identity = verified_pepsickle_batch(
                predictor, remaining, runtime_status
            )
            return probs_by_source, identity, skipped_unsupported
        except UnsupportedResidueError as error:
            bad_indices = {
                i for i in error.input_indices if 0 <= i < len(remaining)
            }
            if not bad_indices and error.peptides:
                bad_peptides = set(error.peptides)
                bad_indices = {
                    i
                    for i, seq in enumerate(remaining)
                    if seq in bad_peptides or seq.strip().upper() in bad_peptides
                }
            if not bad_indices:
                raise
            residues = tuple(error.residues)
            for i in sorted(bad_indices):
                skipped_unsupported.append((remaining[i], residues))
            remaining = [
                seq for i, seq in enumerate(remaining) if i not in bad_indices
            ]
    return {}, None, skipped_unsupported


# ----------------------------------------------------------------------------
# Public entry point
# ----------------------------------------------------------------------------

def annotate_processing(epitopes, predictor=None,
                        human_only=False, threshold=0.5, *, runtime_status=None):
    """Build a map of pepsickle ``ProcessingPrediction`` records for
    the given ``CandidateEpitope`` objects.

    Parameters
    ----------
    epitopes : iterable of CandidateEpitope
        Each ligand occurrence is processed against its
        ``source_sequence`` to compute one ProcessingPrediction.
        CandidateEpitope objects are NOT mutated — readers consume the
        returned map.
        Epitopes with no usable source sequence are skipped.
    predictor : optional, object with a ``cleavage_probs(sequence) ->
        list[float]`` method
        Test seam. When None (default), constructs
        ``mhctools.Pepsickle(isolate_subprocess=True)`` so torch's
        libomp doesn't clash with pandas / numpy on macOS. Tests
        inject an in-process stub to avoid the subprocess startup
        cost.
    human_only, threshold : forwarded to ``mhctools.Pepsickle`` when
        constructing the default predictor. Ignored when ``predictor``
        is supplied (caller is responsible for configuring their own
        predictor).
    runtime_status : mhctools.PepsickleRuntimeStatus, optional
        Result of the CLI preflight for this run's epitope model. Reusing
        it avoids loading the same model again just to inspect its assets.

    Returns
    -------
    tuple
        ``(n_annotated, processing_predictions_by_key)``.

        * ``n_annotated`` (int): number of epitopes successfully
          scored.
        * ``processing_predictions_by_key`` (dict): keyed on
          ``(peptide_sequence, source_sequence, peptide_offset, predictor_name)`` —
          the canonical record. Empty dict when nothing was annotated.
    """
    epitopes_list = list(epitopes)
    processing_predictions: dict[tuple, ProcessingPrediction] = {}
    if not epitopes_list:
        return 0, processing_predictions

    # Group by source so we score each unique sequence exactly once.
    by_source = {}
    for e in epitopes_list:
        source = e.source_sequence
        if not source or not source.strip():
            continue
        by_source.setdefault(source, []).append(e)
    if not by_source:
        return 0, processing_predictions

    # Resolve the predictor, then ask it for per-position cleavage
    # probabilities on each unique source sequence. The default path
    # uses mhctools' built-in subprocess isolation; the test-seam
    # path uses whatever object the caller passed in.
    from mhctools import Pepsickle, pepsickle_runtime_status
    if predictor is None:
        if runtime_status is None:
            runtime_status = pepsickle_runtime_status("epitope", human_only=human_only)
        predictor = load_default_processing_predictor(
            human_only=human_only, threshold=threshold, runtime_status=runtime_status)
        if predictor is None:
            return 0, processing_predictions
    elif isinstance(predictor, Pepsickle):
        runtime_status = pepsickle_runtime_status(
            predictor.model_type, human_only=predictor.human_only,
            python_executable=predictor.python_executable)
        if not runtime_status.available:
            logger.info("Skipping proteasome-cleavage annotation. %s", runtime_status.detail)
            return 0, processing_predictions

    version = getattr(predictor, 'version', None)
    digest = ""
    sources = list(by_source)
    probs_by_source = {}
    cleavage_probs_many = getattr(predictor, 'cleavage_probs_many', None)
    if isinstance(predictor, Pepsickle):
        logger.info("Pepsickle: scoring %d unique source sequence(s) in one batch.", len(sources))
        probs_by_source, identity, skipped_unsupported = score_pepsickle_sources(
            predictor, sources, runtime_status
        )
        if identity is not None:
            version = identity["software_version"]
            digest = identity["weights_sha256"]
        if skipped_unsupported:
            n_skipped_epitopes = sum(len(by_source[src]) for src, _ in skipped_unsupported)
            unsupported_residues = "".join(
                sorted({residue for _, residues in skipped_unsupported for residue in residues})
            )
            example_source = skipped_unsupported[0][0]
            logger.warning(
                "Pepsickle proteasomal-cleavage annotation: skipped %d / %d unique "
                "source sequence(s) (%d CandidateEpitope(s)) containing residue(s) "
                "unsupported by Pepsickle (%s). Example: source=%r.",
                len(skipped_unsupported),
                len(sources),
                n_skipped_epitopes,
                unsupported_residues or "unknown",
                example_source[:40],
            )
    elif cleavage_probs_many is not None:
        try:
            probs_by_source = dict(cleavage_probs_many(sources))
        except Exception as e:
            logger.warning(
                "Batch predictor call failed (%s); skipping "
                "proteasome-cleavage annotation. Run with "
                "--no-processing-aware-annotation to suppress.", e)
            logger.debug("Batch predictor traceback:", exc_info=True)
            probs_by_source = {}
    else:
        for source in sources:
            try:
                probs_by_source[source] = predictor.cleavage_probs(source)
            except Exception as e:
                logger.warning(
                    "Predictor failed for source (len=%d, prefix=%r): "
                    "%s — skipping its %d predictions.",
                    len(source), source[:20], e, len(by_source[source]))

    # Apply per-peptide annotations using the precomputed arrays.
    n_annotated = 0
    # Track peptides that aren't substrings of their pep_context source
    # — likely a LENS upstream issue where the ``peptide`` column was
    # built from a different isoform / annotation than ``pep_context``
    # (see Pt02 analysis: the peptide column matches the canonical
    # mutant translation, but pep_context carries an extra residue
    # change that doesn't exist in the canonical reference protein).
    # Skip such rows rather than fabricate an offset; aggregate the
    # count and emit a single WARN at the end with one example for
    # upstream-bug filing.
    n_skipped_peptide_not_in_context = 0
    skipped_examples = []
    for source, epis in by_source.items():
        seq_probs = probs_by_source.get(source)
        if seq_probs is None:
            continue
        try:
            seq_probs = _residue_scores(seq_probs, len(source))
        except (TypeError, ValueError) as error:
            logger.warning("Invalid cleavage output for source %r: %s", source, error)
            continue
        for e in epis:
            peptide = e.sequence or ''
            if not peptide:
                continue
            offset = resolve_peptide_offset(source, peptide, e)
            if offset is None:
                n_skipped_peptide_not_in_context += 1
                if len(skipped_examples) < 3:
                    skipped_examples.append((peptide, source))
                continue
            c_term, max_internal = processing_component_probabilities(
                seq_probs, offset, len(peptide))
            if max_internal is None:
                continue
            # Composite score is the **geometric mean** of the two
            # factors — ``sqrt(c_term * (1 - max_internal))``. Range
            # [0, 1], not a calibrated probability of release,
            # destruction or presentation. Geometric mean
            # penalizes both factors symmetrically and is more
            # forgiving than the raw product when one factor is
            # mid-range, which better matches the "credibility tag"
            # reading: a peptide with c_term=0.6 and (1 -
            # max_internal)=0.6 should score ~0.6, not 0.36.
            anti_max = max(0.0, 1.0 - max_internal)
            processing_score = None if c_term is None else math.sqrt(c_term * anti_max)
            # Build the canonical ProcessingPrediction record (the
            # post-2.22 source of truth — keyed on
            # ``(peptide, source, peptide_offset, predictor_name)`` so future
            # per-position cleavage predictors land alongside).
            pp = ProcessingPrediction(
                peptide_sequence=peptide,
                source_sequence=source,
                predictor_name=PEPSICKLE_PREDICTOR_NAME,
                peptide_offset=offset,
                predictor_version=version,
                model_asset_sha256=digest,
                c_term_cleavage_prob=c_term,
                max_internal_cut_prob=max_internal,
                processing_score=processing_score,
            )
            processing_predictions[pp.key()] = pp
            n_annotated += 1

    if n_annotated:
        logger.info(
            "Pepsickle proteasomal-cleavage annotation: annotated %d / %d "
            "CandidateEpitope(s) across %d unique source sequence(s).",
            n_annotated, len(epitopes_list), len(by_source))
    if n_skipped_peptide_not_in_context:
        # LENS-import mismatches are already dropped at load
        # (epitope_io.read_lens_report); reaching here means a pipeline-path
        # peptide wasn't locatable in its source, which is unexpected.
        ex_peptide, ex_source = skipped_examples[0]
        logger.warning(
            "Pepsickle proteasomal-cleavage annotation: skipped %d / %d "
            "CandidateEpitope(s) whose peptide isn't a substring of its "
            "source sequence. Example: peptide=%r not found in "
            "source=%r.",
            n_skipped_peptide_not_in_context, len(epitopes_list),
            ex_peptide, ex_source)
    return n_annotated, processing_predictions


def resolve_peptide_offset(source, peptide, mutant_context):
    """Locate the peptide's offset within its source.

    Trust the source ``Peptide.offset`` first; re-locate via
    closest-substring search when the declared offset doesn't match.
    Warn when re-location moves the offset by more than the
    drift threshold (3aa absolute, 5% of source length, whichever is
    larger) — that's a sign the upstream loader's offset accounting
    is broken, not a 0/1-based indexing typo.

    Returns the offset (int) or None when the peptide isn't in the source.
    """
    declared = mutant_context.offset if mutant_context.offset is not None else 0
    length = len(peptide)
    if (declared >= 0
            and declared + length <= len(source)
            and source[declared:declared + length] == peptide):
        return declared
    found = None
    best_drift = None
    position = source.find(peptide)
    while position >= 0:
        drift = abs(position - declared)
        if best_drift is None or drift < best_drift:
            found, best_drift = position, drift
        position = source.find(peptide, position + 1)
    if found is None:
        return None
    drift = abs(found - declared)
    threshold = max(3, int(len(source) * 0.05))
    if drift > threshold:
        logger.warning(
            "Peptide %r re-located in source (len=%d) by %d positions "
            "(declared=%d, found=%d, threshold=%d). Annotation proceeds "
            "with the located position; check the upstream loader's "
            "offset accounting.",
            peptide, len(source), drift, declared, found, threshold)
    return found
