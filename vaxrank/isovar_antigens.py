"""Adapt Isovar RNA reconstructions into Vaxrank antigens via Topiary ProteinFragment.

All six Isovar target families (SNV/indel, ncORF, SV, fusion, viral, CTA
isoforms) and unified ``isovar.RNACandidateSet`` payloads flow through
``isovar.candidates_from_result`` and ``topiary.fragments_from_isovar``.
Vaxrank adds its vaccine-admission policy, matched-normal adjudication,
provenance, and construct-design metadata without re-implementing Isovar
translation or schema parsing.
"""

from collections.abc import Mapping, Sequence
from dataclasses import asdict, replace
from hashlib import sha256
import json
from typing import Any

import msgspec
from orfdata.reference import canonical_species

from .antigen_input import AntigenDataset, _typed_record
from .antigen_origin import (
    AntigenOrigin,
    CodingReference,
    GenomicEndpoint,
    JunctionOrigin,
    VariantOrigin,
    origin_from_isovar,
)
from .coding_context import reference_context
from .input_scope import InputScope, combine_scopes
from .isovar_options import source_options
from .vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
)


_ISOVAR_KIND_TO_ANTIGEN_KIND = {
    'variant': 'mutation',
    'ncorf': 'mutation',
    'sv': 'SV',
    'fusion': 'fusion',
    'viral': 'viral',
    'antigen_isoform': 'isoform',
}

_SOURCE_TYPE_TO_ANTIGEN_KIND = {
    'variant:rna_assembled': 'mutation',
    'variant:ncorf_rna_assembled': 'mutation',
    'variant:sv_rna_assembled': 'SV',
    'sv:fusion_rna_assembled': 'fusion',
    'viral:rna_assembled': 'viral',
    'cta:isoform_rna_assembled': 'isoform',
}

_SOMATIC_ISOVAR_KINDS = frozenset({'variant', 'ncorf', 'sv', 'fusion'})
_SOMATIC_FAMILIES = frozenset({'variant_orfs', 'protein_hypotheses', 'sv', 'fusion'})
# Hard Isovar reconstruction blockers that hold out construct admission even when
# allow_partial / allow_ambiguous are set; informational SV uncertainty_flags
# (e.g. translation_unobserved) remain recorded in candidate metadata for audit.
_BLOCKING_ISOVAR_REASONS = frozenset({
    'coding_interval_not_observed',
    'isovar_filters_failed',
    'sequence_not_observed',
})


def _json(value):
    return json.dumps(value, sort_keys=True, allow_nan=False)


def is_isovar_result_document(document: Any) -> bool:
    """Return True if *document* is a recognized Isovar candidate set or result dict."""
    if not isinstance(document, Mapping):
        return False
    from isovar import rna_candidates

    if rna_candidates.is_candidate_set_dict(document):
        return True
    schema = document.get('schema')
    adapters = getattr(rna_candidates, '_RESULT_ADAPTERS', ())
    return isinstance(schema, str) and schema in adapters


def isovar_result_family(source: Any, *, candidate_kinds: Sequence[str] = ()) -> str:
    """Return the Vaxrank source family name for an Isovar result or candidate set."""
    if isinstance(source, Mapping):
        if 'protein_candidates' in source and 'models' in source:
            return 'variant_orfs'
        if 'events' in source:
            return 'protein_hypotheses'
        if 'sequences' in source:
            return 'viral'
        if 'isoforms' in source or 'partial_sequences' in source:
            return 'isoforms'
        if 'donor' in source and 'acceptor' in source and 'paths' in source and 'reference_annotations' in source:
            return 'fusion'
        if 'event_id' in source and ('paths' in source or 'candidates' in source):
            return 'sv'
    unique_kinds = {str(kind) for kind in candidate_kinds if kind}
    if len(unique_kinds) == 1:
        only = next(iter(unique_kinds))
        return {
            'variant': 'variant_orfs',
            'ncorf': 'variant_orfs',
            'sv': 'sv',
            'fusion': 'fusion',
            'viral': 'viral',
            'antigen_isoform': 'isoforms',
        }.get(only, 'rna_candidates')
    return 'rna_candidates'


def _attestation(value):
    if value is None:
        return TumorSpecificityAttestation(
            status='held_out',
            evidence_kind='missing_tumor_specificity',
            evidence_source='Isovar RNA reconstruction',
            rationale_code='rna_is_not_tumor_specificity',
            requires_review=True,
        )
    if isinstance(value, TumorSpecificityAttestation):
        return value
    value = dict(value)
    value['evidence_records'] = tuple(
        _typed_record(TumorSpecificityEvidence, r)
        for r in value.get('evidence_records', ())
    )
    return _typed_record(TumorSpecificityAttestation, value)


def _normal_records(values):
    from .normal_observations import MatchedNormalObservation, validate_normal_observations

    parsed = [
        r if isinstance(r, MatchedNormalObservation)
        else _typed_record(MatchedNormalObservation, r)
        for r in (values or ())
    ]
    return validate_normal_observations(parsed)


def _fragment_support_dict(fragment: Any) -> dict[str, Any] | None:
    """Build a JSON-friendly RNA support dict from a Topiary ProteinFragment."""
    reads = getattr(fragment, 'n_rna_alt_reads_supporting_protein_sequence', None)
    fragments = getattr(fragment, 'n_rna_alt_fragments_supporting_protein_sequence', None)
    annotations = getattr(fragment, 'annotations', None) or {}
    payload: dict[str, Any] = {}
    if reads is not None:
        payload['reads'] = int(reads)
    if fragments is not None:
        payload['fragments'] = int(fragments)
    for src_key, dst_key in (
        ('rna_support_umis', 'umis'),
        ('rna_support_cells', 'cells'),
        ('rna_support_evidence_set_id', 'evidence_set_id'),
        ('rna_support_scope', 'scope'),
    ):
        if annotations.get(src_key) is not None:
            payload[dst_key] = annotations[src_key]
    return payload or None


def _raw_candidate_enrichment(raw_result: Mapping[str, Any] | None, family: str) -> dict[str, dict[str, Any]]:
    """Index display-only provenance fields carried on raw per-family Isovar dicts."""
    if not isinstance(raw_result, Mapping):
        return {}
    enrichment: dict[str, dict[str, Any]] = {}
    if family == 'variant_orfs':
        models = {m['model_id']: m['reference'] for m in raw_result.get('models', ())}
        for row in raw_result.get('protein_candidates', ()):
            ref = models.get(row.get('model_id'), {})
            extra: dict[str, Any] = {
                'coding_reference': reference_context(ref) if ref else None,
                'reference_allele_counterfactual_protein': row.get('reference_allele_counterfactual_protein'),
                'reference_protein_window': row.get('reference_protein_window'),
                'comparison_scope': row.get('comparison_scope'),
                'translation_observed': row.get('translation_observed'),
                'initiation_observed': row.get('initiation_observed'),
                'translation_evidence': ref.get('evidence', {}) if ref else {},
                'rna_support': row.get('rna_support'),
                'coding_support': row.get('coding_support'),
                'reference_orf_source_gene_id': ref.get('source_gene_id') if ref else None,
                'sequence_extent': row.get('sequence_extent'),
                'on_source_transcript': ref.get('on_source_transcript') if ref else None,
            }
            for key in (
                'translation_table_source',
                'observed_edits',
                'phased_germline_variants',
                'phased_co_somatic_variants',
                'unexplained_edit_count',
            ):
                if key in row:
                    extra[key] = row[key]
            enrichment[row['candidate_id']] = extra
    elif family == 'sv':
        for row in raw_result.get('candidates', ()):
            for idx, occ in enumerate(row.get('occurrences', ())):
                cid = f"{row['candidate_id']}:occurrence:{idx}"
                occ_support = occ.get('rna_support')
                if occ_support is None and not occ.get('witnesses'):
                    occ_support = {'fragments': 0}
                elif occ_support is None and len(row.get('occurrences', ())) == 1:
                    occ_support = row.get('rna_support')
                enrichment[cid] = {
                    'candidate_id': row['candidate_id'],
                    'rna_support': row.get('rna_support'),
                    'occurrence_rna_support': occ_support,
                    'uncertainty_flags': row.get('uncertainty_flags', []),
                    'translation_observed': row.get('translation_observed'),
                    'initiation_observed': row.get('initiation_observed'),
                }
        for path in raw_result.get('paths', ()):
            for idx, row in enumerate(path.get('translations', ())):
                cid = f"{path['path_id']}:translation:{idx}"
                enrichment[cid] = {
                    'translation_index': idx,
                    'translation_observed': row.get('translation_observed'),
                    'frame_evidence': row.get('frame_evidence', []),
                    'support_scope': 'minimum_direct_junction_fragments',
                }
    elif family in ('viral', 'isoforms'):
        seqs = (
            raw_result.get('sequences', ())
            if family == 'viral'
            else list(raw_result.get('isoforms', ())) + list(raw_result.get('partial_sequences', ()))
        )
        for seq in seqs:
            for idx, row in enumerate(seq.get('coding', ())):
                cid = row.get('id', f"{seq['id']}:coding:{idx}")
                enrichment[cid] = {
                    'sequence_id': seq['id'],
                    'coding_index': idx,
                    'sequence_status': seq.get('sequence_status'),
                    'origin': seq.get('origin'),
                    'rna_support': seq.get('rna_support'),
                    'all_bases_observed': row.get('all_bases_observed'),
                    'whole_cds_segments': row.get('whole_cds_segments'),
                    'reference_orfs': row.get('reference_orfs', []) if family == 'viral' else [],
                }
    elif family == 'protein_hypotheses':
        for event in raw_result.get('events', ()):
            for row in event.get('protein_hypotheses', ()):
                enrichment[row['hypothesis_id']] = {
                    'event_id': event['event_id'],
                    'rna_support': row.get('rna_support'),
                    'isovar_rank': row.get('isovar_rank'),
                    'filters': event.get('filters'),
                }
    elif family == 'fusion':
        paths = raw_result.get('paths', ())
        if paths:
            path = paths[0]
            fusion_id = raw_result.get('fusion', {}).get('fusion_id', '')
            for idx, row in enumerate(path.get('translations', ())):
                support = path['junctions'][0]['direct_support'] if path.get('junctions') else None
                for key in (
                    f"{fusion_id}:translation:{idx}" if fusion_id else '',
                    f"{path.get('path_id', '')}:translation:{idx}",
                    f"fusion:translation:{idx}",
                ):
                    if key:
                        enrichment[key] = {
                            'translation_index': idx,
                            'junctions': path.get('junctions', []),
                            'coding_start': row.get('translation_start'),
                            'rna_support': support,
                            'translation_observed': row.get('translation_observed'),
                        }
    return enrichment


def _candidate_metadata_from_fragment(
    fragment: Any,
    *,
    extra: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble Vaxrank's ``isovar_candidate`` audit metadata from a ProteinFragment."""
    annotations = getattr(fragment, 'annotations', None) or {}
    origin = annotations.get('isovar_origin') or {}
    payload: dict[str, Any] = {}
    if isinstance(origin, Mapping):
        payload.update(origin)
    if 'sv_candidate_id' in payload and 'candidate_id' not in payload:
        payload['candidate_id'] = payload['sv_candidate_id']
    payload['protein_sequence'] = fragment.sequence
    payload['partial_coding_candidate'] = bool(annotations.get('isovar_partial', False))
    payload['ambiguous_coding_candidate'] = bool(annotations.get('isovar_ambiguous', False))
    payload['translation_table'] = int(annotations.get('isovar_translation_table', 1))
    if fragment.germline_sequence is not None:
        payload.setdefault('reference_allele_counterfactual_protein', fragment.germline_sequence)
    if fragment.reference_sequence is not None:
        payload.setdefault('reference_protein_window', fragment.reference_sequence)
    coding_support = annotations.get('coding_support')
    if coding_support is not None:
        payload.setdefault('coding_support', coding_support)
    support = _fragment_support_dict(fragment)
    if isinstance(coding_support, Mapping) and 'candidate_union_support' in coding_support:
        payload['rna_support'] = coding_support['candidate_union_support']
        payload['occurrence_rna_support'] = support
    elif support is not None:
        payload.setdefault('rna_support', support)
    if extra:
        for key, value in extra.items():
            if key == 'on_source_transcript':
                continue
            if value is not None or key in (
                'occurrence_rna_support',
                'reference_allele_counterfactual_protein',
                'reference_protein_window',
                'comparison_scope',
                'translation_observed',
                'initiation_observed',
                'reference_orf_source_gene_id',
            ):
                payload[key] = value
    return payload


def _origin_from_fragment(
    fragment: Any,
    family: str,
    candidate_meta: Mapping[str, Any],
    raw_result: Mapping[str, Any] | None = None,
) -> AntigenOrigin:
    """Build AntigenOrigin from a Topiary ProteinFragment (and optional raw dict)."""
    if isinstance(raw_result, Mapping) and family != 'rna_candidates':
        return origin_from_isovar(raw_result, family, candidate_meta)

    annotations = getattr(fragment, 'annotations', None) or {}
    origin = annotations.get('isovar_origin') or {}
    kind = annotations.get('isovar_kind') or ''
    variants: tuple[VariantOrigin, ...] = ()
    raw_variant = origin.get('variant') if isinstance(origin, Mapping) else None
    if isinstance(raw_variant, Mapping):
        variants = (VariantOrigin.from_alleles(raw_variant),)
    elif kind == 'sv':
        variants = (
            VariantOrigin(
                'SV',
                sv_type=str(origin.get('sv_type') or ''),
                reference_assembly=str(annotations.get('reference_name') or ''),
                event_id=str(origin.get('event_id') or ''),
            ),
        )
    junctions: list[JunctionOrigin] = []
    coding_start = origin.get('coding_start') if isinstance(origin, Mapping) else None
    for junction in (origin.get('junctions') or ()) if isinstance(origin, Mapping) else ():
        if junction.get('annotated') or junction.get('termination_only'):
            continue
        intervals = tuple(
            sorted({
                ((boundary - coding_start) // 3, (boundary - coding_start + 2) // 3)
                for boundary in junction.get('query_interval', ())
                if coding_start is not None and boundary >= coding_start
            })
        )
        junctions.append(
            JunctionOrigin(
                GenomicEndpoint.from_record(junction.get('left')),
                GenomicEndpoint.from_record(junction.get('right')),
                intervals,
            )
        )
    coding_ref = candidate_meta.get('coding_reference')
    coding_refs = (
        (CodingReference(**coding_ref),) if isinstance(coding_ref, Mapping) else ()
    )
    rna_product = {'fusion': 'fusion', 'antigen_isoform': 'isoform'}.get(kind, '')
    return AntigenOrigin(
        variants=variants,
        coding_references=coding_refs,
        rna_product=rna_product,
        junctions=tuple(junctions),
    )


def _protein_ids_from_fragment(fragment: Any, candidate_meta: Mapping[str, Any]) -> tuple[str, ...]:
    annotations = getattr(fragment, 'annotations', None) or {}
    ids: list[str] = []
    if annotations.get('orf_id'):
        ids.append(str(annotations['orf_id']))
    for ref_orf in candidate_meta.get('reference_orfs') or ():
        if isinstance(ref_orf, Mapping) and ref_orf.get('protein_id'):
            ids.append(str(ref_orf['protein_id']))
    return tuple(sorted(set(ids)))


def antigens_from_fragments(
    fragments: Sequence[Any],
    *,
    scope: InputScope | None = None,
    species: str = '',
    tumor_specificity=None,
    candidate_attestations=None,
    options=None,
    somatic: bool = False,
    normal_observations=(),
    candidate_normal_observations=None,
    normal_conflict_policy: str = 'hold_for_review',
    source_result: Mapping[str, Any] | None = None,
    source_family: str | None = None,
    evidence_identity: str | None = None,
) -> AntigenDataset:
    """Adapt Topiary :class:`~topiary.ProteinFragment` records into an :class:`AntigenDataset`.

    Applies Vaxrank's vaccine-admission policy (``min_fragments``,
    ``allow_partial``, ``allow_ambiguous``), tumor-specificity attestations,
    and matched-normal adjudication without duplicating Isovar sequence parsing.
    """
    from .normal_observations import (
        NORMAL_CONFLICT_POLICIES,
        adjudicate_somatic_attestation_with_normal,
        summarize_normal_assessment,
    )

    fragments = list(fragments)
    if type(somatic) is not bool:
        raise ValueError('somatic must be a boolean declaration about the input event')
    if normal_conflict_policy not in NORMAL_CONFLICT_POLICIES:
        raise ValueError(
            f"Unknown normal_conflict_policy {normal_conflict_policy!r}; "
            f"expected one of {sorted(NORMAL_CONFLICT_POLICIES)}"
        )

    candidate_kinds = [
        str((getattr(f, 'annotations', None) or {}).get('isovar_kind') or '')
        for f in fragments
    ]
    family = source_family or isovar_result_family(source_result, candidate_kinds=candidate_kinds)
    nonempty_kinds = {k for k in candidate_kinds if k}
    if somatic:
        disallowed_kind = bool(nonempty_kinds - _SOMATIC_ISOVAR_KINDS)
        disallowed_family = family not in _SOMATIC_FAMILIES and not nonempty_kinds
        if disallowed_kind or disallowed_family:
            raise ValueError('Somatic event declarations apply only to mutations, SVs and fusions')
        if tumor_specificity is not None:
            raise ValueError('Declare somatic origin or tumor_specificity, not both')
        sample_for_attestation = (
            (source_result.get('sample_id', '') if isinstance(source_result, Mapping) else '')
            or (scope.sample_id if scope and scope.sample_id else '')
            or next((f.sample_name for f in fragments if getattr(f, 'sample_name', None)), '')
        )
        tumor_specificity = TumorSpecificityAttestation(
            status='admitted',
            evidence_kind='declared_somatic_event',
            evidence_source='Vaxrank somatic source input',
            patient_specific=True,
            rationale_code='somatic_event_with_source_supported_target',
            evidence_records=(
                TumorSpecificityEvidence(
                    evidence_kind='somatic_origin_declaration',
                    evidence_source='Vaxrank source input',
                    sample_id=sample_for_attestation,
                    patient_specific=True,
                    passed=True,
                ),
            ),
        )

    options = source_options(options)
    if options.reads or options.protein or options.reconstruction:
        raise ValueError('Reconstruction controls cannot be applied to a saved Isovar result')

    sample = (
        (source_result.get('sample_id') or (source_result.get('provenance') or {}).get('sample_id')
         if isinstance(source_result, Mapping) else None)
        or next((f.sample_name for f in fragments if getattr(f, 'sample_name', None)), None)
        or (scope.sample_id if scope else None)
    )
    if not sample:
        raise ValueError('Isovar result requires a sample_id')
    resolved_scope = combine_scopes(scope or InputScope(), InputScope(sample_id=sample), 'Isovar result')
    if isinstance(source_result, Mapping):
        reference = (
            source_result.get('reference_name')
            or (source_result.get('variant') or {}).get('reference_name')
        )
    else:
        reference = next(
            ((getattr(f, 'annotations', None) or {}).get('reference_name')
             for f in fragments
             if (getattr(f, 'annotations', None) or {}).get('reference_name')),
            None,
        )
    if reference and resolved_scope.reference_assembly and reference != resolved_scope.reference_assembly:
        raise ValueError('Isovar result and host scope reference assemblies disagree')

    if evidence_identity is not None:
        identity = evidence_identity
    elif source_result is not None:
        identity = 'isovar:' + sha256(_json(source_result).encode()).hexdigest()
    else:
        identity = 'isovar:' + sha256(
            _json([f.to_dict() for f in fragments]).encode()
        ).hexdigest()

    enrichment = _raw_candidate_enrichment(source_result, family)
    antigens: dict[str, VaccineAntigen] = {}
    decisions: list[dict[str, Any]] = []
    candidate_attestations = dict(candidate_attestations or {})
    default_attestation = _attestation(tumor_specificity)
    default_normals = _normal_records(normal_observations)
    candidate_normals = {
        k: _normal_records(v) for k, v in (candidate_normal_observations or {}).items()
    }
    policy = options.admission

    for fragment in fragments:
        annotations = getattr(fragment, 'annotations', None) or {}
        key = str(annotations.get('isovar_candidate_id') or fragment.fragment_id or '')
        if not key or key in antigens:
            raise ValueError('Isovar candidate identifiers must be nonempty and unique')

        isovar_kind = str(annotations.get('isovar_kind') or '')
        antigen_kind = (
            _ISOVAR_KIND_TO_ANTIGEN_KIND.get(isovar_kind)
            or _SOURCE_TYPE_TO_ANTIGEN_KIND.get(str(fragment.source_type))
            or 'mutation'
        )
        raw_extra = enrichment.get(key)
        candidate_meta = _candidate_metadata_from_fragment(fragment, extra=raw_extra)
        requested = _attestation(candidate_attestations.get(key, default_attestation))
        normals = candidate_normals.get(key, default_normals)
        adjudicated = adjudicate_somatic_attestation_with_normal(
            requested, normals, conflict_policy=normal_conflict_policy
        )

        reasons = [
            str(r) for r in (annotations.get('isovar_reasons') or ())
            if str(r) in _BLOCKING_ISOVAR_REASONS
        ]
        intervals = tuple(
            (int(start), int(end))
            for start, end in (fragment.target_intervals or ())
        )
        if not intervals:
            reasons.append('no_targetable_amino_acid_change')

        frag_support = getattr(fragment, 'n_rna_alt_fragments_supporting_protein_sequence', None)
        if frag_support is None:
            reasons.append('rna_fragment_support_unavailable')
        elif type(frag_support) is not int or frag_support < 0:
            raise ValueError('Isovar fragment support must be a nonnegative integer')
        elif frag_support < policy.min_fragments:
            reasons.append('insufficient_rna_fragments')

        partial = bool(annotations.get('isovar_partial', False))
        ambiguous = bool(annotations.get('isovar_ambiguous', False))
        if partial and not policy.allow_partial:
            reasons.append('partial_coding_candidate')
        if ambiguous and not policy.allow_ambiguous:
            reasons.append('ambiguous_coding_candidate')

        attestation = adjudicated
        if reasons:
            prefix = (
                adjudicated.rationale_code + ';'
                if adjudicated.rationale_code and adjudicated.rationale_code != requested.rationale_code
                else ''
            )
            attestation = replace(
                adjudicated,
                status='held_out',
                rationale_code=prefix + 'isovar:' + ','.join(reasons),
                requires_review=True,
                override_reason='',
            )

        raw_gene_names = annotations.get('gene_names') or ([fragment.gene] if fragment.gene else ())
        names = tuple(sorted({str(s) for s in raw_gene_names if s}))
        if raw_extra is not None and raw_extra.get('on_source_transcript') is False:
            genes: tuple[str, ...] = ()
        else:
            raw_gene_ids = annotations.get('gene_ids') or ([fragment.gene_id] if fragment.gene_id else ())
            genes = tuple(sorted({str(s) for s in raw_gene_ids if s}))
        raw_transcripts = (
            annotations.get('supporting_reference_transcripts')
            or ([fragment.transcript_id] if fragment.transcript_id else ())
        )
        transcripts = tuple(sorted({str(s) for s in raw_transcripts if s}))
        proteins = _protein_ids_from_fragment(fragment, candidate_meta)
        frag_species = str(annotations.get('species') or '')
        if species and frag_species and canonical_species(species) != canonical_species(frag_species):
            raise ValueError('Declared species disagrees with Isovar source species')

        antigens[key] = VaccineAntigen(
            kind=antigen_kind,
            amino_acids=fragment.sequence,
            origin=_origin_from_fragment(fragment, family, candidate_meta, source_result),
            targetable_mask=TargetableMask(tuple(AminoAcidInterval(*i) for i in intervals)),
            tumor_specificity=attestation,
            gene_name=';'.join(names),
            gene_id=genes[0] if len(genes) == 1 else '',
            transcript_ids=transcripts,
            protein_ids=proteins,
            species=frag_species or species,
            source_identifier=key,
            source_protein_completeness='partial' if partial else 'complete',
            normal_observations=normals,
            source_metadata=(
                ('topiary_fragment_id', str(fragment.fragment_id)),
                ('topiary_source_type', str(fragment.source_type)),
                ('isovar_evidence_id', identity),
                ('isovar_family', family),
                ('gene_ids', _json(genes)),
                ('isovar_candidate', _json(candidate_meta)),
            ),
        )

        decision_reasons = list(reasons)
        if normals and requested.admits_construct and not adjudicated.admits_construct:
            decision_reasons.extend(
                summarize_normal_assessment(requested, normals)['conflict_reasons']
            )
        if not requested.admits_construct:
            decision_reasons.append(requested.rationale_code or 'missing_tumor_specificity')
        decisions.append(
            dict(
                candidate_id=key,
                status=attestation.status,
                reasons=decision_reasons,
                requested_tumor_specificity=asdict(requested),
            )
        )

    if set(candidate_attestations) - set(antigens):
        raise ValueError('Attestations name unknown Isovar candidates')
    if set(candidate_normals) - set(antigens):
        raise ValueError('Normal observations name unknown Isovar candidates')

    stored_result = (
        dict(source_result)
        if isinstance(source_result, Mapping)
        else {'sample_id': sample, 'fragments': [f.to_dict() for f in fragments]}
    )
    evidence = dict(
        isovar_result=stored_result,
        family=family,
        options=msgspec.to_builtins(options),
        decisions=decisions,
        topiary_fragment_ids=[str(f.fragment_id) for f in fragments],
    )
    return AntigenDataset(antigens, scope=resolved_scope, source_evidence={identity: evidence})


def antigens_from_isovar(
    result,
    *,
    scope=None,
    species='',
    tumor_specificity=None,
    candidate_attestations=None,
    options=None,
    somatic=False,
    normal_observations=(),
    candidate_normal_observations=None,
    normal_conflict_policy='hold_for_review',
):
    """Adapt any Isovar output into a native :class:`AntigenDataset` via Topiary.

    Accepts ``isovar.RNACandidateSet``, serialized candidate-set dicts, live
    ``isovar.IsovarResult`` objects, or per-family Isovar JSON exports across
    all six families, delegating translation/interval/support normalization to
    ``isovar.candidates_from_result`` and ``topiary.fragments_from_isovar``.
    """
    from isovar import RNACandidateSet, candidates_from_result
    from topiary import ProteinFragment, fragments_from_isovar

    if isinstance(result, Sequence) and not isinstance(result, (str, bytes)) and result and all(
        isinstance(item, ProteinFragment) for item in result
    ):
        return antigens_from_fragments(
            result,
            scope=scope,
            species=species,
            tumor_specificity=tumor_specificity,
            candidate_attestations=candidate_attestations,
            options=options,
            somatic=somatic,
            normal_observations=normal_observations,
            candidate_normal_observations=candidate_normal_observations,
            normal_conflict_policy=normal_conflict_policy,
        )

    raw_dict: dict[str, Any] | None = None
    if isinstance(result, RNACandidateSet):
        candidate_set = result
        raw_dict = result.to_dict()
        source_family = isovar_result_family(
            raw_dict, candidate_kinds=[c.kind for c in candidate_set]
        )
    elif isinstance(result, Mapping):
        raw_dict = json.loads(_json(result))
        assert raw_dict is not None
        if not is_isovar_result_document(raw_dict):
            raise ValueError(
                'Unsupported Isovar result schema: ' + str(raw_dict.get('schema'))
            )
        candidate_set = candidates_from_result(raw_dict)
        source_family = isovar_result_family(
            raw_dict, candidate_kinds=[c.kind for c in candidate_set]
        )
    else:
        sample_hint = scope.sample_id if scope and scope.sample_id else None
        candidate_set = candidates_from_result(result, sample_id=sample_hint)
        raw_dict = candidate_set.to_dict()
        source_family = isovar_result_family(
            raw_dict, candidate_kinds=[c.kind for c in candidate_set]
        )

    fragments = fragments_from_isovar(
        candidate_set,
        allow_partial=True,
        allow_ambiguous=True,
    )
    return antigens_from_fragments(
        fragments,
        scope=scope,
        species=species,
        tumor_specificity=tumor_specificity,
        candidate_attestations=candidate_attestations,
        options=options,
        somatic=somatic,
        normal_observations=normal_observations,
        candidate_normal_observations=candidate_normal_observations,
        normal_conflict_policy=normal_conflict_policy,
        source_result=raw_dict,
        source_family=source_family,
    )


def isovar_evidence_summary(source_evidence):
    """Human-readable source outcomes, including inputs with no proteins."""
    from collections import Counter

    rows = []
    for evidence in source_evidence.values():
        if 'isovar_result' not in evidence:
            continue
        result, decisions = evidence['isovar_result'], evidence['decisions']
        admitted = sum(d['status'] in ('admitted', 'overridden') for d in decisions)
        reasons = Counter(reason for d in decisions for reason in d['reasons'])
        reasons.update(m['reason'] for m in result.get('models', ()) if m.get('reason'))
        for decision in decisions:
            if decision['status'] == 'held_out' and not decision['reasons']:
                reasons[
                    decision['requested_tumor_specificity'].get('rationale_code')
                    or 'source_attestation_held_out'
                ] += 1
        state = result.get('assembly_state') or result.get('status')
        sample = result.get('sample_id') or result.get('provenance', {}).get('sample_id')
        text = (
            f"{evidence['family']} / {sample}: "
            f"{len(decisions)} coding candidates, {admitted} admitted, "
            f"{len(decisions) - admitted} held out"
        )
        if state:
            text += '; producer outcome: ' + state
        if reasons:
            text += '; ' + ', '.join(f'{key} ({count})' for key, count in sorted(reasons.items()))
        rows.append(text)
    return rows
