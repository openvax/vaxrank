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
    VariantOrigin,
    junction_origins,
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


SV_AUDIT_SCHEMA = 'isovar.sv_rna_audit_event.v1'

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
    'fusion': 'fusion',
    'viral:rna_assembled': 'viral',
    'cta:isoform_rna_assembled': 'isoform',
}

_SOMATIC_ISOVAR_KINDS = frozenset({'variant', 'ncorf', 'sv', 'fusion'})
_SOMATIC_ANTIGEN_KINDS = frozenset({'mutation', 'SV', 'fusion'})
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
    return schema == SV_AUDIT_SCHEMA or isinstance(schema, str) and schema in adapters


def isovar_result_family(source: Any, *, candidate_kinds: Sequence[str] = ()) -> str:
    """Return the Vaxrank source family name for an Isovar result or candidate set."""
    if isinstance(source, Mapping):
        if source.get('schema') == SV_AUDIT_SCHEMA:
            return 'sv'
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


def sv_audit_reconstruction(snapshot):
    """Validate the scope and path joins before importing an Isovar audit event."""
    result = snapshot.get('reconstruction')
    assessment = snapshot.get('assessment')
    reconciliation = snapshot.get('reconciliation')
    if not result or not assessment or not reconciliation:
        raise ValueError('Expected a completed Isovar SV audit with reconstruction, assessment and reconciliation')
    if (assessment.get('schema') != 'isovar.sv_rna_assessment.v1'
            or reconciliation.get('schema') != 'isovar.sv_rna_reconciliation.v1'
            or result.get('schema') != 'isovar.sv_rna_candidates.v5'):
        raise ValueError('Unsupported Isovar SV audit schema')
    if not result.get('event_id') or snapshot.get('event_id') != result['event_id']:
        raise ValueError('Inconsistent SV audit event_id')
    for key in ('event_id', 'sample_id', 'reference_name', 'source'):
        if any(record.get(key) != result.get(key) for record in (assessment, reconciliation)):
            raise ValueError('Inconsistent SV audit ' + key)

    paths = {p['path_id']: p for p in result['paths']}
    if len(paths) != len(result['paths']):
        raise ValueError('Duplicate SV audit path')
    groups = [assessment['paths'], reconciliation['observed_paths']]
    comparison = reconciliation.get('product_comparison')
    if comparison:
        groups.append(comparison['paths'])
    for group in groups:
        if len(group) != len(paths) or {p['path_id'] for p in group} != paths.keys():
            raise ValueError('Inconsistent SV audit path identities')
    assessed = {p['path_id']: p for p in assessment['paths']}
    for path in assessment['paths']:
        original = paths[path['path_id']]
        if (path['sequence'] != original['sequence'] or path['blocks'] != original['blocks']
                or [j['query_interval'] for j in path['junctions']]
                != [j['query_interval'] for j in original['junctions']]
                or [p['candidate'] for p in path['proteins']] != original.get('translations', [])
                or [p['candidate'] for p in path['exploratory_orfs']]
                != original.get('exploratory_orfs', {}).get('candidates', [])):
            raise ValueError('Inconsistent SV audit path sequence, placement or readings')
    for observed in reconciliation['observed_paths']:
        if any(observed.get(k) != assessed[observed['path_id']].get(k)
               for k in ('blocks', 'event_linkage', 'full_sequence_support')):
            raise ValueError('Inconsistent SV audit observed path placement or support')
    rna = [row['hypothesis'] for row in reconciliation['hypotheses']
           if row['hypothesis'].get('kind') == 'reconstructed_rna']
    if len(rna) != len(paths) or any(h['sequence'] != paths.get(h['path_id'], {}).get('sequence') for h in rna):
        raise ValueError('Inconsistent SV audit reconciled RNA sequence')
    if comparison:
        models = {'prediction': comparison['predictions'], 'normal': comparison['normal_products']}
        for path in comparison['paths']:
            for match in path['matches']:
                index = match['index']
                if type(index) is not int or not 0 <= index < len(models.get(match['kind'], ())):
                    raise ValueError('Invalid SV audit product identity')
    return result


def rna_start_support(assessment, *, extra_scorers=()):
    """Keep each path's initiation assessment and counts for all retained readings."""
    from isovar import rna_initiation_evidence
    from topiary import rna_initiation_assessment

    support, records = {}, []
    for path in assessment['paths']:
        record = rna_initiation_assessment(path, extra_scorers=extra_scorers)
        records.append(record)
        # A truncated search cannot supply measured zeroes. A model's length
        # limit, however, does not invalidate existing exact read matches.
        if path.get('exact_matches') is None or path.get('path_match_timeout') or path.get('path_match_limit_reached'):
            continue
        for site in rna_initiation_evidence(path):
            counts = {key: None if site[key] is None else len(site[key]) for key in (
                'codon_fragments', 'context_11nt_fragments', 'context_203nt_fragments', 'through_stop_fragments')}
            support[assessment['event_id'], path['path_id'], site['start'], site['translation_table']] = dict(
                codon=site['codon'], start=site['start'], **counts,
                junctions=[dict(index=j['junction_index'], fragments=len(j['with_start']), crosses=j['crosses'])
                           for j in site['junctions']])
    return support, records


def _raw_candidate_enrichment(raw_result: Mapping[str, Any] | None, family: str) -> dict[str, dict[str, Any]]:
    """Index display-only provenance fields carried on raw per-family Isovar dicts."""
    if not isinstance(raw_result, Mapping):
        return {}
    enrichment: dict[str, dict[str, Any]] = {}
    if family == 'variant_orfs':
        models = {m['model_id']: m for m in raw_result.get('models', ())}
        for row in raw_result.get('protein_candidates', ()):
            model = models.get(row.get('model_id'), {})
            ref = model.get('reference', {})
            extra: dict[str, Any] = {
                'dna_initiation': model.get('dna_initiation'),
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
        for path in raw_result.get('paths', ()):
            for idx, row in enumerate(path.get('translations', ())):
                cid = f"{raw_result['event_id']}:{path['path_id']}:translation:{idx}"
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
    if annotations.get('isovar_kind') == 'fusion':
        payload.setdefault('translation_observed', False)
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
    junctions = (
        junction_origins(origin.get('junctions'), origin.get('coding_start'))
        if isinstance(origin, Mapping)
        else []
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


def resolve_batch_sample_id(
    fragments: Sequence[Any],
    scope: InputScope | None,
    source_result: Mapping[str, Any] | None,
) -> str:
    """Resolve and validate one consistent sample identity across all batch inputs (#1333)."""
    sample_ids: list[str] = []

    def record(raw: Any) -> None:
        if raw is None:
            return
        text = str(raw).strip()
        if text and text not in sample_ids:
            sample_ids.append(text)

    if scope is not None:
        record(scope.sample_id)
    if isinstance(source_result, Mapping):
        record(source_result.get('sample_id'))
        provenance = source_result.get('provenance')
        if isinstance(provenance, Mapping):
            record(provenance.get('sample_id'))
    for frag in fragments:
        record(getattr(frag, 'sample_name', None))
        annotations = getattr(frag, 'annotations', None)
        if isinstance(annotations, Mapping):
            record(annotations.get('sample_id'))

    if not sample_ids:
        raise ValueError('Isovar result requires a sample_id')
    if len(sample_ids) > 1:
        raise ValueError(
            f"Isovar batch contains conflicting sample identities {sorted(sample_ids)}; "
            "partition fragments by sample before calling antigens_from_fragments"
        )
    return sample_ids[0]


def resolve_fragment_antigen_kind(fragment: Any) -> tuple[str | None, str]:
    """Resolve and cross-validate biological antigen kind once per fragment (#1335)."""
    annotations = getattr(fragment, 'annotations', None) or {}
    raw_isovar_kind = str(annotations.get('isovar_kind') or '').strip()
    raw_source_type = str(getattr(fragment, 'source_type', '') or '').strip()

    if raw_isovar_kind and raw_isovar_kind not in _ISOVAR_KIND_TO_ANTIGEN_KIND:
        raise ValueError(f"Unknown isovar_kind {raw_isovar_kind!r}")
    kind_from_ann = _ISOVAR_KIND_TO_ANTIGEN_KIND.get(raw_isovar_kind)
    kind_from_source = _SOURCE_TYPE_TO_ANTIGEN_KIND.get(raw_source_type)
    if kind_from_ann and kind_from_source and kind_from_ann != kind_from_source:
        raise ValueError(
            f"Conflicting fragment provenance: isovar_kind={raw_isovar_kind!r} "
            f"({kind_from_ann}) disagrees with source_type={raw_source_type!r} "
            f"({kind_from_source})"
        )
    return (kind_from_ann or kind_from_source, raw_isovar_kind)


_NORMAL_RNA_FIELDS = (
    'normal_rna_source',
    'normal_rna_status',
    'num_normal_alt_reads',
    'num_normal_ref_reads',
    'num_normal_other_reads',
)


def extract_fragment_normal_rna_observations(
    fragment: Any,
    *,
    raw_extra: Mapping[str, Any] | None = None,
) -> tuple[tuple[Any, ...], list[str]]:
    """Extract matched-normal RNA observations embedded by Isovar/Topiary (#1334).

    Inspects flat Topiary ``fragment.annotations`` fields as well as nested
    ``isovar_origin['normal_rna']`` (and raw Isovar candidate enrichment when
    available). Rejects contradictory copies, avoids assuming absent counts are
    zero, and flags records lacking a library identifier for review.
    """
    from .normal_observations import MatchedNormalObservation

    annotations = getattr(fragment, 'annotations', None)
    ann_map = annotations if isinstance(annotations, Mapping) else {}
    sources: list[Mapping[str, Any]] = []

    flat = {k: ann_map[k] for k in _NORMAL_RNA_FIELDS if k in ann_map}
    if flat:
        sources.append(flat)

    origin = ann_map.get('isovar_origin')
    if isinstance(origin, Mapping) and 'normal_rna' in origin:
        nested = origin.get('normal_rna')
        if nested is not None:
            if not isinstance(nested, Mapping):
                raise ValueError('Isovar origin normal_rna must be a mapping or None')
            sources.append(nested)

    if isinstance(raw_extra, Mapping):
        raw_origin = raw_extra.get('origin')
        if isinstance(raw_origin, Mapping) and 'normal_rna' in raw_origin:
            extra_normal = raw_origin.get('normal_rna')
            if extra_normal is not None:
                if not isinstance(extra_normal, Mapping):
                    raise ValueError('Isovar raw origin normal_rna must be a mapping or None')
                sources.append(extra_normal)

    if not sources:
        return ((), [])

    merged: dict[str, Any] = {}
    for rec in sources:
        for field in _NORMAL_RNA_FIELDS:
            if field not in rec:
                continue
            val = rec[field]
            if field in merged and merged[field] is not None and val is not None and merged[field] != val:
                raise ValueError(
                    f"Conflicting Isovar normal_rna field {field!r}: {merged[field]!r} vs {val!r}"
                )
            if field not in merged or merged[field] is None:
                merged[field] = val

    if all(merged.get(f) is None for f in _NORMAL_RNA_FIELDS):
        return ((), [])

    raw_source = merged.get('normal_rna_source')
    library_id = str(raw_source).strip() if raw_source is not None else ''
    raw_status = merged.get('normal_rna_status')
    status = str(raw_status).strip().lower() if raw_status is not None else ''

    counts: dict[str, int | None] = {}
    for field in ('num_normal_alt_reads', 'num_normal_ref_reads', 'num_normal_other_reads'):
        val = merged.get(field)
        if val is None:
            counts[field] = None
        elif type(val) is int and val >= 0:
            counts[field] = val
        else:
            raise ValueError(f"Isovar {field} must be a nonnegative integer or None, got {val!r}")

    alt = counts['num_normal_alt_reads']
    ref = counts['num_normal_ref_reads']
    other = counts['num_normal_other_reads']
    depth = (alt + ref + other) if (alt is not None and ref is not None and other is not None) else None

    if status == 'alt_observed' and alt is not None and alt == 0:
        raise ValueError(
            'Conflicting Isovar normal_rna record: normal_rna_status is alt_observed '
            'with num_normal_alt_reads=0'
        )

    review_reasons: list[str] = []
    if not library_id:
        library_id = 'unidentified_normal_rna'
        review_reasons.append('normal_rna_missing_library_identity')
    if status == 'alt_observed' and alt is None:
        review_reasons.append('normal_rna_alt_count_missing')
    if status in ('unassessed', 'unresolved_contig', 'unsupported_variant', 'unresolved_reference'):
        review_reasons.append(f'normal_rna_{status}')

    obs = MatchedNormalObservation(
        assay='RNA',
        library_id=library_id,
        pipeline='isovar',
        depth=depth,
        alt_count=alt,
    )
    return ((obs,), review_reasons)


def validate_attestation_sample_consistency(
    attestation: TumorSpecificityAttestation,
    sample_id: str,
) -> None:
    """Reject patient-specific evidence records whose sample_id disagrees with the batch (#1333)."""
    for rec in attestation.evidence_records:
        rec_sample = str(rec.sample_id or '').strip()
        if rec.patient_specific and rec_sample and rec_sample != sample_id:
            raise ValueError(
                f"Patient-specific tumor_specificity sample_id {rec_sample!r} disagrees "
                f"with Isovar sample_id {sample_id!r}"
            )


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
    extra_scorers=(),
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
        validate_normal_observations,
    )

    fragments = list(fragments)
    if type(somatic) is not bool:
        raise ValueError('somatic must be a boolean declaration about the input event')
    if normal_conflict_policy not in NORMAL_CONFLICT_POLICIES:
        raise ValueError(
            f"Unknown normal_conflict_policy {normal_conflict_policy!r}; "
            f"expected one of {sorted(NORMAL_CONFLICT_POLICIES)}"
        )

    options = source_options(options)
    if options.reads or options.protein or options.reconstruction:
        raise ValueError('Reconstruction controls cannot be applied to a saved Isovar result')

    original_result = source_result
    starts = {}
    initiation = []
    if isinstance(source_result, Mapping) and source_result.get('schema') == SV_AUDIT_SCHEMA:
        starts, initiation = rna_start_support(source_result['assessment'], extra_scorers=extra_scorers)
        source_result = source_result['reconstruction']
    elif extra_scorers:
        raise ValueError('RNA initiation scorers require a completed Isovar SV audit event')

    resolved_kinds = [resolve_fragment_antigen_kind(f) for f in fragments]
    candidate_kinds = [isovar_kind for _, isovar_kind in resolved_kinds]
    family = source_family or isovar_result_family(source_result, candidate_kinds=candidate_kinds)

    sample = resolve_batch_sample_id(fragments, scope, source_result)
    resolved_scope = combine_scopes(scope or InputScope(), InputScope(sample_id=sample), 'Isovar result')

    if somatic:
        unresolved_kinds = {
            str(entry.get('kind'))
            for entry in (
                source_result.get('unresolved', ())
                if isinstance(source_result, Mapping)
                else ()
            )
            if isinstance(entry, Mapping) and entry.get('kind')
        }
        if fragments:
            disallowed_fragment = any(
                antigen_kind not in _SOMATIC_ANTIGEN_KINDS
                for antigen_kind, _ in resolved_kinds
            )
            if disallowed_fragment:
                raise ValueError('Somatic event declarations apply only to mutations, SVs and fusions')
        else:
            empty_somatic_candidate_set = (
                family == 'rna_candidates'
                and not (unresolved_kinds - _SOMATIC_ISOVAR_KINDS)
            )
            if family not in _SOMATIC_FAMILIES and not empty_somatic_candidate_set:
                raise ValueError('Somatic event declarations apply only to mutations, SVs and fusions')
        if tumor_specificity is not None:
            raise ValueError('Declare somatic origin or tumor_specificity, not both')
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
                    sample_id=sample,
                    patient_specific=True,
                    passed=True,
                ),
            ),
        )
    from .file_digest import is_sha256_digest

    def _reference_sha256_digest(name: str) -> str | None:
        prefix = 'reference-sha256-'
        if name.startswith(prefix):
            digest = name[len(prefix):]
            if is_sha256_digest(digest):
                return digest
        return None

    # Reconcile named reference assemblies (e.g. GRCh37/GRCh38) separately from
    # anonymous FASTA content digests (``reference-sha256-<hex>`` emitted by
    # Varcode/Isovar for local FASTA slices), so a local FASTA digest does not
    # falsely conflict with a declared named assembly while real assembly or
    # digest mismatches still fail loudly (#1239).
    named_assemblies: list[str] = []
    reference_digests: list[str] = []

    def _record_reference(raw_ref) -> None:
        if not raw_ref:
            return
        text = str(raw_ref)
        digest = _reference_sha256_digest(text)
        if digest is not None:
            if digest not in reference_digests:
                reference_digests.append(digest)
        elif text not in named_assemblies:
            named_assemblies.append(text)

    if isinstance(source_result, Mapping):
        _record_reference(
            source_result.get('reference_name')
            or (source_result.get('variant') or {}).get('reference_name')
        )
    for f in fragments:
        _record_reference((getattr(f, 'annotations', None) or {}).get('reference_name'))
    if len(named_assemblies) > 1 or len(reference_digests) > 1:
        raise ValueError('Isovar result contains conflicting reference assemblies')
    reference = named_assemblies[0] if named_assemblies else None
    if reference and resolved_scope.reference_assembly and reference != resolved_scope.reference_assembly:
        raise ValueError('Isovar result and host scope reference assemblies disagree')
    if reference:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(reference_assembly=reference),
            'Isovar result',
        )
    if (
        reference_digests
        and resolved_scope.host_reference_sha256
        and reference_digests[0] != resolved_scope.host_reference_sha256
    ):
        raise ValueError('Isovar result and host scope reference assemblies disagree')

    if evidence_identity is not None:
        identity = evidence_identity
    elif original_result is not None:
        content = (original_result, initiation) if initiation else original_result
        identity = 'isovar:' + sha256(_json(content).encode()).hexdigest()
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

    for fragment, (resolved_kind, _isovar_kind) in zip(fragments, resolved_kinds):
        annotations = getattr(fragment, 'annotations', None) or {}
        key = str(annotations.get('isovar_candidate_id') or fragment.fragment_id or '')
        if not key or key in antigens:
            raise ValueError('Isovar candidate identifiers must be nonempty and unique')

        antigen_kind = resolved_kind or 'mutation'
        raw_extra = enrichment.get(key)
        candidate_meta = _candidate_metadata_from_fragment(fragment, extra=raw_extra)
        if starts:
            site = (candidate_meta.get('event_id'), candidate_meta.get('path_id'),
                    candidate_meta.get('coding_start'), candidate_meta['translation_table'])
            if site in starts:
                candidate_meta['start_support'] = starts[site]
        requested = _attestation(candidate_attestations.get(key, default_attestation))
        validate_attestation_sample_consistency(requested, sample)
        explicit_normals = candidate_normals.get(key, default_normals)
        fragment_normals, normal_rna_review_reasons = extract_fragment_normal_rna_observations(
            fragment, raw_extra=raw_extra
        )
        normals = validate_normal_observations((*explicit_normals, *fragment_normals))
        adjudicated = adjudicate_somatic_attestation_with_normal(
            requested, normals, conflict_policy=normal_conflict_policy
        )
        if normal_rna_review_reasons:
            extra_tag = ','.join(dict.fromkeys(normal_rna_review_reasons))
            base = adjudicated.rationale_code or adjudicated.evidence_kind
            adjudicated = replace(
                adjudicated,
                rationale_code=f'{base};normal_rna_review:{extra_tag}' if base else f'normal_rna_review:{extra_tag}',
                requires_review=True,
            )

        raw_reasons = [str(r) for r in (annotations.get('isovar_reasons') or ())]
        ann_passes = annotations.get('isovar_passes_all_filters')
        origin_meta = annotations.get('isovar_origin')
        origin_filters = origin_meta.get('filters') if isinstance(origin_meta, Mapping) else None
        if origin_filters is not None and not isinstance(origin_filters, Mapping):
            raise ValueError('Isovar filters must be a mapping or None')
        origin_passes = (
            origin_filters.get('passes_all_filters')
            if isinstance(origin_filters, Mapping)
            else None
        )
        for flag in (ann_passes, origin_passes):
            if flag is not None and type(flag) is not bool:
                raise ValueError('Isovar passes_all_filters must be a boolean or None')
        if ann_passes is not None and origin_passes is not None and ann_passes is not origin_passes:
            raise ValueError('Conflicting Isovar passes_all_filters flags')
        passes_all_filters = ann_passes if ann_passes is not None else origin_passes
        if passes_all_filters is True and 'isovar_filters_failed' in raw_reasons:
            raise ValueError('Isovar passes_all_filters contradicts isovar_filters_failed')

        reasons = list(dict.fromkeys(
            r for r in raw_reasons if r in _BLOCKING_ISOVAR_REASONS
        ))
        if passes_all_filters is False and 'isovar_filters_failed' not in reasons:
            reasons.append('isovar_filters_failed')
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
        names = tuple(sorted({
            part.strip()
            for s in raw_gene_names
            if s
            for part in str(s).split(';')
            if part.strip()
        }))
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
        dict(original_result)
        if isinstance(original_result, Mapping)
        else {'sample_id': sample, 'fragments': [f.to_dict() for f in fragments]}
    )
    evidence = dict(
        isovar_result=stored_result,
        family=family,
        options=msgspec.to_builtins(options),
        decisions=decisions,
        topiary_fragment_ids=[str(f.fragment_id) for f in fragments],
    )
    if initiation:
        evidence['initiation_assessments'] = initiation
    return AntigenDataset(antigens, scope=resolved_scope, source_evidence={identity: evidence})


def fragments_for_isovar_result(
    result,
    *,
    sample_hint: str | None = None,
) -> tuple[list[Any], dict[str, Any], str]:
    """Convert any supported Isovar result into ``(fragments, raw_dict, source_family)``.

    Retains partial and ambiguous candidates (``allow_partial=True``,
    ``allow_ambiguous=True``) so Vaxrank's own admission policy and candidate
    attestation maps see every candidate Isovar emitted.
    """
    from isovar import RNACandidateSet, candidates_from_result
    from topiary import fragments_from_isovar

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
        reconstruction = (
            sv_audit_reconstruction(raw_dict)
            if raw_dict.get('schema') == SV_AUDIT_SCHEMA
            else raw_dict
        )
        candidate_set = candidates_from_result(reconstruction)
        source_family = isovar_result_family(
            raw_dict, candidate_kinds=[c.kind for c in candidate_set]
        )
    else:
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
    return list(fragments), raw_dict, source_family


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
    extra_scorers=(),
):
    """Adapt any Isovar output into a native :class:`AntigenDataset` via Topiary.

    Accepts ``isovar.RNACandidateSet``, serialized candidate-set dicts, live
    ``isovar.IsovarResult`` objects, or per-family Isovar JSON exports across
    all six families, including completed SV audit events. Isovar and Topiary
    own sequence normalization. For an SV audit, ``extra_scorers`` supplies
    optional local ORFdata models such as TITER for each assessed path.
    """
    from topiary import ProteinFragment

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
            extra_scorers=extra_scorers,
        )

    sample_hint = scope.sample_id if scope and scope.sample_id else None
    fragments, raw_dict, source_family = fragments_for_isovar_result(
        result, sample_hint=sample_hint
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
        extra_scorers=extra_scorers,
    )


def isovar_evidence_summary(source_evidence):
    """Human-readable source outcomes, including inputs with no proteins."""
    from collections import Counter

    rows = []
    for evidence in source_evidence.values():
        if 'isovar_result' not in evidence:
            continue
        result, decisions = evidence['isovar_result'], evidence['decisions']
        if result.get('schema') == SV_AUDIT_SCHEMA:
            result = result['reconstruction']
        admitted = sum(d['status'] in ('admitted', 'overridden') for d in decisions)
        reasons = Counter(reason for d in decisions for reason in d['reasons'])
        for decision in decisions:
            if decision['status'] == 'held_out' and not decision['reasons']:
                reasons[
                    decision['requested_tumor_specificity'].get('rationale_code')
                    or 'source_attestation_held_out'
                ] += 1

        # Prefer unified ``unresolved`` records over legacy ``models`` so
        # producer outcomes are shown separately from held-out coding
        # candidates and never double-counted when both keys appear.
        unresolved_count = 0
        unresolved_reasons = Counter()
        if 'unresolved' in result:
            for item in result.get('unresolved') or ():
                if not isinstance(item, Mapping):
                    continue
                unresolved_count += 1
                reason_text = str(item.get('reason') or item.get('status') or '').strip()
                unresolved_reasons[reason_text or 'unspecified_unresolved_outcome'] += 1
        else:
            for model in result.get('models') or ():
                if isinstance(model, Mapping) and model.get('reason'):
                    unresolved_count += 1
                    unresolved_reasons[str(model['reason']).strip()] += 1

        state = result.get('assembly_state') or result.get('status')
        sample = result.get('sample_id') or result.get('provenance', {}).get('sample_id')
        text = (
            f"{evidence['family']} / {sample}: "
            f"{len(decisions)} coding candidates, {admitted} admitted, "
            f"{len(decisions) - admitted} held out"
        )
        if unresolved_count:
            unresolved_detail = ', '.join(
                f'{key} ({count})' for key, count in sorted(unresolved_reasons.items())
            )
            text += f'; {unresolved_count} unresolved ({unresolved_detail})'
        if state:
            text += '; producer outcome: ' + state
        if reasons:
            text += '; ' + ', '.join(f'{key} ({count})' for key, count in sorted(reasons.items()))
        rows.append(text)
    return rows
