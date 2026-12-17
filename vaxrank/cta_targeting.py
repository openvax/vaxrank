"""Exact peptide containment against OncoRef's verified sequence roles."""

from dataclasses import replace
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
import math

from .file_digest import file_sha256
from .vaccine_antigen import SelfReferenceMatch, SelfReferenceSource


SCHEMA = 'vaxrank.cta_peptide_targeting.v1'
CTA_TARGET_POLICIES = (
    'cta_selection',
    'sequence_bundle',
    'target_selection',
    'target_selection_cancer_antigens',
)
TARGET_SELECTION_POLICIES = ('target_selection', 'target_selection_cancer_antigens')
CURRENT_SELECTION_POLICIES = (
    'cta_selection',
    'target_selection',
    'target_selection_cancer_antigens',
)
_ROLE_ORDER = {'allow': 0, 'review': 1, 'exclude': 2}
_CATEGORY_PRIORITY = {
    'Unsafe': 5,
    'Other': 4,
    'Unassessed': 3,
    'Reproductive Antigen only': 2,
    'Cancer Antigen only': 1,
    'CTA': 0,
}


def validate_target_policy(policy):
    """Validate an optional CTA target policy selector."""
    if policy is None:
        return None
    if policy not in CTA_TARGET_POLICIES:
        raise ValueError(
            f'Unknown cta_target_policy {policy!r}; expected one of {", ".join(CTA_TARGET_POLICIES)}'
        )
    return policy


def _allowed_target_selection_categories(policy):
    if policy == 'target_selection':
        return frozenset({'CTA'})
    if policy == 'target_selection_cancer_antigens':
        return frozenset({'CTA', 'Cancer Antigen only'})
    return None


def _parse_str_list(raw):
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return ()
    if isinstance(raw, (list, tuple, set, frozenset)):
        return tuple(str(v).strip() for v in raw if str(v).strip())
    text = str(raw).strip()
    if not text:
        return ()
    if text.startswith('['):
        parsed = json.loads(text)
        return tuple(str(v).strip() for v in parsed if str(v).strip())
    return tuple(part.strip() for part in text.split(';') if part.strip())


def _clean_text(raw):
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return ''
    text = str(raw).strip()
    return '' if text.lower() == 'nan' else text


def _clean_bool(raw, default=False):
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return default
    if isinstance(raw, bool):
        return raw
    if isinstance(raw, (int, float)) and raw in (0, 1):
        return bool(raw)
    text = str(raw).strip().lower()
    if text in ('true', '1', 'yes'):
        return True
    if text in ('false', '0', 'no', '', 'nan'):
        return False
    return default


@lru_cache(maxsize=8)
def _cached_antigens_catalog(species='human'):
    from importlib.metadata import version
    from oncoref import antigens, target_selection

    frame = antigens.table('all', species=species)
    defn = target_selection.definition() if hasattr(target_selection, 'definition') else {}
    meta = target_selection.metadata() if hasattr(target_selection, 'metadata') else {}
    default_policy_id = _clean_text(
        defn.get('policy_id')
        or meta.get('policy_id')
        or getattr(target_selection, 'POLICY_ID', 'oncoref.target-selection')
    )
    raw_comparison = meta.get('comparison')
    comparison = raw_comparison if isinstance(raw_comparison, dict) else {}
    default_reference_id = _clean_text(
        meta.get('reference_id')
        or meta.get('reference')
        or comparison.get('comparison_id')
        or meta.get('schema')
    )
    data_sha256 = _clean_text(meta.get('data_sha256'))
    default_snapshot_id = f'sha256:{data_sha256}' if data_sha256 else ''

    policy_ids = set()
    role_policy_ids = set()
    reference_ids = set()
    snapshot_ids = set()
    by_gene = {}
    published_nomination_gene_ids = set()
    for row in frame.to_dict(orient='records'):
        category = _clean_text(row.get('category')) or 'Unassessed'
        subtype = _clean_text(row.get('subtype'))
        classification = _clean_text(row.get('classification')) or (
            f'{category}:{subtype}' if category == 'Other' and subtype else category
        )
        policy_id = _clean_text(
            row.get('policy_id') or row.get('target_policy_id') or row.get('policy')
        ) or default_policy_id
        role_policy_id = _clean_text(row.get('role_policy_id'))
        reference_id = _clean_text(row.get('reference_id')) or default_reference_id
        snapshot_id = _clean_text(row.get('source_snapshot_id')) or default_snapshot_id
        if policy_id:
            policy_ids.add(policy_id)
        if role_policy_id:
            role_policy_ids.add(role_policy_id)
        if reference_id:
            reference_ids.add(reference_id)
        if snapshot_id:
            snapshot_ids.add(snapshot_id)

        assessment_status = _clean_text(row.get('assessment_status')) or 'unassessed'
        raw_id_pass = row.get('identity_translation_pass')
        identity_ok = (
            bool(raw_id_pass)
            if 'identity_translation_pass' in row
            and raw_id_pass is not None
            and not (isinstance(raw_id_pass, float) and math.isnan(raw_id_pass))
            else _clean_text(row.get('identity_status')) == 'resolved'
        )
        raw_is_target = row.get('is_target_candidate')
        has_is_target = (
            'is_target_candidate' in row
            and raw_is_target is not None
            and not (isinstance(raw_is_target, float) and math.isnan(raw_is_target))
        )
        if 'direct_target_candidate' in row and row.get('direct_target_candidate') is not None:
            direct_target = bool(row.get('direct_target_candidate'))
        elif has_is_target:
            direct_target = (category == 'CTA') and bool(raw_is_target)
        else:
            direct_target = (category == 'CTA') and (assessment_status == 'screened') and identity_ok

        raw_shared = _clean_text(row.get('shared_sequence'))
        if raw_shared:
            shared_sequence = raw_shared
        elif category == 'Unsafe':
            shared_sequence = 'exclude'
        elif direct_target or (
            category in {'CTA', 'Cancer Antigen only', 'Reproductive Antigen only', 'Other'}
            and assessment_status == 'screened'
            and identity_ok
        ):
            shared_sequence = 'allow'
        else:
            shared_sequence = 'review'

        raw_reasons = _parse_str_list(row.get('reasons'))
        decision_reason = _clean_text(row.get('decision_reason')) or '; '.join(raw_reasons)
        reasons = raw_reasons or tuple(
            part.strip() for part in decision_reason.split('|') if part.strip()
        )
        gene_ids = tuple(
            g.split('.')[0]
            for g in _parse_str_list(row.get('member_gene_ids') or row.get('gene_ids'))
        )
        published_nomination = _clean_bool(row.get('published_nomination'), default=False)
        normal_screen_pass = _clean_bool(
            row.get('normal_screen_pass'), default=(category != 'Unsafe')
        )
        is_cancer_antigen = _clean_bool(
            row.get('is_cancer_antigen'),
            default=(category in {'CTA', 'Cancer Antigen only'}),
        )
        entry = dict(
            entity_id=_clean_text(row.get('entity_id')),
            protein_group_label=_clean_text(row.get('protein_group_label') or row.get('label')),
            gene_ids=gene_ids,
            category=category,
            subtype=subtype,
            classification=classification,
            assessment_status=assessment_status,
            decision_reason=decision_reason,
            reasons=reasons,
            cta_tier=_clean_text(row.get('cta_tier')),
            direct_target_candidate=direct_target,
            shared_sequence=shared_sequence,
            policy_id=policy_id,
            role_policy_id=role_policy_id,
            reference_id=reference_id,
            source_snapshot_id=snapshot_id,
            published_nomination=published_nomination,
            nomination_source_ids=_parse_str_list(row.get('nomination_source_ids')),
            normal_screen_pass=normal_screen_pass,
            is_cancer_antigen=is_cancer_antigen,
            unsafe_reasons=_clean_text(row.get('Unsafe_reasons') or row.get('unsafe_reasons')),
            reproductive_origin_class=_clean_text(row.get('reproductive_origin_class')),
            home_tissue=_clean_text(row.get('home_tissue')),
            representative_sequence_sha256s=frozenset(
                _parse_str_list(row.get('representative_sequence_sha256s'))
            ),
            representative_transcripts=frozenset(
                _parse_str_list(row.get('representative_transcripts'))
            ),
        )
        for canonical in gene_ids:
            if published_nomination:
                published_nomination_gene_ids.add(canonical)
            prior = by_gene.get(canonical)
            if prior is None or _CATEGORY_PRIORITY.get(category, 3) > _CATEGORY_PRIORITY.get(prior['category'], 3):
                by_gene[canonical] = entry

    direct_cta_gene_ids = frozenset(
        gene_id for gene_id, entry in by_gene.items()
        if entry['category'] == 'CTA'
        and entry['direct_target_candidate']
        and entry['shared_sequence'] == 'allow'
    )
    return dict(
        species=species,
        selection_policy='cta_selection',
        policy_id=sorted(policy_ids)[0] if len(policy_ids) == 1 else ';'.join(sorted(policy_ids)),
        role_policy_id=sorted(role_policy_ids)[0] if len(role_policy_ids) == 1 else ';'.join(sorted(role_policy_ids)),
        reference_id=sorted(reference_ids)[0] if len(reference_ids) == 1 else ';'.join(sorted(reference_ids)),
        source_snapshot_id=sorted(snapshot_ids)[0] if len(snapshot_ids) == 1 else ';'.join(sorted(snapshot_ids)),
        oncoref_version=version('oncoref'),
        by_gene=by_gene,
        direct_cta_gene_ids=direct_cta_gene_ids,
        published_nomination_gene_ids=frozenset(published_nomination_gene_ids),
    )


def load_cta_selection(species='human'):
    """Load OncoRef's current versioned antigen selection catalog via ``oncoref.antigens``."""
    return _cached_antigens_catalog(species=species)


def load_target_selection(species='human'):
    """Load OncoRef's versioned target selection catalog via ``oncoref.antigens``."""
    return _cached_antigens_catalog(species=species)


def load_selection_index(policy='cta_selection', *, species='human'):
    """Return the versioned OncoRef selection catalog for a named current policy."""
    if policy == 'cta_selection':
        return load_cta_selection(species=species)
    if policy in TARGET_SELECTION_POLICIES:
        ts = load_target_selection(species=species)
        allowed = _allowed_target_selection_categories(policy)
        direct_ids = frozenset(
            gene_id for gene_id, entry in ts['by_gene'].items()
            if entry['category'] in allowed
        )
        return {
            **ts,
            'selection_policy': policy,
            'role_policy_id': '',
            'source_snapshot_id': ts.get('source_snapshot_id', ''),
            'direct_cta_gene_ids': direct_ids,
        }
    raise ValueError(
        f'Unknown CTA selection policy {policy!r}; expected one of {", ".join(CURRENT_SELECTION_POLICIES)}'
    )


def clear_cta_selection_caches():
    """Clear process-level caches for OncoRef CTA selection tables."""
    _cached_antigens_catalog.cache_clear()


def _effective_occurrence_role(occurrence, fallback_role, target_selection_index, allowed_categories):
    if target_selection_index is None:
        return occurrence.get('shared_sequence', fallback_role)
    gene_id = (occurrence.get('gene_id') or '').split('.')[0]
    entry = target_selection_index['by_gene'].get(gene_id) if gene_id else None
    if entry is None:
        return occurrence.get('shared_sequence', fallback_role)
    if entry['category'] == 'Unsafe':
        return 'exclude'
    if entry['category'] in allowed_categories:
        return 'allow'
    return 'review'


def _effective_record_role(record, target_selection_index, allowed_categories):
    if target_selection_index is None:
        return record['shared_sequence']
    occurrences = record.get('occurrences') or ()
    if not occurrences:
        return record['shared_sequence']
    return max(
        (_effective_occurrence_role(o, record['shared_sequence'], target_selection_index, allowed_categories)
         for o in occurrences),
        key=lambda role: _ROLE_ORDER.get(role, 0),
    )


def _record_sequence_sha256(record):
    return record.get('sequence_sha256') or hashlib.sha256(record['sequence'].encode()).hexdigest()


def load_bundle(path):
    from oncoref import sequence_bundle
    return sequence_bundle.load(None if path == 'current' else path)


def self_proteome_from_bundle(
    bundle=None,
    *,
    peptide_lengths=None,
    include='all',
    expected_id=None,
    require_current=True,
):
    """Build a :class:`topiary.SelfProteome` directly from an OncoRef sequence bundle.

    Parameters
    ----------
    bundle : SequenceBundle, str, Path, or None
        Loaded OncoRef sequence bundle, local bundle path, ``"current"``, or
        ``None`` for the active local OncoRef pin.
    peptide_lengths : iterable of int, optional
        Peptide lengths to index (defaults to ``topiary.DEFAULT_CLASS1_EPITOPE_LENGTHS``,
        i.e. ``(8, 9, 10, 11, 12)``).
    include : {"all", "exclude_and_review", "exclude"}, default "all"
        Which OncoRef occurrence roles to include in the index.
    expected_id : str, optional
        Expected OncoRef ``bundle_id`` pin.
    require_current : bool, default True
        Require the local OncoRef pin to be current when loading from disk.

    Returns
    -------
    topiary.SelfProteome
    """
    from topiary import DEFAULT_CLASS1_EPITOPE_LENGTHS, SelfProteome

    resolved = None if bundle == 'current' else bundle
    lengths = (
        DEFAULT_CLASS1_EPITOPE_LENGTHS
        if peptide_lengths is None
        else peptide_lengths
    )
    return SelfProteome.from_oncoref_bundle(
        resolved,
        peptide_lengths=lengths,
        include=include,
        expected_id=expected_id,
        require_current=require_current,
    )


def cta_fragments_from_bundle(
    bundle=None,
    *,
    expected_id=None,
    require_current=False,
    target_policy='direct_cta',
    include_roles=('allow',),
    expression=None,
    min_expression=None,
    allow_cohort_proxy=False,
    sample_name=None,
):
    """Extract CTA :class:`topiary.ProteinFragment` targets from an OncoRef bundle.

    Parameters
    ----------
    bundle : SequenceBundle, str, Path, or None
        Loaded OncoRef sequence bundle, local bundle path, ``"current"``, or
        ``None`` for the active local OncoRef pin.
    expected_id : str, optional
        Expected OncoRef ``bundle_id`` pin.
    require_current : bool, default False
        Require the local OncoRef pin to be current when loading from disk.
    target_policy : str, default "direct_cta"
        OncoRef target selection policy forwarded to Topiary
        (``"direct_cta"``, ``"cancer_antigen"``, ``"reproductive_antigen"``,
        or ``"allowed"``).
    include_roles : tuple of str, default ("allow",)
        Shared-sequence roles to include.
    expression : object, optional
        Patient gene expression lookup or mapping forwarded to Topiary.
    min_expression : float, optional
        Minimum gene expression threshold when ``expression`` is provided.
    allow_cohort_proxy : bool, default False
        Explicit opt-in required to gate with cohort proxy expression.
    sample_name : str, optional
        Optional sample label attached to returned fragments.

    Returns
    -------
    list[topiary.ProteinFragment]
    """
    from topiary import fragments_from_oncoref_bundle

    resolved = None if bundle == 'current' else bundle
    return fragments_from_oncoref_bundle(
        resolved,
        expected_id=expected_id,
        require_current=require_current,
        target_policy=target_policy,
        include_roles=include_roles,
        expression=expression,
        min_expression=min_expression,
        allow_cohort_proxy=allow_cohort_proxy,
        sample_name=sample_name,
    )


def bundle_scope(bundle):
    from .cta_reference_adapter import _reference_context
    from .input_scope import InputScope
    from orfdata.reference import species_name_for_taxon
    reference = bundle.manifest['reference']
    context = _reference_context(reference, species_name_for_taxon(reference['taxon_id']))
    return InputScope(host_taxon_id=context.taxon_id, reference_assembly=context.genome_build,
                      annotation='%s:%s' % (context.annotation_name, context.annotation_version))


def admit_expression(path, contract, policy, bundle, scope, *, target_policy=None,
                     target_selection_index=None):
    """Resolve current qualified representatives directly from the owner bundle."""
    from orfdata.reference import species_name_for_taxon
    from .cta_expression import (CTAExpressionDecision, CTAExpressionResult, CTASequenceAssessment,
                                 CTATargetExclusionPolicy, _expression_rows)
    from .input_scope import combine_scopes
    from .vaccine_antigen import (AminoAcidInterval, TargetableMask, TumorSpecificityAttestation,
                                 TumorSpecificityEvidence, VaccineAntigen)
    target_policy = validate_target_policy(target_policy)
    allowed_categories = _allowed_target_selection_categories(target_policy)
    ts = (target_selection_index if target_selection_index is not None else load_target_selection()) if allowed_categories else None
    reference = bundle_scope(bundle)
    combine_scopes(scope, reference, 'CTA sequence bundle')
    if contract.expression_unit != policy.expression_unit:
        raise ValueError('Expression input units do not match the CTA admission policy')
    annotation_name, annotation_version = reference.annotation.split(':', 1)
    expression = list(_expression_rows(path, contract))
    wanted = {feature for _, feature, _ in expression}
    by_feature = {}
    for record in bundle.records():
        for occurrence in record['occurrences']:
            key = occurrence.get('gene_id' if contract.measurement_level == 'gene' else 'transcript_id')
            if key and key.split('.')[0] in wanted:
                by_feature.setdefault(key.split('.')[0], []).append((record, occurrence))
    decisions = []
    for identifier, feature, value in expression:
        measured = value is not None and math.isfinite(value)
        candidates = by_feature.get(feature, [])
        if contract.measurement_level == 'transcript' and '.' in identifier:
            candidates = [(r, o) for r, o in candidates if o['transcript_id'] == identifier]
        if ts is None:
            allowed = [(r, o) for r, o in candidates if r['direct_target_candidate']
                       and o['direct_target_candidate'] and r['shared_sequence'] == 'allow']
            if not allowed:
                decisions.append(CTAExpressionDecision(identifier, float(value) if measured else None,
                    status='unsafe_reference' if any(r['shared_sequence'] == 'exclude' for r, _ in candidates)
                           else 'not_current_cta' if candidates else 'unresolved_reference'))
                continue
        else:
            allowed = []
            for r, o in candidates:
                gene_key = (o.get('gene_id') or '').split('.')[0]
                entry = ts['by_gene'].get(gene_key) if gene_key else None
                if entry is None or entry['category'] not in allowed_categories:
                    continue
                if _effective_record_role(r, ts, allowed_categories) != 'allow':
                    continue
                rep_shas = entry['representative_sequence_sha256s']
                is_rep = (
                    (_record_sequence_sha256(r) in rep_shas)
                    if rep_shas else (r['direct_target_candidate'] and o['direct_target_candidate'])
                )
                if is_rep or (r['direct_target_candidate'] and o['direct_target_candidate']):
                    allowed.append((r, o))
            if not allowed:
                first_occ = candidates[0][1] if candidates else {}
                gene_id = first_occ.get('gene_id') or (feature if contract.measurement_level == 'gene' else '')
                gene_name = first_occ.get('gene_name') or ''
                entry = ts['by_gene'].get(gene_id.split('.')[0]) if gene_id else None
                if not gene_name and entry is not None:
                    gene_name = entry.get('protein_group_label') or ''
                if ((entry is not None and entry['category'] == 'Unsafe')
                        or any(_effective_record_role(r, ts, allowed_categories) == 'exclude' for r, _ in candidates)):
                    status = 'unsafe_reference'
                elif entry is not None and entry['category'] == 'Other':
                    status = 'blocked_target_selection'
                elif candidates or entry is not None:
                    status = 'not_current_cta'
                else:
                    status = 'unresolved_reference'
                gene_identity = None
                if entry is not None:
                    gene_identity = dict(
                        canonical_gene_id=gene_id,
                        source_gene_id=gene_id,
                        status='target_selection',
                        target_selection_policy_id=ts['policy_id'],
                        target_selection_category=entry['category'],
                        target_selection_classification=entry['classification'],
                        target_selection_reason=entry['decision_reason'],
                    )
                decisions.append(CTAExpressionDecision(
                    identifier, float(value) if measured else None,
                    gene_id=gene_id, gene_name=gene_name,
                    status=status, gene_identity=gene_identity))
                continue
        groups = defaultdict(list)
        for record, occurrence in allowed:
            groups[(occurrence['gene_id'], record['sequence'])].append((record, occurrence))
        for (gene_id, sequence), origins in groups.items():
            record, occurrence = origins[0]
            transcripts = tuple(sorted({o['transcript_id'] for _, o in origins}))
            proteins = tuple(sorted({r['record_id'] for r, _ in origins}))
            sequence = record['sequence']
            # Qualified full representatives must span one contiguous valid
            # segment (no X/* interruptions). OncoRef>=1.67 AA21 bundles keep
            # selenocysteine (U) inside valid_segments; hold out non-AA20
            # representatives cleanly so AA20-only MHC predictors never fail.
            complete = (len(record['valid_segments']) == 1 and record['valid_segments'][0]['start'] == 0
                        and record['valid_segments'][0]['end'] == len(sequence))
            if not complete:
                raise ValueError('OncoRef allowed a representative with interrupted sequence')
            from .amino_acids import has_only_standard_amino_acids
            if not has_only_standard_amino_acids(sequence):
                decisions.append(CTAExpressionDecision(
                    identifier, float(value) if measured else None,
                    gene_id=gene_id, gene_name=occurrence.get('gene_name') or '',
                    transcript_id=';'.join(transcripts),
                    status='noncanonical_protein_sequence',
                ))
                continue
            admitted = measured and value >= policy.min_tumor_expression
            ts_entry = ts['by_gene'].get(gene_id.split('.')[0]) if ts is not None else None
            source_metadata = (('oncoref_sequence_bundle', bundle.identity),)
            if ts is not None and ts_entry is not None:
                source_metadata += (
                    ('oncoref_target_policy', target_policy),
                    ('oncoref_target_selection_policy_id', ts['policy_id']),
                    ('oncoref_target_selection_category', ts_entry['category']),
                    ('oncoref_target_selection_classification', ts_entry['classification']),
                )
                if ts_entry.get('decision_reason'):
                    source_metadata += (('oncoref_target_selection_reason', ts_entry['decision_reason']),)
            antigen = VaccineAntigen(kind='CTA', amino_acids=sequence,
                targetable_mask=TargetableMask((AminoAcidInterval(0, len(sequence)),)),
                gene_id=gene_id, gene_name=occurrence.get('gene_name') or '',
                transcript_ids=transcripts, protein_ids=proteins,
                species=species_name_for_taxon(reference.host_taxon_id),
                source_identifier=gene_id + ':' + (
                    identifier + ':' if contract.measurement_level == 'transcript' else ''
                ) + hashlib.sha256(sequence.encode()).hexdigest(),
                source_metadata=source_metadata,
                source_protein_completeness='complete',
                tumor_specificity=TumorSpecificityAttestation(
                    status='admitted' if admitted else 'held_out', evidence_kind='cta_expression',
                    evidence_source=('OncoRef target_selection representative and patient expression'
                                     if ts is not None else 'OncoRef current representative and patient expression'),
                    patient_specific=True, rationale_code='expressed_current_cta' if admitted else 'insufficient_tumor_expression',
                    evidence_records=(TumorSpecificityEvidence(evidence_kind='patient_expression',
                        evidence_source=contract.evidence_source, evidence_version=contract.evidence_version,
                        subject_id=identifier, sample_id=contract.sample_id, patient_specific=True,
                        numeric_value=float(value) if measured else None, unit=contract.expression_unit,
                        threshold=policy.min_tumor_expression, passed=admitted),)))
            assessment = CTASequenceAssessment(antigen, bundle.identity, record['record_id'], occurrence,
                equivalent_occurrences=tuple(dict(record_id=r['record_id'], **o) for r, o in origins))
            gene_identity = dict(canonical_gene_id=occurrence['gene_id'],
                                 source_gene_id=occurrence['gene_id'],
                                 status='verified_sequence_bundle')
            if ts is not None and ts_entry is not None:
                gene_identity.update(
                    target_selection_policy_id=ts['policy_id'],
                    target_selection_category=ts_entry['category'],
                    target_selection_classification=ts_entry['classification'],
                    target_selection_reason=ts_entry['decision_reason'],
                )
            decisions.append(CTAExpressionDecision(identifier, float(value) if measured else None,
                gene_id=occurrence['gene_id'], gene_name=antigen.gene_name,
                transcript_id=';'.join(transcripts), status='admitted' if admitted else 'held_out',
                assessment=assessment, gene_identity=gene_identity))
    target_reference = dict(bundle_id=bundle.identity, manifest=bundle.manifest, coverage=bundle.coverage)
    if target_policy is not None:
        target_reference['target_policy'] = target_policy
    if ts is not None:
        target_reference['target_selection'] = dict(
            policy_id=ts['policy_id'],
            reference_id=ts.get('reference_id', ''),
            oncoref_version=ts.get('oncoref_version', ''),
            allowed_categories=sorted(allowed_categories),
        )
    return CTAExpressionResult(contract, policy, CTATargetExclusionPolicy((), ()),
        file_sha256(path), reference.reference_assembly,
        annotation_name, annotation_version, tuple(decisions), target_reference=target_reference)


def peptide_containment(peptides, bundle, *, target_policy=None, target_selection_index=None):
    """Match all contiguous occurrences, preserving exclusion/review precedence."""
    import importlib

    ahocorasick = importlib.import_module("ahocorasick")

    target_policy = validate_target_policy(target_policy)
    allowed_categories = _allowed_target_selection_categories(target_policy)
    ts = (target_selection_index if target_selection_index is not None else load_target_selection()) if allowed_categories else None

    peptides = sorted(set(peptides))
    matches = {peptide: [] for peptide in peptides}
    if not peptides:
        return matches
    query = ahocorasick.Automaton()
    for peptide in peptides:
        query.add_word(peptide, peptide)
    query.make_automaton()
    for segment in bundle.segments(min_length=min(map(len, peptides))):
        role = segment['shared_sequence']
        occurrences = segment['occurrences']
        if ts is not None:
            occurrences = [
                {**occ, 'shared_sequence': _effective_occurrence_role(occ, role, ts, allowed_categories)}
                for occ in occurrences
            ]
            role = max((occ['shared_sequence'] for occ in occurrences), key=lambda r: _ROLE_ORDER.get(r, 0)) if occurrences else role
        for end, peptide in query.iter(segment['sequence']):
            matches[peptide].append(dict(
                record_id=segment['record_id'], role=role,
                start=segment['start'] + end + 1 - len(peptide), end=segment['start'] + end + 1,
                occurrences=occurrences))
    return matches


def targeting_evidence(epitope):
    return next((record for record in epitope.input_evidence if record.get('schema') == SCHEMA), None)


def recorded_bundle_ids(dataset):
    """Identify frozen CTA policies from evidence, without resolving live aliases."""
    identities = set()
    for epitope in dataset.epitopes:
        antigen = dataset.antigens.get(epitope.prediction_group_source)
        if antigen is not None and antigen.kind == 'CTA':
            evidence = targeting_evidence(epitope)
            identities.add(evidence['bundle_id'] if evidence else None)
    for antigen in dataset.antigens.values():
        if antigen.kind == 'CTA':
            identities.update(value for key, value in antigen.source_metadata
                              if key == 'oncoref_sequence_bundle')
    # Admission-only sources can have no retained predictions.
    for identity, evidence in dataset.selection.get('source_evidence', {}).items():
        if evidence.get('schema') == 'vaxrank.oncoref_target_reference.v1':
            identities.add(identity)
    return identities


def recorded_target_policies(dataset):
    """Identify frozen CTA target policies from saved evidence."""
    policies = set()
    for epitope in dataset.epitopes:
        antigen = dataset.antigens.get(epitope.prediction_group_source)
        if antigen is not None and antigen.kind == 'CTA':
            evidence = targeting_evidence(epitope)
            if evidence and evidence.get('target_policy'):
                policies.add(evidence['target_policy'])
    for antigen in dataset.antigens.values():
        if antigen.kind == 'CTA':
            policies.update(value for key, value in antigen.source_metadata
                            if key in ('oncoref_target_policy', 'oncoref_selection_policy'))
    for evidence in dataset.selection.get('source_evidence', {}).values():
        if not isinstance(evidence, dict):
            continue
        if evidence.get('schema') == 'vaxrank.oncoref_target_reference.v1' and evidence.get('target_policy'):
            policies.add(evidence['target_policy'])
        elif evidence.get('schema') == 'vaxrank.oncoref_cta_selection_reference.v1' and evidence.get('selection_policy'):
            policies.add(evidence['selection_policy'])
        elif isinstance(evidence.get('cta_expression_admission'), str):
            try:
                from .cta_expression import load_cta_expression_result
                adm = load_cta_expression_result(evidence['cta_expression_admission'])
                tref = getattr(adm, 'target_reference', None) or {}
                if tref.get('selection_policy'):
                    policies.add(tref['selection_policy'])
                elif tref.get('target_policy'):
                    policies.add(tref['target_policy'])
            except Exception:
                pass
    return policies


def matching_gene_summary(matches, roles=('exclude', 'review')):
    """Compact display only; exact protein occurrences stay in native evidence."""
    genes = defaultdict(set)
    for match in matches:
        if match['role'] in roles:
            for source in match['occurrences']:
                if source.get('shared_sequence', match['role']) in roles:
                    genes[source.get('gene_name') or source.get('gene_id') or '?'].add(match['record_id'])
    return '; '.join('%s (%d protein%s)' % (gene, len(records), '' if len(records) == 1 else 's')
                     for gene, records in sorted(genes.items()))


def _targeting_summary(epitopes, antigens, bundle_id):
    """Compact ranges of tested peptide starts, including unranked proteins."""
    sources = {}
    for epitope in epitopes:
        antigen = antigens[epitope.prediction_id]
        provenance = epitope.input_provenance.input_id if epitope.input_provenance else ''
        key = (provenance, antigen.gene_id or antigen.gene_name, antigen.amino_acids)
        summary, groups = sources.setdefault(key, (dict(
            schema='vaxrank.cta_targeting_summary.v1', gene=antigen.display_gene_name,
            gene_id=antigen.gene_id, identifier=antigen.source_identifier, identifiers=[],
            bundle_id=bundle_id), {}))
        if antigen.source_identifier not in summary['identifiers']:
            summary['identifiers'].append(antigen.source_identifier)
        evidence = targeting_evidence(epitope)
        starts, matches = groups.setdefault((len(epitope.sequence), evidence['status']), (set(), {}))
        starts.add(antigen.source_protein_offset + epitope.offset + 1)
        for match in evidence['matches']:
            matches[match['record_id']] = match
    for key, (summary, groups) in sources.items():
        rows = []
        for (length, status), (starts, matches) in sorted(groups.items()):
            ranges = []
            for position in sorted(starts):
                if ranges and position == ranges[-1][1] + 1:
                    ranges[-1][1] = position
                else:
                    ranges.append([position, position])
            rows.append(dict(length=length, status=status, count=len(starts),
                starts=', '.join(str(a) if a == b else '%d–%d' % (a, b) for a, b in ranges),
                matches=matching_gene_summary(matches.values(),
                    roles=('exclude',) if status == 'excluded' else ('review',))))
        summary['rows'] = rows
        identity = 'cta-targeting:' + hashlib.sha256(repr((bundle_id, key)).encode()).hexdigest()
        yield identity, summary


def apply_cta_targeting(dataset, bundle, *, target_policy=None, target_selection_index=None):
    """Attach shared targeting decisions before ranking; native replay is offline.

    Source admission remains separate. A peptide can be targeted only if it has
    a qualified allowed occurrence and no exclusion or unresolved occurrence.
    This is exact containment, not a near-self or clinical safety model.
    """
    target_policy = validate_target_policy(target_policy)
    allowed_categories = _allowed_target_selection_categories(target_policy)
    ts = (target_selection_index if target_selection_index is not None else load_target_selection()) if allowed_categories else None

    cta = [epitope for epitope in dataset.epitopes
           if dataset.antigens[epitope.prediction_id].kind == 'CTA']
    if not cta:
        return
    manifest = bundle.manifest
    reference = manifest['reference']
    from .input_scope import combine_scopes
    reference_scope = bundle_scope(bundle)
    for provenance in dataset.provenance:
        combine_scopes(provenance.scope, reference_scope, 'OncoRef sequence bundle')
    matches = peptide_containment(
        (e.sequence for e in cta), bundle,
        target_policy=target_policy, target_selection_index=ts,
    )
    updated = {}
    for epitope in cta:
        occurrences = matches[epitope.sequence]
        roles = {m['role'] for m in occurrences}
        status = ('excluded' if 'exclude' in roles else 'review' if 'review' in roles
                  else 'eligible' if 'allow' in roles else 'unassessed')
        evidence = dict(schema=SCHEMA, peptide=epitope.sequence, status=status,
                        bundle_id=bundle.identity, matches=occurrences)
        if target_policy is not None:
            evidence['target_policy'] = target_policy
        if ts is not None:
            evidence['target_selection_policy_id'] = ts['policy_id']
        antigen = dataset.antigens[epitope.prediction_id]
        sources = []
        for match in occurrences:
            if match['role'] != 'exclude':
                continue
            for index, source in enumerate(match['occurrences']):
                if source.get('gene_id') and source.get('shared_sequence', 'exclude') == 'exclude':
                    sources.append(SelfReferenceSource(gene_id=source['gene_id'],
                        gene_name=source.get('gene_name') or '', transcript_id=source.get('transcript_id') or '',
                        protein_id=source.get('protein_id') or match['record_id'],
                        reference_entry=match['record_id'], reference_occurrence=index))
        updated[epitope.prediction_id] = replace(epitope,
            occurs_in_reference=bool(occurrences),
            occurs_in_non_CTA_reference=status == 'excluded',
            overlaps_targetable=(antigen.interval_is_targetable(
                epitope.offset, epitope.offset + len(epitope.sequence)) and status == 'eligible'),
            self_reference_match=SelfReferenceMatch(epitope.sequence, status == 'excluded', antigen.kind,
                sources=tuple(dict.fromkeys(sources)), source_provenance_complete=True,
                reference_sha256=bundle.identity, genome_release=reference.get('reference_id', '')),
            input_evidence=tuple(r for r in epitope.input_evidence if r.get('schema') != SCHEMA) + (evidence,))
    dataset.epitopes = tuple(updated.get(e.prediction_id, e) for e in dataset.epitopes)
    reference_record = dict(
        schema='vaxrank.oncoref_target_reference.v1', manifest=manifest, coverage=bundle.coverage)
    if target_policy is not None:
        reference_record['target_policy'] = target_policy
    if ts is not None:
        reference_record['target_selection'] = dict(
            policy_id=ts['policy_id'],
            reference_id=ts.get('reference_id', ''),
            oncoref_version=ts.get('oncoref_version', ''),
            allowed_categories=sorted(allowed_categories),
        )
    dataset.selection.setdefault('source_evidence', {})[bundle.identity] = reference_record
    dataset.selection['source_evidence'].update(_targeting_summary(updated.values(), dataset.antigens, bundle.identity))
    dataset.result.df['cta_target_status'] = dataset.result.df.prediction_id.map(
        {key: targeting_evidence(e)['status'] for key, e in updated.items()})
    dataset.result.df['cta_target_reference'] = dataset.result.df.prediction_id.map(
        {key: bundle.identity for key in updated})
    for field in ('occurs_in_reference', 'occurs_in_non_CTA_reference'):
        values = dataset.result.df.prediction_id.map({key: getattr(e, field) for key, e in updated.items()})
        dataset.result.df[field] = values.where(values.notna(), dataset.result.df.get(field))
