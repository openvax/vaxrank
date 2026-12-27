"""Read installed Hitlist observations without acquiring or rebuilding data."""

import hashlib
from importlib.metadata import version
import json
from typing import Any, cast

import pandas as pd
from mhcgnomes import parse

from .allele_validation import parse_prediction_allele
from .ms_evidence import mhc_species_compatible


def capture_local_hitlist_evidence(sequences, alleles):
    """Capture exact MS queries, or why the local data could not be queried.

    Only current indexes are queried. Unavailable data are not negative
    observations. Captured rows retain Hitlist's source/assay context; this
    does not infer CTA specificity or donor-resolved tissue exclusions.
    """
    from hitlist.dataset import dataset_path, dataset_snapshot
    from hitlist.observations import (
        load_ms_observations, observations_cache_is_current, observations_path,
    )

    peptides = sorted(set(sequences))
    species = sorted({cast(Any, parse(parse_prediction_allele(allele),
                                      infer_class2_pairing=False)).species.name for allele in alleles if allele})
    species_observations: dict[str, Any] = {}
    evidence: dict[str, Any] = dict(
        schema_version=1, hitlist_version=version('hitlist'),
        query=dict(peptides=peptides, mhc_species=species),
        status='not_installed', species_observations=species_observations)
    if not peptides or not species:
        evidence['status'] = 'no_candidates'
        return evidence
    with dataset_snapshot() as directory:
        evidence['data_directory'] = str(directory)
        path = observations_path()
        if not path.exists():
            return evidence
        current = observations_cache_is_current()
        if current is not True:
            evidence['status'] = 'stale' if current is False else 'unverifiable'
            return evidence
        metadata_path = dataset_path('observations_meta.json')
        metadata = metadata_path.read_bytes()
        samples_path = dataset_path('samples.parquet')
        has_samples = samples_path.exists()
        samples_before = samples_path.stat() if has_samples else None
        before = path.stat()
        if has_samples:
            from hitlist.bundle_tables import attach_sample_context
        all_obs = load_ms_observations(peptide=peptides)
        if has_samples and not all_obs.empty:
            all_obs = attach_sample_context(all_obs, compute_if_missing=False)
        for name in species:
            if 'mhc_species' in all_obs.columns and not all_obs.empty:
                compat_by_value: dict[Any, bool] = {}
                for val in all_obs['mhc_species'].dropna().unique():
                    compat_by_value[val] = mhc_species_compatible(str(val), name)
                mask = all_obs['mhc_species'].map(compat_by_value).fillna(False).astype(bool)
                frame = all_obs.loc[mask]
            else:
                frame = all_obs
            evidence['species_observations'][name] = dict(
                columns=list(frame.columns), rows=json.loads(frame.to_json(orient='records') or '[]'))
        after = path.stat()
        samples_after = samples_path.stat() if has_samples and samples_path.exists() else None
        if (metadata != metadata_path.read_bytes()
                or (before.st_ino, before.st_size, before.st_mtime_ns)
                != (after.st_ino, after.st_size, after.st_mtime_ns)
                or (
                    has_samples
                    and (
                        samples_after is None
                        or samples_before is None
                        or (samples_before.st_ino, samples_before.st_size, samples_before.st_mtime_ns)
                        != (samples_after.st_ino, samples_after.st_size, samples_after.st_mtime_ns)
                    )
                )
                or observations_cache_is_current() is not True):
            raise ValueError('Hitlist data changed during evidence capture; retry with a stable dataset')
        evidence.update(
            status='captured',
            index_metadata=json.loads(metadata),
            index_metadata_sha256=hashlib.sha256(metadata).hexdigest(),
            samples_context_attached=has_samples,
        )
    return evidence


def hitlist_annotations(sequences, bundle, alleles=None, *, local_evidence=None):
    """Exact public observations; an unqueried sequence has unknown support."""
    columns = ('hitlist_ms_observations', 'hitlist_cta_specific', 'hitlist_avoid_sequence',
               'hitlist_tissue_review_required', 'hitlist_essential_tissue_donors')
    peptides_artifact = bundle['artifacts'].get('peptides.parquet', {}) if bundle else {}
    peptides_cols = set(peptides_artifact.get('columns', ()))
    summaries = ({row['peptide']: row for row in peptides_artifact.get('rows', ())}
                 if bundle else {})
    source_fields = ('n_ms_observations', 'cta_specific', 'avoid_sequence',
                     'tissue_review_required', 'n_essential_tissue_donors')
    optional_policy_fields = tuple(
        (dest, src)
        for dest, src in (
            ('hitlist_policy_unsafe_match', 'has_policy_unsafe_match'),
            ('hitlist_policy_categories', 'policy_categories'),
            ('hitlist_avoid_reasons', 'avoid_reasons'),
        )
        if src in peptides_cols
    )
    from mhcgnomes import ParseError, parse
    from .allele_validation import parse_prediction_allele
    observations = {}
    if bundle:
        for row in bundle['artifacts'].get('presentation.parquet', {}).get('rows', []):
            observations.setdefault(row['peptide'], []).append(row)
    local_observations: dict[str, list[tuple[str, dict[str, Any]]]] = {}
    queried_peptides, queried_species, species_by_allele = set(), set(), {}
    if local_evidence and local_evidence['status'] == 'captured':
        queried_peptides = set(local_evidence['query']['peptides'])
        queried_species = set(local_evidence['query']['mhc_species'])
        for sp_key, table in local_evidence['species_observations'].items():
            for record in table['rows']:
                pep = record.get('peptide') or record.get('peptide_sequence')
                if not pep:
                    continue
                rec_species = str(record.get('mhc_species') or sp_key or '').strip()
                local_observations.setdefault(pep, []).append((rec_species, record))
    rows = []
    for sequence, allele in zip(sequences, alleles if alleles is not None else [''] * len(sequences)):
        allele = parse_prediction_allele(allele) if allele else ''
        summary = summaries.get(sequence)
        measured = observations.get(sequence, ())
        if not bundle and local_evidence and local_evidence['status'] == 'captured' and allele:
            if allele not in species_by_allele:
                species_by_allele[allele] = cast(Any, parse(allele, infer_class2_pairing=False)).species.name
            species = species_by_allele[allele]
            if sequence in queried_peptides and any(
                mhc_species_compatible(qsp, species) for qsp in queried_species
            ):
                measured = [
                    rec
                    for rec_sp, rec in local_observations.get(sequence, ())
                    if mhc_species_compatible(rec_sp, species)
                ]
                summary = dict(n_ms_observations=len(measured))
        row = dict(zip(columns, (summary.get(k) if summary is not None else None
                                 for k in source_fields)))
        for dest, src in optional_policy_fields:
            row[dest] = summary.get(src) if summary is not None else None
        row['hitlist_query_status'] = 'captured' if summary is not None else 'unqueried'
        counts = dict(hitlist_ms_monoallelic=0, hitlist_ms_experimental_restriction=0,
                      hitlist_ms_predicted_restriction=0, hitlist_ms_donor_hla_candidate=0,
                      hitlist_ms_coarse_or_untyped=0, hitlist_ms_unknown_restriction_evidence=0)
        for observation in measured:
            raw_restriction = (
                observation.get('peptide_mhc_restriction')
                or observation.get('mhc_restriction')
                or observation.get('reported_mhc')
                or observation.get('tested_mhc')
                or ''
            )
            try:
                restriction = parse_prediction_allele(raw_restriction)
            except (ParseError, TypeError, ValueError):
                restriction = None  # Coarse/untyped restriction remains in captured raw evidence.
            evidence = observation.get('restriction_evidence')
            counts['hitlist_ms_coarse_or_untyped'] += int(restriction is None)
            counts['hitlist_ms_unknown_restriction_evidence'] += int(evidence not in {'monoallelic', 'experimental', 'predicted'})
            if restriction == allele:
                key = {'monoallelic': 'hitlist_ms_monoallelic',
                       'experimental': 'hitlist_ms_experimental_restriction',
                       'predicted': 'hitlist_ms_predicted_restriction'}.get(evidence)
                if key:
                    counts[key] += 1
            raw_candidates: Any = None
            provenance = observation.get('mhc_allele_provenance')
            if observation.get('cellular_mhc_genotype') is not None:
                raw_candidates = observation.get('cellular_mhc_genotype')
            elif provenance in {'sample_allele_match', 'sample_locus_match', 'reviewed_arm_genotype'}:
                raw_candidates = observation.get('mhc_allele_set')
            elif observation.get('candidate_mhc_set') is not None and provenance != 'restriction':
                raw_candidates = observation.get('candidate_mhc_set')
            if raw_candidates is not None:
                if isinstance(raw_candidates, str):
                    stripped = raw_candidates.strip()
                    if not stripped:
                        candidate_tokens: list[Any] = []
                    elif stripped.startswith('['):
                        candidate_tokens = json.loads(stripped)
                    else:
                        candidate_tokens = stripped.split(';')
                else:
                    candidate_tokens = list(raw_candidates)
                canonical_candidates = set()
                for token in candidate_tokens:
                    tok = str(token or '').strip()
                    if not tok:
                        continue
                    try:
                        canonical_candidates.add(parse_prediction_allele(tok))
                    except (ParseError, TypeError, ValueError):
                        canonical_candidates.add(tok)
                counts['hitlist_ms_donor_hla_candidate'] += int(allele in canonical_candidates)
        row.update({k: v if summary is not None else None for k, v in counts.items()})
        rows.append(row)
    return pd.DataFrame(rows)



def annotate_hitlist_frame(frame, evidence):
    """Annotate exact rows in place without changing their index or identities."""
    annotations = hitlist_annotations(
        frame.peptide.tolist(), None, frame.allele.fillna('').tolist(),
        local_evidence=evidence)
    for name in annotations:
        frame[name] = annotations[name].to_numpy()


class LocalHitlistLookup:
    """Capture local queries before scoring and retain them for native export.

    Each query keeps its own peptide/species scope, including unavailable data.
    Previously annotated rows (including unknown results) are frozen on replay.
    """

    def __init__(self):
        self.queries = []

    def __call__(self, frame):
        missing = (frame.hitlist_query_status.isna() if 'hitlist_query_status' in frame
                   else pd.Series(True, index=frame.index))
        if not missing.any():
            return
        rows = frame.loc[missing].copy()
        evidence = capture_local_hitlist_evidence(rows.peptide, rows.allele.fillna(''))
        previous = next((q for q in self.queries if q['status'] != 'no_candidates'), None)
        if previous is not None and evidence['status'] != 'no_candidates':
            identity = ('status', 'hitlist_version', 'data_directory', 'index_metadata_sha256')
            if any(evidence.get(key) != previous.get(key) for key in identity):
                raise ValueError('Hitlist data changed between queries; retry with a stable dataset')
        annotate_hitlist_frame(rows, evidence)
        for name in rows:
            if name.startswith('hitlist_'):
                # Assign positionally: Topiary frames need not have a RangeIndex.
                if name not in frame:
                    frame[name] = rows[name].reindex(frame.index)
                else:
                    frame[name] = frame[name].astype(object)
                    frame.loc[missing, name] = rows[name].to_numpy()
        self.queries.append(evidence)

    def annotate_captured(self, frame):
        """Restore annotations on exported predictions without querying Hitlist."""
        species = frame.allele.fillna('').map(
            lambda allele: cast(Any, parse(parse_prediction_allele(allele),
                                           infer_class2_pairing=False)).species.name if allele else '')
        for evidence in self.queries:
            query = evidence['query']
            q_species = list(query.get('mhc_species') or ())
            species_match = species.map(
                lambda sp, _qsp=q_species: (
                    sp == '' or any(mhc_species_compatible(sp, q) for q in _qsp)
                )
            )
            selected = frame.peptide.isin(query['peptides']) & species_match
            rows = frame.loc[selected].copy()
            if rows.empty:
                continue
            annotate_hitlist_frame(rows, evidence)
            for name in rows:
                if name.startswith('hitlist_'):
                    if name not in frame:
                        frame[name] = rows[name].reindex(frame.index)
                    else:
                        frame[name] = frame[name].astype(object)
                        frame.loc[selected, name] = rows[name].to_numpy()


def annotate_hitlist_reports(reports, ms_config=None):
    """Enrich input rows after occurrence adaptation and preserve source capture."""
    from dataclasses import replace
    from topiary import TopiaryResult

    updated, evidence = [], {}
    for report in reports:
        dataset = report.dataset
        frame = (dataset.result.long_df if dataset is not None
                 else report.report_df.attrs['topiary_df']).copy()
        scoring = dataset.scoring_frame() if dataset is not None else frame.copy()
        sources = pd.Series(report.input_provenance.input_id, index=scoring.index)
        if dataset is not None:
            by_candidate = {e.prediction_group_source: e.input_provenance.input_id
                            for e in report.epitopes if e.input_provenance is not None}
            sources = scoring.prediction_id.map(by_candidate).fillna(sources)
        # Generalized observations retain their original restriction in the
        # raw table; lookup facets use the candidate allele used by the scorer.
        captured = annotate_hitlist_sources(scoring, sources, ms_config=ms_config)
        if not captured:
            updated.append(report)
            continue
        for identity, queries in captured.items():
            evidence.setdefault(identity, {'hitlist_local_queries': []})['hitlist_local_queries'].extend(queries)
        for name in scoring:
            if name.startswith('hitlist_'):
                frame[name] = scoring[name].to_numpy()
        if dataset is not None:
            dataset = replace(dataset, result=TopiaryResult(frame, metadata=dataset.result.metadata))
            display = dataset.report_frame()
            display.attrs.update(report.report_df.attrs)
            display.attrs['topiary_df'] = dataset.scoring_frame()
        else:
            display = report.report_df.copy()
            columns = [name for name in frame if name.startswith('hitlist_')]
            values = frame[['prediction_id', 'peptide', 'allele', *columns]].drop_duplicates()
            values = values.rename(columns={'prediction_id': 'Prediction identity',
                'peptide': 'Mutant peptide sequence', 'allele': 'Allele'})
            display = display.drop(columns=columns, errors='ignore').merge(values,
                on=['Prediction identity', 'Mutant peptide sequence', 'Allele'],
                how='left', validate='many_to_one')
            display.attrs['topiary_df'] = frame
        updated.append(replace(report, dataset=dataset, report_df=display))
    return updated, evidence


def annotate_hitlist_sources(frame, sources, ms_config=None):
    """Capture missing annotations separately for each retained source identity."""
    captured = {}
    for identity in sources.unique():
        selected = sources.eq(identity)
        rows = frame.loc[selected].copy()
        if ms_config is not None:
            from .ms_lookup import MSLookup
            lookup = MSLookup(ms_config)
        else:
            lookup = LocalHitlistLookup()
        lookup(rows)
        if not lookup.queries:
            continue
        for name in rows:
            if name.startswith('hitlist_'):
                if name not in frame:
                    frame[name] = rows[name].reindex(frame.index)
                else:
                    frame[name] = frame[name].astype(object)
                    frame.loc[selected, name] = rows[name].to_numpy()
        captured[identity] = lookup.queries
    return captured
