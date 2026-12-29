"""Combine external reports and select historical or fresh prediction evidence.

The candidate set is the reported peptide occurrences, not all windows in the
source proteins. Source identities and biological admission stay with the
readers; mhctools supplies new predictions and Topiary supplies scoring.
"""
from collections import defaultdict
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
from functools import partial

import pandas as pd

from .epitope_dsl import attach_per_allele_scores
from .epitope_io import (
    annotate_credited_alleles, attach_source_annotations, neoepitope_core_row,
    normalize_hla_allele, read_lens_report, read_pvacseq_report, save_predictions,
)
from .external_report import ExternalRecord
from .epitope_dataset import (
    EpitopeDataset,
    filter_epitopes_to_representatives,
    read_epitope_report,
)
from .file_digest import file_sha256
from .input_scope import (
    InputProvenance, SHARED_FIELDS, SPECIES_FIELDS, combine_scopes, normalize_alleles, provenance_columns,
    read_input_manifest, report_declarations, resolve_input_genome, scope_from_mapping, scope_dict,
    validate_input_scopes,
)


def _exacto_identity(path, options):
    contents = {'table': file_sha256(path)}
    contents.update({name: file_sha256(options[name])
                     for name in ('primary_structures', 'transcript_read_support') if name in options})
    return 'exacto:' + hashlib.sha256(json.dumps(contents, sort_keys=True).encode()).hexdigest()


def read_exacto_report(path, *, scope_declarations=None, **_):
    """Use Topiary's native Exacto reader and cohabiting ExternalSource fragments."""
    from topiary import load_external_source, read_exacto
    from .external_report import ExternalReport
    declarations = dict(scope_declarations or {})
    options = declarations.pop('exacto', {})
    scope = scope_from_mapping(declarations, str(path))
    if not scope.sample_id:
        raise ValueError('Native Exacto inputs require an explicit sample_id in --input-manifest')
    result = read_exacto(path, sample_name=scope.sample_id, reference_name=scope.reference_assembly,
                        library_id=scope.library_id, **options)
    source = load_external_source(
        path,
        format='exacto',
        sample_name=scope.sample_id,
        reference_name=scope.reference_assembly,
        library_id=scope.library_id,
        **options,
    )
    # These coordinates/context are producer-supplied only with the companion
    # primary structure. Preserve unknown source coordinates in the table.
    result.df['peptide_offset'] = result.df.peptide_start
    result.df['source_sequence'] = result.df.sequence.where(result.df.peptide_start.notna(), None)
    label = _exacto_identity(path, options) + ':' + hashlib.sha256(
        json.dumps(scope_dict(scope), sort_keys=True).encode()).hexdigest()
    dataset = EpitopeDataset.from_topiary(result, label=label)
    return ExternalReport(
        'exacto',
        str(path),
        report_df=dataset.report_frame(),
        epitopes=dataset.epitopes,
        dataset=dataset,
        external_source=source,
        fragments=tuple(source.fragments),
    )


READERS = {
    "lens": read_lens_report, "pvacseq": read_pvacseq_report,
    "topiary": partial(read_epitope_report, source_format="topiary"),
    "epitopes": partial(read_epitope_report, source_format="epitopes"),
    "exacto": read_exacto_report,
}
INPUT_FORMATS = (*READERS, 'antigens', 'cta_expression', 'isovar', 'fusions')
SEQUENCE_FORMATS = ('antigens', 'cta_expression', 'isovar', 'fusions')

# Map Topiary's canonical ExternalSource policies (keep / augment / rescore)
# onto Vaxrank's internal prediction modes (input / additive / fresh) so both
# vocabularies work uniformly across CLI and Python APIs (#1089).
_TOPIARY_POLICY_TO_MODE = {
    'keep': 'input',
    'augment': 'additive',
    'rescore': 'fresh',
    'input': 'input',
    'additive': 'additive',
    'fresh': 'fresh',
}
_MODE_TO_TOPIARY_POLICY = {
    'input': 'keep',
    'additive': 'augment',
    'fresh': 'rescore',
}


def normalize_external_prediction_mode(mode):
    """Normalize a Vaxrank mode or Topiary ExternalSource policy name."""
    normalized = _TOPIARY_POLICY_TO_MODE.get(str(mode or 'input').strip().lower())
    if normalized is None:
        raise ValueError(
            "Prediction mode must be input/keep, fresh/rescore or additive/augment"
        )
    return normalized


def detect_external_input_format(path):
    """Auto-detect the input format of *path* across external reports and sequence files.

    Recognizes:
    - Vaxrank native epitope evidence TSV/CSV (enriched ``vaxrank.epitope_dataset.v1``
      and legacy flat native tables, ``"epitopes"``)
    - Vaxrank native antigen JSON (``"antigens"``)
    - Isovar candidate-set / request JSON (``"isovar"``)
    - LENS, pVACseq, Exacto, and Topiary prediction tables via
      :func:`topiary.detect_external_source_format`
    - Arriba, STAR-Fusion, generic / pVACfuse / INTEGRATE TSVs, and Isovar
      fusion JSON via :func:`topiary.detect_fusion_format` (``"fusions"``)
    """
    import csv
    import gzip
    from topiary import detect_external_source_format, detect_fusion_format
    from .antigen_input import ANTIGEN_DATASET_SCHEMA
    from .epitope_dataset import DATASET_SCHEMA
    from .epitope_io import NATIVE_EPITOPE_COLUMN
    from .isovar_antigens import is_isovar_result_document
    from .isovar_input import ISOVAR_INPUT_SCHEMA
    from .text_io import DATASET_METADATA, DATASET_METADATA_V2, PARQUET_MAGIC

    file_path = Path(path)
    if not file_path.is_file():
        raise ValueError(f"Input file not found: {path}")

    with file_path.open('rb') as raw_fh:
        magic4 = raw_fh.read(4)
    if magic4 == PARQUET_MAGIC:
        import pyarrow.parquet as pq

        schema_meta = pq.read_schema(file_path).metadata or {}
        raw_meta: bytes | None = None
        if b"topiary_metadata_zstd" in schema_meta:
            import pyarrow as pa

            with pa.CompressedInputStream(
                pa.BufferReader(schema_meta[b"topiary_metadata_zstd"]), "zstd"
            ) as comp:
                raw_meta = comp.read()
        elif b"topiary_metadata" in schema_meta:
            raw_meta = schema_meta[b"topiary_metadata"]
        if raw_meta is not None:
            meta_obj = json.loads(raw_meta.decode("utf-8"))
            extra = meta_obj.get("extra") if isinstance(meta_obj, dict) else None
            if isinstance(extra, dict) and (
                DATASET_METADATA_V2 in extra or DATASET_METADATA in extra
            ):
                return 'epitopes'
            return 'topiary'
        raise ValueError(
            f"Could not detect Parquet input format for {path}: missing Topiary/Vaxrank schema metadata."
        )

    is_gz = magic4[:2] == b'\x1f\x8b'
    opener = gzip.open if is_gz else open

    header_line = ''
    prefix_limit = 4096
    with opener(file_path, 'rt', encoding='utf-8', errors='replace') as fh:
        first_line = fh.readline(prefix_limit)
        stripped_first = first_line.lstrip()
        if stripped_first.startswith(('{', '[')):
            full_text = first_line + fh.read()
            try:
                doc = json.loads(full_text)
            except json.JSONDecodeError:
                doc = None
            if isinstance(doc, dict):
                schema = doc.get('schema')
                if schema == ANTIGEN_DATASET_SCHEMA:
                    return 'antigens'
                if schema == ISOVAR_INPUT_SCHEMA or is_isovar_result_document(doc):
                    return 'isovar'
            try:
                detect_fusion_format(file_path)
                return 'fusions'
            except ValueError:
                pass
            raise ValueError(
                f"Could not detect JSON input format for {path}; expected "
                f"{ANTIGEN_DATASET_SCHEMA}, {ISOVAR_INPUT_SCHEMA}, Isovar result, or fusion JSON."
            )

        line = first_line
        v2_marker = f"#{DATASET_METADATA_V2}="
        while line:
            if line.startswith('#'):
                if v2_marker in line or DATASET_SCHEMA in line:
                    return 'epitopes'
                # Drain very long '#' metadata lines in bounded chunks rather than
                # buffering multi-GB JSON headers just to inspect format (#1331).
                if not line.endswith('\n'):
                    overlap = max(len(DATASET_SCHEMA), len(v2_marker))
                    tail = line[-overlap:]
                    while True:
                        chunk = fh.readline(65536)
                        if not chunk:
                            break
                        window = tail + chunk
                        if v2_marker in window or DATASET_SCHEMA in window:
                            return 'epitopes'
                        if chunk.endswith('\n'):
                            break
                        tail = chunk[-overlap:]
                line = fh.readline(prefix_limit)
                continue
            if not line.endswith('\n'):
                line += fh.readline()
            header_line = line.strip()
            break

    header_cols: set[str] = set()
    if header_line:
        sep = '\t' if '\t' in header_line else ','
        header_cols = {col.strip() for col in next(csv.reader([header_line], delimiter=sep))}
        if NATIVE_EPITOPE_COLUMN in header_cols:
            return 'epitopes'
        if (
            'allele' in header_cols
            and 'peptide_sequence' in header_cols
            and bool(header_cols & {
                'overlaps_mutation', 'overlaps_targetable', 'occurs_in_reference',
                'source_class', 'prediction_kind', 'ic50',
            })
        ):
            return 'epitopes'

    try:
        return detect_external_source_format(file_path)
    except ValueError as ext_error:
        # Never misclassify MHC prediction tables as generic fusion tables.
        lower_cols = {c.lower() for c in header_cols}
        if not (lower_cols & {'allele', 'prediction_id', 'ic50', 'percentile_rank'}):
            try:
                detect_fusion_format(file_path)
                return 'fusions'
            except ValueError:
                pass
        raise ValueError(
            f"Could not detect input format for {path}: {ext_error}"
        ) from ext_error


def read_external_report(
    path,
    *,
    source_format=None,
    epitope_config=None,
    score_epitopes=True,
    scope_declarations=None,
):
    """Load a LENS, pVACseq, Exacto, Topiary, or Vaxrank report via one entry point.

    When ``source_format`` is omitted, format auto-detection delegates to
    :func:`detect_external_input_format` (handling Vaxrank native epitopes,
    LENS, pVACseq, Exacto, and Topiary tables uniformly).
    """
    fmt = source_format or detect_external_input_format(path)
    if fmt not in READERS:
        raise ValueError(f"Unsupported external report format: {fmt!r}")
    kwargs = {'score_epitopes': score_epitopes}
    if fmt in ('lens', 'pvacseq'):
        kwargs['epitope_config'] = epitope_config
    if fmt in ('topiary', 'exacto'):
        kwargs['scope_declarations'] = scope_declarations
    return READERS[fmt](path, **kwargs)


def _has_cta_cli_options(args):
    cta_attrs = (
        'cta_expression_level', 'cta_id_column', 'cta_value_column',
        'cta_expression_unit', 'cta_sample_id', 'cta_expression_source',
        'cta_expression_version', 'cta_expression_assay', 'cta_min_expression',
        'hitlist_evidence_bundle', 'output_cta_admission',
    )
    return any(getattr(args, name, None) is not None for name in cta_attrs)


def cta_gene_expression_path(args):
    """Return the standalone CTA expression table path if ``--gene-expression`` targets CTAs."""
    gene_expr = getattr(args, 'gene_expression', None)
    if not gene_expr:
        return None
    has_direct = any(
        getattr(args, name, None)
        for name in ('vcf', 'maf', 'variant', 'json_variants', 'bam')
    )
    has_other_seq = bool(getattr(args, 'fusions', None))
    if _has_cta_cli_options(args):
        return gene_expr
    if not has_direct and not has_other_seq:
        return gene_expr
    return None


def external_inputs(args):
    """Return ordered, validated (format, path) pairs from CLI arguments."""
    return [(fmt, path) for fmt, path, _ in external_input_specs(args)]


def external_input_specs(args):
    """Resolve a manifest or the harmonized external/sequence input flags."""
    from .input_scope import species_scope_from_args, with_species_declarations
    species_scope = species_scope_from_args(args)
    inputs = []
    if getattr(args, 'input_antigens', None):
        raw_antigens = args.input_antigens
        for p in ([raw_antigens] if isinstance(raw_antigens, str) else raw_antigens):
            inputs.append(('antigens', p))
    if getattr(args, 'input_isovar', None):
        raw_isovar = args.input_isovar
        for p in ([raw_isovar] if isinstance(raw_isovar, str) else raw_isovar):
            inputs.append(('isovar', p))
    if getattr(args, 'fusions', None):
        raw_fusions = args.fusions
        for p in ([raw_fusions] if isinstance(raw_fusions, str) else raw_fusions):
            inputs.append(('fusions', p))
    cta_expr_path = cta_gene_expression_path(args)
    if cta_expr_path:
        inputs.append(('cta_expression', cta_expr_path))
    for value in getattr(args, 'external_input', None) or ():
        fmt, sep, path = value.partition('=')
        if not sep:
            # Bare path: auto-detect LENS, pVACseq, Exacto, Topiary, native epitopes, fusions, etc.
            candidate = Path(value)
            if not candidate.is_file():
                raise ValueError("--external-input requires a valid file path or " + ", ".join(fmt + "=PATH" for fmt in INPUT_FORMATS))
            fmt, path = detect_external_input_format(candidate), value
        elif fmt == 'auto' and path:
            fmt = detect_external_input_format(path)
        elif fmt == 'cta_expression':
            raise ValueError('CTA expression contracts require --input-manifest or --gene-expression with --cta-* options')
        elif fmt not in INPUT_FORMATS or not path:
            raise ValueError("--external-input requires " + ", ".join(fmt + "=PATH" for fmt in INPUT_FORMATS))
        inputs.append((fmt, path))
    manifest = getattr(args, 'input_manifest', None)
    if manifest:
        if inputs:
            raise ValueError("--input-manifest cannot be combined with other input flags; "
                             "list every file in the manifest")
        specs = [(fmt, path, with_species_declarations(scope, species_scope, path))
                 for fmt, path, scope in read_input_manifest(manifest)]
        reference = getattr(args, 'host_reference', None)
        if reference is not None:
            from .host_reference import combine_host_references
            for _, _, scope in specs:
                combine_host_references((scope.get('host_reference'), reference))
                scope['host_reference'] = reference
        return specs
    specs = []
    for fmt, path in inputs:
        declarations = {}
        if fmt == 'cta_expression':
            from .cta_input import cta_options_from_args
            declarations = dict(
                patient_id=getattr(args, 'output_patient_id', None) or getattr(args, 'cta_sample_id', None),
                sample_id=getattr(args, 'cta_sample_id', None),
                cta_expression=cta_options_from_args(args))
        elif fmt == 'fusions':
            fusion_opts = {}
            if getattr(args, 'min_fusion_reads', None) is not None:
                fusion_opts['min_supporting_reads'] = int(args.min_fusion_reads)
            if getattr(args, 'fusion_padding', None) is not None:
                fusion_opts['padding_around_junction'] = int(args.fusion_padding)
            patient_id = getattr(args, 'output_patient_id', None) or 'patient'
            declarations = dict(
                patient_id=patient_id,
                **({'fusions': fusion_opts} if fusion_opts else {}),
            )
        specs.append((fmt, path, with_species_declarations(declarations, species_scope, path)))
    if getattr(args, 'host_reference', None) is not None:
        for _, _, scope in specs:
            scope['host_reference'] = args.host_reference
    return specs


def _namespace_report(report, provenance):
    if report.dataset is not None:
        dataset = report.dataset
        inherited = tuple(replace(p, scope=combine_scopes(
            p.scope, provenance.scope, report.path, SHARED_FIELDS))
            for p in dataset.provenance)
        prov_cache = {}
        candidates_list = []
        for e in dataset.epitopes:
            orig_prov = e.input_provenance
            if orig_prov is None:
                candidates_list.append(replace(e, input_provenance=provenance))
                continue
            key = id(orig_prov)
            updated_prov = prov_cache.get(key)
            if updated_prov is None:
                combined_scope = combine_scopes(
                    orig_prov.scope, provenance.scope, report.path, SHARED_FIELDS
                )
                updated_prov = (
                    orig_prov
                    if combined_scope == orig_prov.scope
                    else replace(orig_prov, scope=combined_scope)
                )
                prov_cache[key] = updated_prov
            candidates_list.append(
                e if updated_prov is orig_prov else replace(e, input_provenance=updated_prov)
            )
        candidates = tuple(candidates_list)
        dataset = dataset.copy_with(provenance=inherited or (provenance,), epitopes=candidates)
        return replace(report, dataset=dataset, epitopes=candidates, input_provenance=provenance)
    input_id = provenance.input_id
    scope_columns = provenance_columns(provenance)
    keys = {}
    ids = {}
    for record in report.records:
        bound_key = replace(record.key, input_id=input_id)
        keys[record.key.identifier] = bound_key
        keys[record.key.legacy_identifier] = bound_key
        ids[record.key.identifier] = bound_key.identifier
        ids[record.key.legacy_identifier] = bound_key.identifier

    def row_copy(row):
        row = dict(row)
        if row.get('prediction_id') in ids:
            row['prediction_id'] = ids[row['prediction_id']]
        row['input_source'] = input_id
        row['input_path'] = report.path
        row['input_format'] = report.source_format
        row.update(scope_columns)
        return row

    frame = report.report_df.copy()
    if not frame.empty:
        frame['Prediction identity'] = frame['Prediction identity'].map(ids)
    frame['Input source'] = input_id
    frame['Input file'] = report.path
    frame['Input format'] = report.source_format
    scoring = report.report_df.attrs['topiary_df'].copy()
    if not scoring.empty:
        scoring['prediction_id'] = scoring['prediction_id'].map(ids)
    scoring['input_source'] = input_id
    scoring['input_path'] = report.path
    scoring['input_format'] = report.source_format
    for name, value in scope_columns.items():
        frame[name] = value
        scoring[name] = value
    frame.attrs = {'topiary_df': scoring}
    # Topiary owns evidence normalization and units. Keep its canonical and
    # source-specific evidence side by side, even when observations disagree.
    from topiary import EVIDENCE_COLUMNS
    from topiary.evidence import source_columns
    evidence_columns = set(EVIDENCE_COLUMNS) | set(source_columns(scoring))
    evidence_columns.update(c for c in scoring if c.startswith(('n_rna_', 'n_dna_')))
    evidence = defaultdict(list)
    for record in report.records:
        row = {name: None if pd.isna(value) else value
               for name, value in record.row.items() if name in evidence_columns}
        if row and row not in evidence[record.key.identifier]:
            evidence[record.key.identifier].append(row)
    return replace(
        report, report_df=frame, input_provenance=provenance,
        epitopes=tuple(replace(e, prediction_id=ids[e.prediction_id],
                              input_provenance=provenance,
                              input_evidence=tuple(evidence[e.prediction_id]))
                       for e in report.epitopes),
        records=tuple(ExternalRecord(keys[r.key.identifier], row_copy(r.row))
                      for r in report.records),
        rows=tuple(row_copy(r) for r in report.rows))


class InputTablePredictor:
    """Replay historical predictions for their exact source occurrences.

    Unlike a live-model cache, this does not infer a predictor version, complete
    a genotype, pool conflicting files, or use one source's scores for another.
    A miss raises. The same reports can instead be sent to fresh prediction.
    """
    def __init__(self, epitopes):
        self._entries = {}
        for epitope in epitopes:
            key = epitope.prediction_group_key
            if not epitope.prediction_id or key in self._entries:
                raise ValueError("Input predictions require unique source occurrence identities")
            self._entries[key] = epitope

    def predict_candidates(self, epitopes):
        result = []
        for epitope in epitopes:
            original = self._entries[epitope.prediction_group_key]
            if (epitope.sequence, epitope.source_sequence, epitope.offset,
                    epitope.n_flank, epitope.c_flank) != (
                    original.sequence, original.source_sequence, original.offset,
                    original.n_flank, original.c_flank):
                raise ValueError("Input prediction occurrence/context does not match")
            result.append(replace(epitope, predictions=original.predictions,
                                  comparators=original.comparators,
                                  patient_alleles=original.patient_alleles,
                                  per_allele_scores={}, allele_attributions=()))
        return result


def _context(peptide):
    # The public Peptide view delegates exact source geometry to Topiary and
    # falls back to recorded historical metadata only when no source exists.
    return peptide.sequence, *peptide.occurrence_flanks


def rescore_candidates(epitopes, models, alleles, *, use_flanks=True):
    """Predict exact supplied windows with Topiary's public occurrence API."""
    return _predict_selected_occurrences(epitopes, models, alleles, use_flanks=use_flanks)[0]


def _predict_selected_occurrences(epitopes, models, alleles, *, use_flanks=True):
    from dataclasses import fields
    from mhctools.pred import Prediction
    from topiary import predict_peptide_occurrences, is_stated
    from topiary.ranking import prediction_mhc_scope
    from .candidate_epitope import stated_or_blank

    if not models:
        raise ValueError("Fresh rescoring requires predictors")
    alleles = tuple(sorted({normalize_hla_allele(a) for a in alleles}))
    requests, owners = [], []
    for index, epitope in enumerate(epitopes):
        peptides = [(None, epitope), *epitope.comparators.items()]
        for comparator, peptide in peptides:
            if not peptide.sequence:
                continue
            sequence, n, c = _context(peptide)
            request = dict(prediction_id=str(len(requests)), peptide=sequence,
                           peptide_offset=peptide.offset, n_flank=n, c_flank=c)
            if epitope.input_provenance is not None:
                request['sample_name'] = (epitope.input_provenance.scope.sample_id
                                          or epitope.input_provenance.scope.patient_id
                                          or epitope.input_provenance.input_id)
            requests.append(request)
            owners.append((index, comparator))
    leaves = defaultdict(list)
    predicted_frames = []
    prediction_fields = {field.name for field in fields(Prediction)}
    for model in models:
        support = model.kind_support()
        dependent = any(spec.get('mhc_dependence') != 'none' for spec in support.values())
        configured = tuple(sorted({normalize_hla_allele(a) for a in getattr(model, 'alleles', ())}))
        if dependent and (not alleles or configured != alleles):
            raise ValueError("Predictor allele coverage must match the explicit patient genotype")
        predicted = predict_peptide_occurrences(requests, model, use_flanks=use_flanks)
        pred_cols = list(predicted.columns)
        pred_records = [
            dict(zip(pred_cols, vals))
            for vals in zip(*(predicted[col].tolist() for col in pred_cols))
        ]
        for row in pred_records:
            request_index = int(row['prediction_id'])
            index, comparator = owners[request_index]
            values = {key: value for key, value in row.items() if key in prediction_fields}
            values['predictor_name'] = row['prediction_method_name']
            values['offset'] = int(row['peptide_offset'])
            for key in ('value', 'score', 'percentile_rank', 'measurement_context', 'peptide_input', 'cache_key'):
                if key in values and not is_stated(values[key]):
                    values[key] = None
            values['allele'] = stated_or_blank(values.get('allele'))
            if isinstance(values.get('measurement_context'), dict) and not values['measurement_context'].get('unit'):
                # Topiary aliases dimensionless primary scores to value.
                # mhctools.value is a unit-bearing measurement; retain the
                # canonical table value without fabricating a native unit.
                values['value'] = None
            leaves[(index, comparator)].append(Prediction.from_dict(values))
        primary_mask = [owners[int(identity)][1] is None for identity in predicted.prediction_id]
        primary = predicted.loc[primary_mask].copy()
        def match_key(row):
            return (owners[int(row['prediction_id'])][0], row['kind'], row['prediction_method_name'],
                    row.get('predictor_version'), prediction_mhc_scope(row['allele'],
                        dependence=row['prediction_mhc_dependence'], allele_set=row['allele_set']))
        wildtypes = {match_key(row): row for row in pred_records
                     if owners[int(row['prediction_id'])][1] == 'wt'}
        primary_records = [row for row, keep in zip(pred_records, primary_mask) if keep]
        matches = [wildtypes.get(match_key(row), {}) for row in primary_records]
        for field in ('value', 'score', 'affinity', 'percentile_rank', 'prediction_method_name',
                      'predictor_version', 'allele', 'allele_set', 'measurement_context'):
            if wildtypes:
                primary['wt_' + field] = [row.get(field) for row in matches]
        primary['prediction_id'] = [epitopes[owners[int(identity)][0]].prediction_group_source
                                    for identity in primary.prediction_id]
        predicted_frames.append(primary)
    fresh = []
    for index, epitope in enumerate(epitopes):
        evidence = epitope.input_evidence
        if epitope.comparison_evidence is not None and epitope.reference_comparator is not None:
            state = ('measurements_recorded' if leaves[(index, 'patient_background')]
                     else 'no_measurements_recorded')
            evidence = tuple(dict(record, prediction_state=state)
                if record.get('kind') == 'patient_background_comparison' else record for record in evidence)
        fresh.append(replace(
            epitope, predictions=tuple(leaves[(index, None)]),
            comparators={name: replace(peptide, predictions=tuple(leaves[(index, name)]))
                         for name, peptide in epitope.comparators.items()},
            patient_alleles=alleles, per_allele_scores={}, allele_attributions=(), input_evidence=evidence))
    # Native leaves preserve comparators; the public prediction frame retains
    # declared MHC dependence, configured genotype and supplied flank context.
    scoring = pd.concat(predicted_frames, ignore_index=True) if predicted_frames else pd.DataFrame()
    return fresh, scoring


def _fresh_report_frame(report, epitopes):
    """Display fresh values separately from each unchanged original row."""
    originals = defaultdict(dict)
    report_cols = list(report.report_df.columns)
    for values in zip(*(report.report_df[col].tolist() for col in report_cols)):
        row = dict(zip(report_cols, values))
        originals[row['Prediction identity']][row['Allele']] = row
    rows = []
    for epitope in epitopes:
        original_by_allele = originals[epitope.prediction_id]
        metadata = next(iter(original_by_allele.values()))
        iter_alleles = (
            epitope.patient_alleles
            if epitope.patient_alleles
            else (('',) if epitope.predictions_flat() else ())
        )
        for allele in iter_alleles:
            row = {key: metadata[key] for key in (
                'Prediction identity', 'Peptide offset', 'Source sequence name',
                'Input source', 'Input file', 'Input format', 'Gene name',
                'Genomic variant') if key in metadata}
            row.update(neoepitope_core_row(
                allele, epitope.sequence, None,
                epitope.wt.sequence if epitope.wt else '', None,
                metadata.get('Gene name'), metadata.get('Genomic variant')))
            from .epitope_io import neoepitope_comparison_row
            row.update(neoepitope_comparison_row(epitope, allele))
            if report.input_provenance is not None:
                row.update(provenance_columns(report.input_provenance))
            row['Prediction evidence'] = 'fresh'
            # Every historical field is retained under an explicit namespace;
            # no old value is presented as a new-model result or a new allele.
            for key, value in original_by_allele.get(allele, {}).items():
                row['Input ' + key] = value
            for prefix, peptide in (('', epitope), ('WT ', epitope.wt),
                                    ('Patient background ', epitope.comparators.get('patient_background'))):
                if peptide is None:
                    continue
                for p in peptide.predictions_flat():
                    if p.allele and p.allele != allele:
                        continue
                    label = '%s%s[%s] %s' % (
                        prefix, p.predictor_name, p.predictor_version or 'version unknown', p.kind)
                    row[label + ' value'] = p.value
                    row[label + ' score'] = p.score
                    row[label + ' percentile rank'] = p.percentile_rank
            rows.append(row)
    return pd.DataFrame(rows)


def _annotate_sequence_matches(frame, epitopes):
    """Link exact sequence matches without merging their source evidence.

    These hashes identify amino-acid strings, not ORFs or biological events.
    A shared short context cannot establish full-length ORF equivalence.
    """
    contexts = {e.prediction_group_key: e.source_sequence or e.sequence for e in epitopes}
    peptides = {e.prediction_group_key: e.sequence for e in epitopes}
    if frame.empty:
        return frame
    frame = frame.copy()
    identity = pd.Series(list(frame[[
        'Prediction identity', 'Mutant peptide sequence', 'Peptide offset'
    ]].itertuples(index=False, name=None)), index=frame.index)
    frame['Reported sequence context'] = identity.map(contexts)
    for label, sequences in (('Context', contexts), ('Peptide', peptides)):
        frame[label + ' sequence SHA256'] = identity.map({
            key: hashlib.sha256(sequence.encode('ascii')).hexdigest()
            for key, sequence in sequences.items()})
    frame['Context extent'] = [
        'epitope only' if contexts[key] == peptides[key] else 'reported window'
        for key in identity]
    return frame


def _retained_genomes(report):
    """Host annotation carried by native mutation construction evidence."""
    if report.dataset is None:
        return ()
    from pyensembl import Genome, EnsemblRelease
    from varcode.genome import Genome as VarcodeGenome
    from .native_serialization import from_native_json
    genomes = {id(fragment.variant.genome): fragment.variant.genome
               for fragment in report.dataset.mutation_fragments.values()}
    for saved in report.dataset.construction_reports:
        if saved.get('genome') is not None:
            reference = from_native_json(saved['genome'], (Genome, EnsemblRelease, VarcodeGenome))
            genomes[id(reference)] = reference
    return tuple(genomes.values())


def _retained_reference_context(reports, additional_provenance=()):
    from .input_scope import reference_context_from_provenance
    provenance = [*additional_provenance, *(r.input_provenance for r in reports)]
    for report in reports:
        if report.dataset is not None:
            provenance.extend(report.dataset.provenance)
    return reference_context_from_provenance(provenance)


def _validate_report_scopes(reports, *, genome=None, alleles=()):
    from .host_reference import combine_host_references
    return validate_input_scopes(
        [replace(r.input_provenance, observed_mhc_alleles=_observed_alleles(r))
         for r in reports], genome=genome, prediction_alleles=alleles,
        reference_context=_retained_reference_context(reports),
        retained_genomes={r.input_provenance.input_id: _retained_genomes(r) for r in reports},
        host_reference=combine_host_references(
            r.dataset.host_reference for r in reports if r.dataset is not None))


def _observed_alleles(report):
    from topiary import is_stated
    from .allele_evidence import ALLELE_SOURCE_BROADCAST

    alleles = set()
    for epitope in report.epitopes:
        # Saved candidates include credited score groups in patient_alleles.
        # Only source pairs and actual predictions establish observations.
        broadcast = {a.allele for a in epitope.allele_attributions
                     if a.source == ALLELE_SOURCE_BROADCAST}
        alleles.update(set(epitope.patient_alleles) - broadcast)
        for peptide in (epitope, *epitope.comparators.values()):
            alleles.update(p.allele for p in peptide.predictions_flat() if p.allele)
    if report.dataset is not None:
        for source in report.dataset.provenance:
            alleles.update(source.observed_mhc_alleles)
        frame = report.dataset.result.long_df
        for column in ('candidate_allele', 'allele'):
            if column in frame:
                alleles.update(value for value in frame[column] if is_stated(value))
    return normalize_alleles(sorted(alleles), report.path) if alleles else ()


def read_reports(inputs, *, scopes=None, manifest_path=None, genome=None, alleles=(),
                 declared_alleles=(),
                 antigen_predictor_factory=None, antigen_alleles=(), epitope_config=None,
                 prepared_reports=(), cta_admission_writer=None, host_reference=None,
                 isovar_sources=None, patient_backgrounds=None, validation_provenance=(),
                 fusion_gene_expression=None, include_report_frame=True):
    """Validate every input before predicting new sequences or scoring evidence.

    Experimental ``antigens`` and admitted ``cta_expression`` inputs need an ``antigen_predictor_factory``
    accepting the validated shared InputScope and returning a Topiary predictor.
    It is called once, after loading and validating all input declarations.
    Saved reports keep their existing prediction values.
    """
    from .antigen_input import AntigenDataset, antigen_report
    from .cta_input import CTAExpressionSource, predict_cta_source
    from .input_scope import InputScope, with_species_declarations
    from .host_reference import combine_host_references
    typing = (InputScope(mhc_alleles=normalize_alleles(declared_alleles, "Patient typing"))
              if declared_alleles else None)
    inputs = list(inputs)
    if patient_backgrounds and not any(fmt in ('antigens', 'isovar') for fmt, _ in inputs):
        raise ValueError('Patient-background pairs require new Isovar antigen inputs; '
                         'saved comparisons already contain their source evidence')
    if scopes is None:
        scopes = [{} for _ in inputs]
    if len(scopes) != len(inputs):
        raise ValueError("Each external input must have its own scope declaration")
    reports: list = list(prepared_reports)
    seen, pending = set(), []
    # Read native evidence once, before predicting sequences. Its frozen host
    # reference applies equally when the native input appears last in a batch.
    native = {}
    for index, (fmt, path) in enumerate(inputs):
        if fmt == 'epitopes':
            report = read_epitope_report(
                path,
                source_format='epitopes',
                score_epitopes=False,
                include_report_frame=include_report_frame,
            )
            producer = report_declarations(path, fmt)
            native[index] = (report, producer)
    # Admission and prediction must use the same inherited policy, regardless
    # of where saved evidence appears in the input list.
    saved_reports = [*reports, *(r for r, _ in native.values())]
    epitope_config = report_config(saved_reports, epitope_config)
    from .cta_targeting import recorded_bundle_ids
    saved_cta_ids = set().union(*(recorded_bundle_ids(r.dataset)
        for r in saved_reports if r.dataset is not None))
    cta_bundle = None

    def resolve_cta_bundle():
        nonlocal cta_bundle
        if epitope_config.cta_sequence_bundle is not None and cta_bundle is None:
            from .cta_targeting import load_bundle
            cta_bundle = load_bundle(epitope_config.cta_sequence_bundle)
            if saved_cta_ids and saved_cta_ids != {cta_bundle.identity}:
                raise ValueError('Saved and new CTA inputs use different OncoRef sequence bundle identities. '
                                 'Select the saved bundle explicitly or predict all CTA inputs again.')
        return cta_bundle

    host_reference = combine_host_references([
        host_reference, *(s.get('host_reference') for s in scopes),
        *(r.dataset.host_reference for r, _ in native.values() if r.dataset is not None),
        *(r.dataset.host_reference for r in reports if r.dataset is not None)])
    if host_reference is not None:
        resolved = []
        for (fmt, path), declarations in zip(inputs, scopes):
            if fmt not in ('antigens', 'cta_expression', 'epitopes', 'isovar', 'fusions'):
                raise ValueError(f'{path}: host_reference currently requires native antigens or epitopes')
            options = {k: v for k, v in declarations.items() if k in ('exacto', 'cta_expression', 'isovar', 'fusions')}
            scope = scope_from_mapping({k: v for k, v in declarations.items()
                                        if k not in (*options, 'host_reference')}, str(path))
            resolved.append({**scope_dict(host_reference.validate(scope, genome=genome, location=str(path))),
                             **options})
        scopes = resolved
    # Load declarations before validating any new sequence source. A repertoire
    # carried by another input applies equally to new and saved evidence.
    preloaded, sequences = dict(native), {}
    species_scope = InputScope()
    for report in reports:
        claims = [report.input_provenance.scope]
        if report.dataset is not None:
            claims.extend(p.scope for p in report.dataset.provenance)
        for claim in claims:
            species_scope = combine_scopes(species_scope, claim, report.path, SPECIES_FIELDS)
    for index, ((fmt, path), declarations) in enumerate(zip(inputs, scopes)):
        if fmt not in INPUT_FORMATS:
            raise ValueError("Unsupported external format: %s" % fmt)
        claims = [scope_from_mapping({k: v for k, v in declarations.items()
                                      if k not in ('exacto', 'cta_expression', 'isovar', 'fusions', 'host_reference')}, str(path))]
        if fmt == 'antigens':
            sequences[index] = AntigenDataset.load(path)
            claims.append(sequences[index].scope)
        elif fmt == 'isovar':
            from .isovar_input import load_isovar_input
            sequences[index] = load_isovar_input(path, scope=claims[0], genome=genome,
                options=declarations.get('isovar'), configured_sources=isovar_sources)
            claims.append(sequences[index].scope)
        elif fmt == 'fusions':
            from .fusion_input import load_fusion_input
            sequences[index] = load_fusion_input(
                path,
                scope=claims[0],
                genome=genome,
                options=declarations.get('fusions'),
                gene_expression=fusion_gene_expression,
            )
            claims.append(sequences[index].scope)
        elif fmt not in SEQUENCE_FORMATS:
            if index not in preloaded:
                kwargs = {'score_epitopes': False}
                if fmt in ('topiary', 'exacto'):
                    kwargs['scope_declarations'] = declarations
                report = READERS[fmt](path, **kwargs)
                producer = report_declarations(
                    path, fmt, frame=report.dataset.result.df if report.dataset is not None else None)
                preloaded[index] = report, producer
            report, (producer_scope, _) = preloaded[index]
            claims.append(producer_scope)
            if report.dataset is not None:
                claims.extend(p.scope for p in report.dataset.provenance)
        for claim in claims:
            species_scope = combine_scopes(species_scope, claim, str(path), SPECIES_FIELDS)
    scopes = [with_species_declarations(declarations, species_scope, str(path))
              for (_, path), declarations in zip(inputs, scopes)]
    native_scopes = []
    for input_index, ((fmt, path), declarations) in enumerate(zip(inputs, scopes)):
        if fmt not in INPUT_FORMATS:
            raise ValueError("Unsupported external format: %s" % fmt)
        content_sha256 = file_sha256(path)
        content_id = (_exacto_identity(path, declarations.get('exacto', {}))
                      if fmt == 'exacto' else fmt + ':' + content_sha256)
        if fmt == 'cta_expression':
            # One expression matrix can supply distinct sample columns.
            content_id += ':' + hashlib.sha256(json.dumps(declarations, sort_keys=True).encode()).hexdigest()
        if content_id in seen:
            raise ValueError("The same external input was supplied more than once: %s" % path)
        seen.add(content_id)
        if fmt in SEQUENCE_FORMATS:
            declared = scope_from_mapping({k: v for k, v in declarations.items()
                                           if k not in ('cta_expression', 'isovar', 'fusions')}, str(path))
            if antigen_alleles:
                declared = combine_scopes(declared, InputScope(
                    mhc_alleles=normalize_alleles(antigen_alleles, 'Antigen prediction')), str(path))
            if fmt == 'cta_expression':
                source = CTAExpressionSource.load(path, options=declarations.get('cta_expression'),
                    scope=declared, genome=genome, manifest_path=manifest_path, declarations=declarations,
                    host_reference=host_reference,
                    sequence_bundle=epitope_config.cta_sequence_bundle,
                    target_reference=resolve_cta_bundle(),
                    target_policy=epitope_config.cta_target_policy)
                provenance = source.provenance
            else:
                source = sequences[input_index]
                source = replace(source, scope=combine_scopes(source.scope, declared, str(path)))
                if any(a.kind == 'CTA' for a in source.antigens.values()):
                    resolve_cta_bundle()
                provenance = source.prediction_provenance(
                    genome=genome, path=path, manifest_path=manifest_path,
                    manifest_declarations=declarations, host_reference=host_reference)
                if fmt in ('isovar', 'fusions'):
                    provenance = replace(provenance, source_format=fmt)
            pending.append((len(reports), source, provenance))
            reports.append(None)
            continue
        scope_declarations = {key: value for key, value in declarations.items() if key != 'exacto'}
        # Legacy native readers reconstruct their table from candidate payloads.
        # Capture explicit table declarations before that adaptation drops them.
        report, (producer_scope, producer_declarations) = preloaded[input_index]
        if typing is not None:
            producer_scope = combine_scopes(producer_scope, typing, str(path))
        if report.dataset is not None and report.dataset.provenance:
            declared = combine_scopes(producer_scope, scope_from_mapping(scope_declarations, str(path)), str(path))
            stored = [
                replace(p, scope=combine_scopes(p.scope, declared, str(path), SHARED_FIELDS))
                for p in report.dataset.provenance]
            # Another input may carry the batch's explicit MHC repertoire.
            # Reconcile declarations now; validate retained sources below.
            native_scopes.append((stored, _retained_genomes(report)))
            for source in stored:
                producer_scope = combine_scopes(producer_scope, source.scope, str(path), SHARED_FIELDS)
        scope = combine_scopes(
            producer_scope, scope_from_mapping(scope_declarations, str(path)), str(path))
        # An identical file assigned to a different patient/sample must not
        # acquire the same occurrence IDs in separately saved native outputs.
        scope_id = hashlib.sha256(json.dumps(scope_dict(scope), sort_keys=True).encode()).hexdigest()
        input_id = content_id + ':' + scope_id
        observed = _observed_alleles(report)
        provenance = InputProvenance(
            input_id=input_id, source_format=fmt, path=str(path), scope=scope,
            content_sha256=content_sha256,
            manifest_path=str(Path(manifest_path).resolve()) if manifest_path else None,
            manifest_declarations=dict(declarations), report_declarations=producer_declarations,
            observed_mhc_alleles=observed)
        reports.append(_namespace_report(report, provenance))
        if host_reference is not None:
            retained = report.dataset.host_reference if report.dataset is not None else None
            if retained is None:
                raise ValueError(f'{path}: saved predictions have no host_reference; '
                                 'predict the source antigens with the selected reference first')
    loaded = [report for report in reports if report is not None]
    context = _retained_reference_context(loaded, validation_provenance)
    shared_scope = validate_input_scopes(
        [report.input_provenance for report in loaded] + [p for _, _, p in pending] + list(validation_provenance),
        genome=genome, prediction_alleles=alleles, host_reference=host_reference, reference_context=context,
        retained_genomes={r.input_provenance.input_id: _retained_genomes(r) for r in loaded})
    for stored, references in native_scopes:
        validate_input_scopes([
            replace(p, scope=combine_scopes(p.scope, shared_scope, p.path, SPECIES_FIELDS))
            for p in stored], genome=genome, prediction_alleles=alleles, host_reference=host_reference,
            reference_context=context,
            retained_genomes={p.input_id: references for p in stored})
    if pending:
        retained_ids = {p.input_id for r in loaded if r.dataset is not None for p in r.dataset.provenance}
        pending_ids = [p.input_id for _, _, p in pending]
        if len(set(pending_ids)) != len(pending_ids) or retained_ids.intersection(pending_ids):
            raise ValueError('Inputs contain overlapping candidate identities; '
                             'do not load an input alongside its native export')
        cta_sources = [s for _, s, _ in pending if isinstance(s, CTAExpressionSource)]
        needs_prediction = any(s.admission.admitted_antigens if isinstance(s, CTAExpressionSource)
                               else s.antigens for _, s, _ in pending)
        if antigen_predictor_factory is None and needs_prediction:
            raise ValueError('Antigen sequence inputs require an antigen_predictor_factory')
        config = report_config(loaded, epitope_config)
        if cta_admission_writer is not None:
            cta_admission_writer(cta_sources)
        if not needs_prediction and not loaded and len(cta_sources) == len(pending):
            raise ValueError('No admitted CTA proteins; inspect the CTA admission decisions')
        if needs_prediction:
            assert antigen_predictor_factory is not None
            predictor = antigen_predictor_factory(shared_scope)
        else:
            predictor = None
        for index, source, provenance in pending:
            if isinstance(source, CTAExpressionSource):
                reports[index] = predict_cta_source(source, predictor, genome=genome, epitope_config=config,
                                                    host_reference=host_reference)
            else:
                reports[index] = antigen_report(source, predictor, genome=genome,
                                                provenance=provenance, config=config,
                                                host_reference=host_reference,
                                                patient_backgrounds=patient_backgrounds, cta_bundle=cta_bundle)
    # Persist the scope that passed batch validation, including on each saved
    # candidate, so constituent reports can also be replayed independently.
    for index, report in enumerate(reports):
        provenance = report.input_provenance
        scope = combine_scopes(provenance.scope, shared_scope, report.path, SPECIES_FIELDS)
        if scope != provenance.scope:
            reports[index] = _namespace_report(report, replace(provenance, scope=scope))
    return reports


def report_config(reports, epitope_config=None):
    """Resolve an explicit policy or require agreement between saved policies."""
    from msgspec.structs import replace as replace_config
    from .cta_targeting import recorded_bundle_ids, recorded_target_policies
    identities = set().union(*(recorded_bundle_ids(r.dataset)
        for r in reports if r.dataset is not None))
    if len(identities) > 1:
        raise ValueError('Saved CTA targeting uses different sequence bundle identities; '
                         'predict the CTA inputs with one reference before combining them.')
    recorded_policies = set().union(*(recorded_target_policies(r.dataset)
        for r in reports if r.dataset is not None))
    if len(recorded_policies) > 1:
        raise ValueError('Saved CTA targeting uses different target policies; '
                         'predict the CTA inputs with one target policy before combining them.')
    if epitope_config is None:
        from .epitope_config import EpitopeConfig
        configs = [r.dataset.config for r in reports
                   if r.dataset is not None and r.dataset.config is not None]
        # A path/current alias locates a bundle; frozen evidence above defines
        # its identity. Equivalent copies must not become different policies.
        comparable = [replace_config(cfg, cta_sequence_bundle=None, cta_target_policy=None) for cfg in configs]
        if comparable and any(cfg != comparable[0] for cfg in comparable):
            raise ValueError("Saved inputs use different scoring policies; supply an explicit epitope config")
        epitope_config = configs[0] if configs else EpitopeConfig()
    for report in reports:
        saved = report.dataset.config if report.dataset is not None else None
        if saved is not None and any(getattr(saved, name) != getattr(epitope_config, name)
                for name in ('comparison_reference', 'patient_background_baseline')):
            raise ValueError('Saved comparisons retain their reference and baseline policy. '
                             'Keep those settings when rescoring, or create new comparisons from Isovar inputs.')
    saved_cta_reports = [r for r in reports
        if r.source_format == 'epitopes' and r.dataset is not None and r.dataset.config is not None
        and (recorded_bundle_ids(r.dataset) or 'cta_expression_admission' in r.dataset.selection
             or any(a.kind == 'CTA' for a in r.dataset.antigens.values()))]
    saved_cta_bundles = {r.dataset.config.cta_sequence_bundle for r in saved_cta_reports}
    if saved_cta_bundles:
        requested = epitope_config.cta_sequence_bundle
        if requested is not None and requested not in saved_cta_bundles:
            from .cta_targeting import load_bundle
            if not identities or None in identities or {load_bundle(requested).identity} != identities:
                raise ValueError('Saved CTA targeting retains its sequence reference. '
                                 'Create new CTA inputs to change the OncoRef sequence bundle.')
        elif requested is None:
            if len(saved_cta_bundles) > 1 and (not identities or None in identities):
                raise ValueError('Saved CTA targeting lacks a common frozen sequence reference identity')
            requested = next((r.dataset.config.cta_sequence_bundle for r in saved_cta_reports), None)
        saved_cta_policies = {r.dataset.config.cta_target_policy for r in saved_cta_reports}
        requested_policy = epitope_config.cta_target_policy
        if requested_policy is not None and requested_policy not in saved_cta_policies:
            if not recorded_policies or {requested_policy} != recorded_policies:
                raise ValueError('Saved CTA targeting retains its target policy. '
                                 'Create new CTA inputs to change the OncoRef target policy.')
        elif requested_policy is None:
            if len(saved_cta_policies) > 1:
                raise ValueError('Saved CTA targeting uses different target policies')
            requested_policy = next((r.dataset.config.cta_target_policy for r in saved_cta_reports), None)
        epitope_config = replace_config(
            epitope_config, cta_sequence_bundle=requested, cta_target_policy=requested_policy)
    return epitope_config


def _add_predictions(reports, models, prefix, use_flanks):
    """Project public additive features through retained consumer identities."""
    from copy import deepcopy
    from topiary import TopiaryResult, combine_sources, reconcile_evidence
    from topiary import rescore_candidates as add_features
    frames, metadata = [], {}
    runs = {}
    for index, report in enumerate(reports):
        source = (report.dataset.result if report.dataset is not None
                  else TopiaryResult(report.report_df.attrs['topiary_df']))
        if 'source_observation_id' not in source.df:
            from .epitope_dsl import result_with_kind_support
            scope = report.input_provenance.scope
            source = combine_sources(
                {report.input_provenance.input_id: result_with_kind_support(source)},
                sample_name=(scope.sample_id or scope.patient_id or report.input_provenance.input_id),
            )
            frame = source.long_df.copy()
            frame['vaxrank_prediction_id'] = frame.prediction_id
        else:
            frame = source.long_df.copy()
        frame['_vaxrank_report_index'] = index
        frames.append(frame)
        metadata[report.input_provenance.input_id] = asdict(source.metadata)
        for name, run in source.extra.get('candidate_rescoring', {}).items():
            if name in runs and runs[name] != run:
                raise ValueError(f'Inputs disagree on saved prediction run {name!r}')
            runs[name] = run
    combined = reconcile_evidence(TopiaryResult(pd.concat(frames, ignore_index=True), extra={
        'input_results': metadata, 'candidate_rescoring': deepcopy(runs)}))
    added = add_features(combined, models, prefix=prefix, use_flanks=use_flanks)
    updated = []
    for index, report in enumerate(reports):
        frame = added.long_df.loc[added.long_df['_vaxrank_report_index'].eq(index)].copy()
        frame = frame.drop(columns=['_vaxrank_report_index']).reset_index(drop=True)
        source_metadata = deepcopy(report.dataset.result.metadata) if report.dataset is not None else None
        result = TopiaryResult(frame, metadata=source_metadata, form='long')
        for key in ('candidate_rescoring', 'evidence_reconciliation'):
            result.extra[key] = deepcopy(added.extra[key])
        dataset = (replace(report.dataset, result=result) if report.dataset is not None
                   else EpitopeDataset.from_predictions(report.epitopes, result=result))
        scoring = dataset.scoring_frame()
        display = report.report_df.copy()
        features = [column for column in frame if column.startswith(prefix + '__')]
        if features and not display.empty:
            values = scoring[['prediction_id', 'allele', *features]].drop_duplicates()
            values = values.rename(columns={'prediction_id': 'Prediction identity', 'allele': 'Allele'})
            display = display.merge(values, on=['Prediction identity', 'Allele'], how='left', validate='many_to_one')
        display.attrs = {'topiary_df': scoring}
        # Source report adapters keep their recorded construction evidence.
        updated.append(replace(report, report_df=display,
                               dataset=dataset if report.dataset is not None else None))
    added = TopiaryResult(added.long_df.drop(columns=['_vaxrank_report_index']), metadata=added.metadata)
    return updated, added


def can_reuse_scored_dataset(
    report,
    epitope_config,
    *,
    mode,
    models,
    alleles,
    hitlist_local_evidence,
    hitlist_captures,
) -> bool:
    """Return True when a single saved native EpitopeDataset already matches the active scoring config."""
    dataset = report.dataset
    if (
        mode != 'input'
        or models
        or alleles
        or hitlist_local_evidence
        or hitlist_captures
        or dataset is None
        or report.source_format != 'epitopes'
        or dataset.config is None
        or dataset.config != epitope_config
        or epitope_config.ms_evidence is not None
    ):
        return False
    if epitope_config.selection_policy is not None and not dataset.has_policy_evaluations():
        return False
    return dataset.has_policy_evaluations() or bool(dataset.selection.get('run_configuration'))


def prepare_reports(inputs, epitope_config=None, *, mode='input', models=(),
                    alleles=(), input_predictions_path=None, scopes=None,
                    manifest_path=None, genome=None, model_factory=None,
                    prepared_reports=(), use_flanks=True, prediction_prefix=None,
                    antigen_predictor_factory=None, antigen_alleles=(), host_reference=None,
                    hitlist_local_evidence=False, build_report_frame=True):
    """Read once and score with fresh common models or source input values."""
    from topiary import is_stated
    mode = normalize_external_prediction_mode(mode)
    if prediction_prefix is not None and mode != 'additive':
        raise ValueError('A prediction prefix requires additive prediction mode')
    inputs = list(inputs)
    if mode != 'input' and any(fmt in SEQUENCE_FORMATS for fmt, _ in inputs):
        raise ValueError('Antigen sequence inputs require input prediction mode')
    reports = read_reports(
        inputs, scopes=scopes, manifest_path=manifest_path, genome=genome, alleles=alleles,
        declared_alleles=alleles if mode == "input" else (),
        antigen_predictor_factory=antigen_predictor_factory, antigen_alleles=antigen_alleles,
        epitope_config=epitope_config, prepared_reports=prepared_reports, host_reference=host_reference)
    scope = _validate_report_scopes(reports, genome=genome, alleles=alleles)
    epitope_config = report_config(reports, epitope_config)
    policy_evaluations = []
    original = [e for report in reports for e in report.epitopes]
    identities = [e.prediction_group_key for e in original]
    if len(set(identities)) != len(identities):
        raise ValueError("Inputs contain overlapping candidate identities; do not load an input alongside its native export")
    # The native reader validates the dataset contract independently of row
    # count. A successful empty analysis is replayable without invented rows.
    if not original and not any(r.dataset is not None and (
            r.source_format == 'epitopes' or not r.dataset.result.df.empty
            or r.dataset.selection.get('source_evidence')) for r in reports):
        raise ValueError("External inputs contain no candidate peptides to score")
    if input_predictions_path:
        Path(input_predictions_path).parent.mkdir(parents=True, exist_ok=True)
        save_predictions(original, input_predictions_path)
    additive_result = None
    if mode == 'additive':
        if not prediction_prefix:
            raise ValueError('Additive predictions require an explicit prediction prefix')
        if model_factory is not None:
            models = model_factory()
        reports, additive_result = _add_predictions(reports, models, prediction_prefix, use_flanks)
    hitlist_captures = {}
    if (hitlist_local_evidence or epitope_config.ms_evidence is not None) and mode in ('input', 'additive'):
        from .hitlist_evidence import annotate_hitlist_reports
        reports, hitlist_captures = annotate_hitlist_reports(reports, ms_config=epitope_config.ms_evidence)
        if additive_result is not None:
            from topiary import TopiaryResult
            enriched = [r.dataset.result.long_df if r.dataset is not None
                        else r.report_df.attrs['topiary_df'] for r in reports]
            additive_result = TopiaryResult(
                pd.concat(enriched, ignore_index=True), metadata=additive_result.metadata)
    reusing_scored = (
        len(reports) == 1
        and can_reuse_scored_dataset(
            reports[0],
            epitope_config,
            mode=mode,
            models=models,
            alleles=alleles,
            hitlist_local_evidence=hitlist_local_evidence,
            hitlist_captures=hitlist_captures,
        )
    )
    if reusing_scored:
        saved_report = reports[0]
        saved_dataset = saved_report.dataset
        assert saved_dataset is not None
        if build_report_frame:
            existing_scoring = saved_report.report_df.attrs.get('topiary_df')
            if existing_scoring is not None and not saved_dataset.selection.get("score_groups"):
                input_frames = [existing_scoring]
                scoring = existing_scoring
            else:
                input_frames = saved_dataset.scoring_frames()
                scoring = (
                    input_frames[0]
                    if len(input_frames) == 1
                    else (pd.concat(input_frames, ignore_index=True) if input_frames else pd.DataFrame())
                )
        else:
            input_frames = []
            scoring = pd.DataFrame()
        scored = list(saved_report.epitopes)
    elif mode in ('input', 'additive'):
        if models and mode == 'input':
            raise ValueError("Input-table prediction mode does not run fresh models")
        frames_by_report = [r.dataset.scoring_frames() if r.dataset is not None else
                            [r.report_df.attrs['topiary_df']] for r in reports]
        input_frames = [f for frames in frames_by_report for f in frames]
        scoring = pd.concat(input_frames, ignore_index=True) if input_frames else pd.DataFrame()
        scored = []
        for report, frames in zip(reports, frames_by_report):
            for source_frame in frames:
                if source_frame.empty:
                    continue
                if 'kind' in source_frame and not source_frame.kind.map(is_stated).any():
                    continue  # Unmeasured sequence/RNA evidence remains report-only.
                identities = set(source_frame.prediction_id)
                candidates = [e for e in report.epitopes if e.prediction_group_source in identities]
                scored.extend(attach_per_allele_scores(
                    candidates, epitope_config, topiary_df=source_frame,
                    genotype=scope.mhc_alleles or (),
                    inferred=report.input_provenance.observed_mhc_alleles,
                    policy_evaluations=policy_evaluations))
    else:
        if any(r.dataset is not None for r in reports):
            raise ValueError(
                "Add predictions to generalized inputs with Topiary's additive rescore_candidates "
                "API before loading; --external-policy rescore replaces legacy report predictions")
        if model_factory is not None:
            models = model_factory()
        epitopes, fresh_frame = _predict_selected_occurrences(original, models, alleles, use_flanks=use_flanks)
        # Historical metric columns must never look like fresh model values.
        # Keep the common biological evidence vocabulary directly accessible,
        # and retain every original annotation in an explicit input namespace.
        from topiary import ABUNDANCE_VOCABULARY_COLUMNS, EVIDENCE_COLUMNS
        biological = set(EVIDENCE_COLUMNS) | set(ABUNDANCE_VOCABULARY_COLUMNS) | {
            'prediction_id', 'variant', 'gene', 'gene_id', 'transcript',
            'transcript_id', 'antigen_source', 'input_source', 'input_format', 'input_path',
            'unavailable_reasons', 'translation_score_units',
        }
        biological.update(provenance_columns(reports[0].input_provenance))
        records = [replace(record, row={
            **{'input_' + key: value for key, value in record.row.items()},
            **{key: value for key, value in record.row.items() if key in biological},
        }) for report in reports for record in report.records]
        scoring = attach_source_annotations(fresh_frame, records)
        if hitlist_local_evidence or epitope_config.ms_evidence is not None:
            from .hitlist_evidence import annotate_hitlist_sources
            hitlist_captures = {identity: {'hitlist_local_queries': queries}
                for identity, queries in annotate_hitlist_sources(scoring, scoring.input_source, ms_config=epitope_config.ms_evidence).items()}
        scored = attach_per_allele_scores(epitopes, epitope_config, topiary_df=scoring,
                                          policy_evaluations=policy_evaluations)
    if reusing_scored and len(reports) == 1:
        by_id = None
    else:
        by_id = {e.prediction_group_key: e for e in original if not e.predictions}
        by_id.update((e.prediction_group_key, e) for e in scored)
        scored = [by_id[e.prediction_group_key] for e in original]
    updated = []
    for report in reports:
        candidates = (
            tuple(scored)
            if by_id is None
            else tuple(by_id[e.prediction_group_key] for e in report.epitopes)
        )
        if build_report_frame:
            if mode == 'fresh':
                frame = _fresh_report_frame(report, candidates)
            elif report.report_df.empty and report.dataset is not None and candidates:
                frame = report.dataset.report_frame()
            else:
                frame = report.report_df.copy()
            frame = _annotate_sequence_matches(frame, candidates)
            frame['Prediction evidence'] = mode
            frame = annotate_credited_alleles(frame, candidates)
            frame.attrs = {}
        else:
            frame = pd.DataFrame()
        dataset = report.dataset
        if dataset is not None:
            if reusing_scored:
                dataset = dataset.copy_with(
                    epitopes=candidates,
                    config=epitope_config,
                    selection=dict(dataset.selection),
                )
            else:
                selection = dict(dataset.selection)
                selection.pop('representatives', None)
                ids = {e.prediction_group_source for e in candidates}
                dataset = replace(dataset, epitopes=candidates, config=epitope_config, selection=selection,
                                  policy_evaluations=[evaluation for evaluation in policy_evaluations
                                      if set(evaluation.evidence.df.prediction_id) <= ids])
        updated.append(replace(report, report_df=frame, epitopes=candidates, dataset=dataset))
    frames = [r.report_df for r in updated if not r.report_df.empty]
    frame = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    frame.attrs['topiary_df'] = scoring
    if mode in ('input', 'additive'):
        frame.attrs['input_score_frames'] = input_frames
    from topiary import TopiaryResult
    # One native dataset carries the scoring frame and the resolved policy.
    # Keep the richer original Topiary result when the input supplies one.
    if mode == 'additive':
        result = additive_result
    elif len(updated) == 1 and updated[0].dataset is not None and mode == 'input':
        result = updated[0].dataset.result
    elif mode == 'input':
        original_frames = []
        for report in reports:
            original_frame = (report.dataset.result.long_df if report.dataset is not None
                              else report.report_df.attrs['topiary_df']).copy()
            original_frame.attrs = {}
            original_frames.append(original_frame)
        result = TopiaryResult(pd.concat(original_frames, ignore_index=True), extra={
            'input_results': {r.input_provenance.input_id: asdict(r.dataset.result.metadata)
                              for r in updated if r.dataset is not None}})
    else:
        result = TopiaryResult(scoring)
    if reusing_scored and updated[0].dataset is not None:
        dataset = updated[0].dataset.copy_with(
            result=result,
            epitopes=tuple(scored),
            config=epitope_config,
            construction_reports=[],
            direct_sources=[],
        )
    else:
        dataset = EpitopeDataset.from_predictions(
            scored, result=result, config=epitope_config, policy_evaluations=policy_evaluations)
    from .host_reference import combine_host_references
    dataset.host_reference = combine_host_references(
        r.dataset.host_reference for r in updated if r.dataset is not None)
    dataset.provenance = tuple(p for r in updated for p in (
        r.dataset.provenance if r.dataset is not None else (r.input_provenance,)))
    dataset.antigens = {key: antigen for r in updated if r.dataset is not None
                        for key, antigen in r.dataset.antigens.items()}
    dataset.mutation_fragments = {key: fragment for r in updated if r.dataset is not None
                                  for key, fragment in r.dataset.mutation_fragments.items()}
    from .native_references import NativeReferences
    dataset.native_references = NativeReferences.combine(
        r.dataset.native_references for r in updated if r.dataset is not None)
    from .native_serialization import to_native_json
    def native_row(row):
        frame = pd.DataFrame([row]).astype(object)
        return frame.where(frame.notna(), None).to_dict('records')[0]

    for report in updated:
        if report.dataset is not None:
            dataset.construction_reports.extend(report.dataset.construction_reports)
            dataset.direct_sources.extend(report.dataset.direct_sources)
        elif report.source_format in ('lens', 'pvacseq'):
            dataset.construction_reports.append({
                'source_format': report.source_format, 'path': report.path,
                'records': [to_native_json(replace(r, row=native_row(r.row)))
                            for r in report.records],
                'rows': to_native_json([native_row(row) for row in report.rows]),
                'genome': to_native_json(resolve_input_genome(genome)) if genome is not None else None,
            })
    dataset.selection = (dict(updated[0].dataset.selection)
                         if len(updated) == 1 and updated[0].dataset is not None else {})
    from .prediction_policy import retained_processing
    processing = retained_processing(r.dataset for r in updated if r.dataset is not None)
    if processing:
        dataset.selection['processing_annotations'] = [asdict(p) for p in processing.values()]
    catalogs = {}
    for report in updated:
        if report.dataset is not None:
            for identity, records in report.dataset.selection.get('antigen_inputs', {}).items():
                if identity in catalogs and catalogs[identity] != records:
                    raise ValueError('Conflicting retained antigen records for ' + identity)
                catalogs[identity] = records
    if catalogs:
        dataset.selection['antigen_inputs'] = catalogs
    def _merge_evidence_entry(target: dict, incoming: dict, identity: str) -> None:
        for ev_key, ev_val in incoming.items():
            if ev_key in target and target[ev_key] != ev_val:
                raise ValueError(
                    f'Conflicting retained source evidence key {ev_key!r} for {identity}'
                )
            target[ev_key] = ev_val

    source_evidence: dict[str, dict] = {}
    for report in updated:
        if report.dataset is None:
            continue
        selection = report.dataset.selection
        retained = {key: dict(value) for key, value in selection.get('source_evidence', {}).items()}
        evidence = {key: selection[key] for key in ('cta_expression_admission', 'hitlist_evidence_bundle',
                                                  'hitlist_local_evidence', 'hitlist_local_queries')
                    if key in selection}
        if evidence:
            provenance = report.dataset.provenance
            identity = provenance[0].input_id if len(provenance) == 1 else report.input_provenance.input_id
            _merge_evidence_entry(retained.setdefault(identity, {}), evidence, identity)
        for identity, evidence in retained.items():
            _merge_evidence_entry(source_evidence.setdefault(identity, {}), evidence, identity)
    for identity, captured in hitlist_captures.items():
        retained = source_evidence.setdefault(identity, {})
        retained['hitlist_local_queries'] = [
            *retained.get('hitlist_local_queries', ()), *captured['hitlist_local_queries']]
    if source_evidence:
        dataset.selection['source_evidence'] = source_evidence
    if mode in ('input', 'additive'):
        dataset.selection['score_groups'] = [list(f.prediction_id.unique()) for f in input_frames]
    external_fragments = {}
    for report in updated:
        if report.fragments and report.input_provenance is not None:
            external_fragments[report.input_provenance.input_id] = {
                'source_format': report.source_format,
                'count': len(report.fragments),
                'fragment_ids': [getattr(f, 'fragment_id', '') for f in report.fragments],
            }
    if external_fragments:
        dataset.selection['external_fragments'] = external_fragments
    dataset.selection['external_policy'] = _MODE_TO_TOPIARY_POLICY[mode]
    frame.attrs['epitope_dataset'] = dataset
    # Direct calls build a dataset in memory. Only imported evidence should
    # suppress default processing, including when mixed with a fresh call.
    direct_only = all(r.source_format == 'vcf_bam' for r in reports)
    frame.attrs['saved_evidence_input'] = not direct_only and any(r.dataset is not None for r in reports)
    return updated, frame, scored


def load_unified_run(
    args, epitope_config, options, genome, *, state=None, direct_runner=None, build_report_frame=True
):
    """Connect unified predictions to vaccine/report dispatch with explicit RunState."""
    from .epitope_dsl import epitopes_for_ranking
    from .external_input import (
        lens_ranking_result, pvacseq_ranking_result,
        patient_info_from_external,
    )
    from .modalities import resolve_vaccine_types
    from .ranking import rank_constructs
    from .epitope_dataset import dataset_ranking_result
    from .run_state import RankedRun, RunState

    if state is None:
        state = RunState()
    genome = resolve_input_genome(genome)
    raw_policy = getattr(args, 'external_policy', None)
    if raw_policy is None:
        raw_policy = getattr(args, 'external_predictions', 'keep')
    mode = normalize_external_prediction_mode(raw_policy)
    args.external_policy = _MODE_TO_TOPIARY_POLICY[mode]
    args.external_predictions = mode
    if mode == 'input' and getattr(args, 'external_peptide_only', False):
        raise ValueError('--external-peptide-only requires --external-policy rescore or augment')
    model_factory, alleles = None, []
    from .direct_input import has_direct_input
    direct = has_direct_input(args)
    specs = external_input_specs(args)
    cta = any(fmt == 'cta_expression' for fmt, _, _ in specs)
    antigens = any(fmt in ('antigens', 'isovar', 'fusions') for fmt, _, _ in specs)
    has_fusions = any(fmt == 'fusions' for fmt, _, _ in specs)
    fusion_gene_expression = None
    if has_fusions and not cta and getattr(args, 'gene_expression', None):
        from .proxy_expression import PatientBulkExpressionLookup
        fusion_gene_expression = PatientBulkExpressionLookup(
            args.gene_expression,
            id_column=getattr(args, 'gene_expression_id_column', None),
            value_column=getattr(args, 'gene_expression_value_column', None),
            genome=genome,
        )
    if not direct:
        if getattr(args, 'rna_sample_id', None) or getattr(args, 'rna_source', None):
            raise ValueError('--rna-sample-id and --rna-source require direct variant/RNA inputs')
        if getattr(args, 'patient_background_pairs', None) and not antigens:
            raise ValueError('Patient-background pairs require new Isovar antigen inputs; '
                             'saved comparisons already contain their source evidence')
    antigen_predictor_factory, antigen_alleles = None, ()
    if antigens or cta:
        from .antigen_input import validate_antigen_args
        from .cta_input import validate_cta_args
        from mhctools.cli import mhc_alleles_from_args
        from topiary import TopiaryPredictor
        validate_antigen_args(args)
        validate_cta_args(args)
        if getattr(args, 'mhc_alleles', None) or getattr(args, 'mhc_alleles_file', None):
            antigen_alleles = normalize_alleles(mhc_alleles_from_args(args), 'Antigen prediction')

        def antigen_predictor_factory(scope):
            state.candidate_prediction_mode = 'sequence inference'
            args.mhc_alleles = ','.join(scope.mhc_alleles)
            args.mhc_alleles_file = None  # Genotype already read and reconciled.
            from .prediction_policy import configured_prediction_models
            return TopiaryPredictor(
                models=configured_prediction_models(args, scope.mhc_alleles, state=state)
            )
    if direct and mode == 'fresh':
        raise ValueError('Direct/table composition requires --external-policy keep or augment')
    if mode in ('fresh', 'additive'):
        from mhctools.cli import mhc_alleles_from_args
        if not getattr(args, 'mhc_predictor', None):
            raise ValueError("Rescore/augment external predictions require --mhc-predictor")
        alleles = sorted({normalize_hla_allele(a) for a in mhc_alleles_from_args(args)})
        def model_factory():
            state.candidate_prediction_mode = mode
            from .prediction_policy import configured_prediction_models
            return configured_prediction_models(args, alleles, state=state)
    elif not direct and not cta and not antigens and getattr(args, 'mhc_predictor', None):
        raise ValueError(
            "--mhc-predictor was given, but this input reuses the predictions already in its tables. "
            "Add --external-policy rescore or augment to run it, or drop --mhc-predictor.")
    elif not direct and not cta and not antigens and (getattr(args, 'mhc_alleles', None)
                         or getattr(args, 'mhc_alleles_file', None)):
        from mhctools.cli import mhc_alleles_from_args
        from .allele_validation import validate_allele_arguments

        validate_allele_arguments(args)
        alleles = normalize_alleles(mhc_alleles_from_args(args), "Patient typing")
    from .cta_input import write_cta_admissions
    from .config.loader import load_vaxrank_config
    validation_provenance = ()
    prepared_direct = None
    if direct:
        from .direct_input import direct_input_scope
        prepared_direct = direct_input_scope(args, epitope_config, pooled=bool(specs))
        validation_provenance = (prepared_direct[0],)
    loaded_reports = read_reports(
        [(fmt, path) for fmt, path, _ in specs],
        scopes=[scope for _, _, scope in specs],
        declared_alleles=alleles if mode == "input" else (),
        manifest_path=getattr(args, 'input_manifest', None), genome=genome,
        antigen_predictor_factory=antigen_predictor_factory, antigen_alleles=antigen_alleles,
        epitope_config=epitope_config,
        validation_provenance=validation_provenance,
        patient_backgrounds=getattr(args, 'patient_background_pairs', None) if antigens else None,
        isovar_sources=load_vaxrank_config(args).get('isovar', {}).get('sources', {}),
        cta_admission_writer=lambda sources: write_cta_admissions(args, sources),
        fusion_gene_expression=fusion_gene_expression,
        include_report_frame=build_report_frame)
    if getattr(args, 'index_native_references', False):
        native = [report.dataset for report in loaded_reports
                  if report.source_format == 'epitopes' and report.dataset is not None]
        if not native:
            raise ValueError('--index-native-references requires a native epitope input')
        for dataset in native:
            dataset.index_native_references()
    from .config.loader import saved_construct_configuration, load_vaxrank_config
    saved_designs = [(r.dataset, saved_construct_configuration(r.dataset.selection.get('run_configuration')))
                     for r in loaded_reports if r.dataset is not None]
    saved_designs = [(dataset, cfg) for dataset, cfg in saved_designs if cfg is not None]
    saved_configs = [cfg for _, cfg in saved_designs]
    if saved_configs:
        # Compare effective merged settings: an explicit current YAML can
        # reconcile different source defaults, but input order cannot choose.
        resolved = [load_vaxrank_config(args, base_config=cfg, state=state) for cfg in saved_configs]
        from .construct_replay import resolved_saved_design
        identities = [resolved_saved_design(args, cfg, dataset, state=state)
                      for (dataset, _), cfg in zip(saved_designs, resolved)]
        if len(set(identities)) != 1:
            raise ValueError('Saved inputs use different construct configurations; '
                             'supply explicit vaccine configuration overrides')
        state.saved_construct_config = saved_configs[0]
        from .construct_replay import saved_modalities
        state.inherited_modality_config = saved_modalities(saved_designs[0][0])
        state.inherited_source_limit = saved_designs[0][0].selection.get(
            'run_configuration', {}).get('effective_design', {}).get('max_ranked_sources')
        saved_types = saved_designs[0][0].selection.get('run_configuration', {}).get(
            'effective_design', {}).get('vaccine_types')
        if saved_types is not None and 'vaccine_type' not in getattr(args, '_explicit_cli_args', ()):
            args.vaccine_type = saved_types
        from .cli.vaccine_config_args import vaccine_config_from_args, manufacturability_config_from_args
        from .external_input import ExternalConstructOptions
        cli_args = state.external_vaccine_overrides if state.external_vaccine_overrides is not None else args
        vaccine = vaccine_config_from_args(cli_args, merged_config=resolved[0])
        manufacturability = (manufacturability_config_from_args(cli_args, merged_config=resolved[0])
                             if 'peptide' in resolve_vaccine_types(args) else None)
        options = ExternalConstructOptions.from_configs(
            vaccine_config=vaccine, manufacturability_config=manufacturability)
        args.vaccine_peptide_length = vaccine.preferred_peptide_length
        args.num_epitopes_per_vaccine_peptide = vaccine.num_target_epitopes_to_keep
        args.max_vaccine_peptides_per_variant = vaccine.max_vaccine_peptides_per_variant
        args.included_lens_sources = list(vaccine.included_lens_sources)
    if cta or antigens:
        from .external_input import ExternalConstructOptions
        from .vaccine_config import VaccineConfig
        from .window_selection import WindowSelection
        vaccine = options.vaccine_config or VaccineConfig()
        if vaccine.window_selection is None:
            import msgspec
            vaccine = msgspec.structs.replace(vaccine, window_selection=WindowSelection())
        options = ExternalConstructOptions.from_configs(
            vaccine_config=vaccine, manufacturability_config=options.manufacturability_config)
    epitope_config = report_config(loaded_reports, epitope_config)
    if direct:
        from .direct_input import prepare_direct_report
        loaded_reports.insert(0, prepare_direct_report(
            args,
            loaded_reports,
            epitope_config,
            prepared_input=prepared_direct,
            state=state,
            direct_runner=direct_runner,
        ))
    reports, frame, predictions = prepare_reports(
        [], epitope_config, mode=mode, prepared_reports=loaded_reports,
        model_factory=model_factory, alleles=alleles,
        use_flanks=not getattr(args, 'external_peptide_only', False),
        prediction_prefix=getattr(args, 'external_prediction_prefix', None),
        manifest_path=getattr(args, 'input_manifest', None), genome=genome,
        input_predictions_path=getattr(args, 'output_input_predictions', None),
        hitlist_local_evidence=getattr(args, 'hitlist_local_evidence', False),
        build_report_frame=build_report_frame)
    if cta and len(loaded_reports) == 1:
        frame.attrs['cta_predictor'] = loaded_reports[0].report_df.attrs['cta_predictor']
    epitope_config = frame.attrs['epitope_dataset'].config
    dataset = frame.attrs['epitope_dataset']
    state.recorded_prediction_configuration = dataset.selection.get(
        'run_configuration', {}).get('effective_predictions', {})
    state.input_species_scope = scope_dict(_validate_report_scopes(reports, genome=genome))
    if not direct and not state.upstream_stage_status:
        state.upstream_stage_status = {
            'dna_annotation': 'unavailable_imported_report',
            'rna_reconstruction': 'unavailable_imported_report',
            'rna_phase_refinement': 'unavailable_imported_report',
        }
    if getattr(args, 'output_topiary_tsv', None):
        collected_topiary_frames = [
            raw_df
            for r in loaded_reports
            for raw_df in getattr(r, 'topiary_frames', ())
            if raw_df is not None and not raw_df.empty
        ]
        if collected_topiary_frames:
            from .epitope_logic import build_pre_ranking_topiary_result
            run_mode = (
                'direct_and_saved'
                if (direct and len(loaded_reports) > 1)
                else ('direct_rna' if direct and getattr(args, 'bam', None)
                      else ('direct_dna_only' if direct else 'saved_input'))
            )
            state.topiary_result = build_pre_ranking_topiary_result(
                collected_topiary_frames,
                consumer_mode=run_mode,
                sample_name=state.input_species_scope.get('sample_id') or None,
                context_source=getattr(args, 'vaxrank_context_source', None) or ('saved_input' if not direct else None),
                window_scope=getattr(args, 'vaxrank_window_scope', None) or ('saved_input' if not direct else None),
            )
        elif state.topiary_result is None:
            from .epitope_logic import build_pre_ranking_topiary_result
            fallback_frames = []
            if dataset is not None and dataset.result is not None and not dataset.result.long_df.empty:
                fallback_frames.append(dataset.result.long_df.copy())
            state.topiary_result = build_pre_ranking_topiary_result(
                fallback_frames,
                consumer_mode='imported_report' if not direct else (
                    'direct_rna' if getattr(args, 'bam', None) else 'direct_dna_only'
                ),
                sample_name=state.input_species_scope.get('sample_id') or None,
                context_source=getattr(args, 'vaxrank_context_source', None),
                window_scope=getattr(args, 'vaxrank_window_scope', None),
            )
    from .construct_replay import initialize_construct_replay
    initialize_construct_replay(
        args, dataset, options.vaccine_config, options.manufacturability_config, state=state
    )
    from .selection_policy import write_run_policy
    duplicate_policy = getattr(args, 'duplicate_candidates', None)
    if duplicate_policy is not None and 'candidate_id' not in dataset.result.df:
        raise ValueError("--duplicate-candidates requires generalized Topiary observations")
    direct_only = all(r.source_format == 'vcf_bam' for r in reports)
    effective_duplicate_policy = (
        duplicate_policy
        if duplicate_policy is not None
        else ('best' if direct_only and 'duplicates' not in dataset.selection else None)
    )
    selected = dataset.select_representatives(effective_duplicate_policy)
    passing_path = getattr(args, 'output_passing_variants_csv', None)
    if passing_path and not (direct or dataset.direct_sources):
        raise ValueError(
            "--output-passing-variants-csv requires direct variant inputs or a "
            "saved native dataset carrying direct_sources; the loaded report(s) "
            "do not contain direct variant records."
        )
    if getattr(args, 'output_policy_dir', None):
        run_policy = write_run_policy(
            args, dataset.policy_evaluations, epitope_config, options.vaccine_config, state=state
        )
    else:
        run_policy = write_run_policy(
            args,
            (),
            epitope_config,
            options.vaccine_config,
            state=state,
            evaluation_summaries=dataset.policy_evaluation_summaries(),
        )
    if run_policy is not None:
        dataset.selection['run_configuration'] = run_policy
    generalized_ids = (
        {
            pid
            for obs, pid in dataset.consumer_observation_ids().items()
            if pd.notna(obs) and pd.notna(pid)
        }
        if 'source_observation_id' in dataset.result.df
        else set()
    )
    if selected is not None and not frame.empty:
        frame['Selected observation'] = [
            (identity, allele) in selected if identity in generalized_ids else None
            for identity, allele in
            frame[['Prediction identity', 'Allele']].itertuples(index=False, name=None)]
    rankers = {'lens': lens_ranking_result, 'pvacseq': pvacseq_ranking_result,
               'topiary': dataset_ranking_result, 'epitopes': dataset_ranking_result,
               'vcf_bam': dataset_ranking_result, 'exacto': dataset_ranking_result,
               'cta_expression': dataset_ranking_result, 'antigens': dataset_ranking_result,
               'isovar': dataset_ranking_result, 'fusions': dataset_ranking_result}
    outcomes = []
    for report in reports:
        if (
            report.source_format == 'pvacseq'
            and 'num_epitopes_per_vaccine_peptide' in getattr(args, '_explicit_cli_args', ())
            and getattr(args, 'num_epitopes_per_vaccine_peptide', None) is not None
        ):
            raise ValueError(
                "--num-epitopes-per-vaccine-peptide cannot be used with pVACseq "
                "input: pVACseq reports provide no flanking source window "
                "(source_sequence == peptide), so each construct holds at most one "
                "epitope peptide and cannot carry sibling peptides."
            )
        ranker = rankers[report.source_format]
        if report.dataset is not None:
            for key in ('duplicates', 'representatives'):
                if key in dataset.selection:
                    report.dataset.selection[key] = dataset.selection[key]
        ranking_candidates = filter_epitopes_to_representatives(
            epitopes_for_ranking(report.epitopes, epitope_config),
            selected,
            generalized_ids,
        )
        outcomes.append(ranker(report, ranking_candidates,
                               genome=genome, options=options))
    # A discovery in two tables is not two variants or twice the RNA support.
    # Keep one best source-derived construct per variant; never blend evidence
    # or predictions between contexts. All observations remain in the report.
    observations = defaultdict(list)
    for outcome, report in zip(outcomes, reports):
        for entry in outcome.entries:
            source = entry.ranking_source
            scope = report.input_provenance.scope
            from .vaccine_antigen import VaccineAntigen
            identity = str(source)
            if (isinstance(source, VaccineAntigen) and source.source_identifier
                    and options.vaccine_config is not None
                    and options.vaccine_config.max_windows_per_antigen_source is not None):
                identity = (source.kind, source.source_identifier, source.gene_id or source.gene_name,
                            source.transcript_ids, source.protein_ids, source.species)
            observations[(scope.patient_id, scope.reference_assembly,
                          type(source).__name__, identity)].append(entry)
    ranked, dna_vaf = [], {}
    for entries in observations.values():
        candidates = [(e.ranking_source, list(e.ranking_peptides)) for e in entries
                      if e.ranking_peptides]
        if options.vaccine_config is not None and (options.vaccine_config.window_selection is not None
                or options.vaccine_config.max_windows_per_antigen_source is not None):
            from .window_selection import optimize_antigen_windows
            candidates = [item for candidate in candidates for item in (
                [candidate] if all('source_window' in p.window_selection_audit or
                                  'utility' in p.window_selection_audit for p in candidate[1]) else
                optimize_antigen_windows([candidate], options.vaccine_config))]
        if candidates:
            by_frame_id = defaultdict(list)
            for candidate in candidates:
                sid = candidate[1][0].antigen.source_identifier if candidate[1] else ""
                by_frame_id[sid].append(candidate)
            for frame_candidates in by_frame_id.values():
                ranked.append(rank_constructs(frame_candidates)[0])
        values = {e.dna_vaf for e in entries if e.dna_vaf is not None}
        if len(values) == 1 and entries[0].variant is not None:
            dna_vaf[entries[0].variant] = next(iter(values))
    if (
        options.vaccine_config is not None
        and options.vaccine_config.shared_sequence_rna_policy != 'source'
    ):
        from .shared_sequence_rna import attach_shared_sequence_rna_to_groups
        ranked = attach_shared_sequence_rna_to_groups(
            ranked, policy=options.vaccine_config.shared_sequence_rna_policy
        )
    ranked = rank_constructs(ranked)
    from .antigen_allocation import select_ranked_sources
    ranked = select_ranked_sources(ranked,
        options.vaccine_config.antigen_allocation if options.vaccine_config else None,
        getattr(args, 'max_sources', None),
        source_evidence=dataset.selection.get('source_evidence'), audit=dataset.selection)
    if passing_path:
        from varcode import Variant, StructuralVariant
        from .native_serialization import from_native_json
        from .vaxrank_results import selected_variant_properties
        rows = selected_variant_properties(
            [source['properties'] for source in dataset.direct_sources],
            [from_native_json(source['variant'], (Variant, StructuralVariant)) for source in dataset.direct_sources],
            ranked)
        Path(passing_path).parent.mkdir(parents=True, exist_ok=True)
        if rows:
            pd.DataFrame(rows).to_csv(passing_path, index=False, float_format='%.6g')
        else:
            empty_cols = [
                'gene_name', 'contig', 'start', 'ref', 'alt',
                'is_coding_nonsynonymous', 'rna_support',
                'dna_vaf', 'rna_vaf', 'has_vaccine_peptide',
            ]
            pd.DataFrame(columns=empty_cols).to_csv(passing_path, index=False)
    patient = patient_info_from_external(
        ranked,
        '',
        getattr(args, 'output_patient_id', '') or '',
        num_somatic_variants=len(observations),
        num_coding_effect_variants=sum(any(e.resolved_protein_context for e in es)
                                       for es in observations.values()),
        num_variants_with_rna_support=sum(any(e.has_rna_support for e in es)
                                          for es in observations.values()),
        predictions=predictions,
    )
    patient.inputs = [(('Direct variants/RNA' if r.source_format == 'vcf_bam' else r.source_format + ' report'),
                       r.path) for r in reports]
    patient.input_provenance = [r.input_provenance for r in reports]
    from .input_coverage import ranking_coverage
    vc = options.vaccine_config
    patient.input_coverage = ranking_coverage(
        dataset, reports, outcomes, ranked,
        **(dict(min_peptide_length=vc.min_peptide_length,
                preferred_peptide_length=vc.preferred_peptide_length)
           if vc is not None else {}),
    )
    if dataset.selection.get('antigen_inputs') or any(key not in dataset.mutation_fragments for key in dataset.antigens):
        from collections import Counter
        from .antigen_input import AntigenDataset
        from .isovar_antigens import isovar_evidence_summary
        records = list(AntigenDataset.from_epitope_dataset(dataset).antigens.values())
        patient.antigen_summary = dict(
            resolved_records=len(records),
            admitted_records=sum(a.tumor_specificity.admits_construct for a in records),
            held_out_records=sum(not a.tumor_specificity.admits_construct for a in records),
            by_kind=dict(sorted(Counter(a.kind for a in records).items())),
            ranked_sources=len(ranked),
            isovar_inputs=isovar_evidence_summary(dataset.selection.get('source_evidence', {})),
            unresolved_candidate_groups=len({e.prediction_group_source for e in dataset.epitopes
                                             if e.prediction_group_source not in dataset.antigens}))
    if dataset.selection.get('cta_expression_admission'):
        from .cta_expression import load_cta_expression_result
        admission = load_cta_expression_result(dataset.selection['cta_expression_admission'])
        patient.cta_expression_summary = dict(
            input_features=len(admission.decisions), admitted_targets=len(admission.admitted_antigens),
            selected_targets=len(ranked), measurement_level=admission.input_contract.measurement_level,
            expression_unit=admission.input_contract.expression_unit)
        if not direct:
            patient.num_somatic_variants = patient.num_coding_effect_variants = 0
            patient.num_variants_with_rna_support = patient.num_variants_with_vaccine_peptides = 0
    # Preparation already validated every input before scoring. Pooled inputs
    # all declare the same patient/genotype; single-input unknowns stay unknown.
    scope = patient.input_provenance[0].scope
    if scope.patient_id:
        patient.patient_id = patient.patient_id or scope.patient_id
    if scope.mhc_alleles is not None:
        patient.mhc_alleles = list(scope.mhc_alleles)
    elif mode in ('fresh', 'additive'):
        patient.mhc_alleles = alleles

    # Auto-ingest inline LENS HLA LOH / HLA expression / APM columns (#264)
    # underneath any explicit user --mhc-allele-status or --mhc-loh-alleles.
    from .mhc_allele_status import merge_mhc_allele_status_bundles
    from .mhc_expression import extract_lens_mhc_allele_status

    lens_mhc_bundle = None
    mhc_expr_policy = None
    if getattr(args, 'config', None) or getattr(args, 'policy_bundle', None):
        mhc_expr_policy = load_vaxrank_config(args, state=state).get('mhc_expression')
    for report in reports:
        if report.source_format != 'lens':
            continue
        extracted = (
            extract_lens_mhc_allele_status(
                report.rows, source_path=report.path, policy=mhc_expr_policy
            )
            if mhc_expr_policy is not None and report.rows
            else (
                report.mhc_allele_status
                if report.mhc_allele_status is not None
                else (
                    extract_lens_mhc_allele_status(report.rows, source_path=report.path)
                    if report.rows
                    else None
                )
            )
        )
        lens_mhc_bundle = merge_mhc_allele_status_bundles(lens_mhc_bundle, extracted)
    if lens_mhc_bundle is not None and not lens_mhc_bundle.is_empty():
        state.detected_dna_mhc_apm_bundle = merge_mhc_allele_status_bundles(
            state.detected_dna_mhc_apm_bundle,
            lens_mhc_bundle,
        )
    return RankedRun(
        ranked=ranked,
        dataset=dataset,
        patient_info=patient,
        report_df=frame,
        predictions=predictions,
        dna_vaf_by_variant=dna_vaf,
        epitope_config=epitope_config,
        vaccine_config=options.vaccine_config,
        manufacturability_config=options.manufacturability_config,
        state=state,
    )
