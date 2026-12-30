"""Describe effective prediction stages without loading or executing models."""

from dataclasses import asdict
import logging
from typing import Any

import pandas as pd

from topiary import DEFAULT_CLASS1_EPITOPE_LENGTHS

from .processing_prediction import ProcessingPrediction

DEFAULT_CLASS1_PEPTIDE_LENGTHS = DEFAULT_CLASS1_EPITOPE_LENGTHS

logger = logging.getLogger(__name__)


def apply_default_class1_peptide_lengths(
    models,
    *,
    peptide_lengths=DEFAULT_CLASS1_EPITOPE_LENGTHS,
):
    """Expand narrow 9-mer-only Class I MHC defaults to cover 8-12mers.

    ``mhctools`` intentionally leaves Class I predictors at ``(9,)`` when
    ``--mhc-peptide-lengths`` is omitted. When Vaxrank runs live Class I
    prediction without an explicit length list, expand those single-length
    Class I defaults to ``peptide_lengths`` intersected with each model's
    supported ``[min_peptide_length, max_peptide_length]`` range so 8-11mers
    and MS-validated 12-mers are scored automatically. Class II models and
    non-MHC predictors are left untouched.
    """
    target_lengths = tuple(int(length) for length in peptide_lengths)
    for model in models:
        if getattr(model, 'mhc_class', None) != 'I':
            continue
        current = getattr(model, 'default_peptide_lengths', None)
        if tuple(current or ()) != (9,):
            continue
        min_len = getattr(model, 'min_peptide_length', None)
        max_len = getattr(model, 'max_peptide_length', None)
        supported = [
            length for length in target_lengths
            if (min_len is None or length >= min_len)
            and (max_len is None or length <= max_len)
        ]
        if supported:
            model.default_peptide_lengths = supported
    return models


def mhc_predictor_args(args):
    """Return a CLI namespace for ``mhctools.cli`` isolated from Isovar's ``num_workers`` (mhctools#947)."""
    if hasattr(args, "mhc_num_workers") and (
        getattr(args, "num_workers", None) != args.mhc_num_workers
    ):
        from copy import copy

        mhc_args = copy(args)
        mhc_args.num_workers = args.mhc_num_workers
        return mhc_args
    return args


def _freeze_cli_value(value):
    if isinstance(value, (str, int, float, bool, type(None))):
        return value
    if isinstance(value, (list, tuple)):
        return tuple(_freeze_cli_value(v) for v in value)
    if isinstance(value, (set, frozenset)):
        return tuple(sorted(_freeze_cli_value(v) for v in value))
    if isinstance(value, dict):
        return tuple(sorted((str(k), _freeze_cli_value(v)) for k, v in value.items()))
    return id(value)


def _prediction_models_cache_key(args, alleles, predictors_from_args_fn):
    from .epitope_io import normalize_hla_allele

    norm_alleles = tuple(
        sorted(normalize_hla_allele(str(a)) for a in (alleles or ()) if a)
    )
    mhc_args = mhc_predictor_args(args)
    args_dict = vars(mhc_args) if hasattr(mhc_args, "__dict__") else {}
    relevant = tuple(
        (k, _freeze_cli_value(v))
        for k, v in sorted(args_dict.items())
        if k not in ("mhc_alleles", "mhc_alleles_file")
        and (
            k.startswith(("mhc_", "predictor"))
            or k in ("prediction_cache", "num_workers")
        )
    )
    return (id(predictors_from_args_fn), norm_alleles, relevant)


def configured_prediction_models(args, alleles, *, state=None):
    """Build the candidate models requested by one CLI prediction stage.

    A prediction cache is a model adapter, not a separate inference path. The
    same construction therefore serves direct variants, sequence-backed
    antigens and CTA proteins, and fresh/additive occurrence rescoring.
    When *state* is provided, identical predictor/allele configurations reuse
    already-initialized model instances within the same run (#1397).

    Parameters
    ----------
    args : argparse.Namespace
        Parsed CLI arguments accepted by ``mhctools.cli.predictors_from_args``.
    alleles : iterable of str
        Validated patient genotype for this prediction stage.

    Returns
    -------
    list
        Configured live models, or one contextual cache with the sole live
        model as its version-checked fallback.
    """
    from mhctools.cli import predictors_from_args

    cache_key = None
    if state is not None and hasattr(state, "prediction_models_cache"):
        cache_key = _prediction_models_cache_key(args, alleles, predictors_from_args)
        cached_models = state.prediction_models_cache.get(cache_key)
        if cached_models is not None:
            record_candidate_models(args, cached_models, state=state)
            return list(cached_models)

    models = predictors_from_args(mhc_predictor_args(args))
    cache_path = getattr(args, 'prediction_cache', None)
    explicit_lengths = (
        getattr(args, 'mhc_peptide_lengths', None)
        or getattr(args, 'mhc_epitope_lengths', None)
    )
    if not explicit_lengths and not cache_path:
        apply_default_class1_peptide_lengths(models)
    if cache_path:
        from topiary import CachedPredictor
        if len(models) != 1:
            flag = (getattr(args, '_explicit_cli_flags', None) or {}).get(
                'prediction_cache', '--input-predictions'
            )
            raise ValueError(f'{flag} requires one configured predictor')
        cached = CachedPredictor.from_topiary_output(cache_path, fallback=models[0])
        # Cache files may contain multiple patient repertoires. Prediction
        # always queries the genotype that passed this input stage's scope
        # validation; stored rows never expand it.
        cached.alleles = alleles
        models = [cached]
        logger.info("Loaded contextual prediction cache from %s for %d selected allele(s)",
                    cache_path, len(cached.alleles))
    record_candidate_models(args, models, state=state)
    if cache_key is not None and state is not None:
        state.prediction_models_cache[cache_key] = list(models)
    return models


def record_candidate_models(args, models, *, state=None):
    """Retain Topiary's configured model facts separately from observed rows."""
    from topiary import TopiaryPredictor, describe_prediction_models
    predictor = (models if isinstance(models, TopiaryPredictor) else
                 TopiaryPredictor(models=models if isinstance(models, (list, tuple)) else [models]))
    inventory = describe_prediction_models(predictor)
    if state is not None:
        if inventory not in state.candidate_model_runs:
            state.candidate_model_runs.append(inventory)
        return
    runs = getattr(args, '_candidate_model_runs', None)
    if runs is not None and inventory not in runs:
        runs.append(inventory)


def retained_processing(datasets):
    """Merge validated occurrence annotations; conflicting evidence is explicit."""
    records = {}
    for dataset in datasets:
        for values in dataset.selection.get('processing_annotations', ()):
            record = ProcessingPrediction(**values)
            if record.key() in records and records[record.key()] != record:
                raise ValueError('Inputs contain conflicting processing annotations for one occurrence')
            records[record.key()] = record
    return records


def _models(predictions):
    records = []
    for prediction in predictions:
        record = dict(model=prediction.predictor_name or None,
                      version=prediction.predictor_version or None, endpoint=str(prediction.kind))
        if record not in records:
            records.append(record)
    return records


def effective_prediction_configuration(args, ranked, predictions, products, processing, *, state=None):
    """Record actual evidence and execution status, keeping stage semantics apart."""
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )
    epitopes = (dataset.epitopes if dataset is not None else predictions) or tuple(
        epitope for _, peptides in ranked for peptide in peptides for epitope in peptide.epitopes)
    leaves = [prediction for epitope in epitopes for prediction in epitope.predictions_flat()]
    executed = (
        state.candidate_prediction_mode
        if state is not None
        else getattr(args, '_candidate_prediction_mode', None)
    )
    from .epitope_config import EpitopeConfig
    from .epitope_dsl import default_score_expr, resolve_default_methods, resolve_default_versions
    effective_ep_cfg = (
        state.effective_epitope_configuration
        if state is not None
        else getattr(args, '_effective_epitope_configuration', {})
    )
    cfg = (dataset.config if dataset is not None and dataset.config is not None
           else EpitopeConfig(**(effective_ep_cfg or {})))
    recorded_pred_cfg = (
        state.recorded_prediction_configuration
        if state is not None
        else getattr(args, '_recorded_prediction_configuration', {})
    )
    configured_runs = (
        list(state.candidate_model_runs)
        if state is not None and state.candidate_model_runs
        else getattr(
            args,
            '_candidate_model_runs',
            (recorded_pred_cfg or {}).get('candidate', {}).get('configured_model_runs', []),
        )
    )
    junction_replayed = (
        state.junction_replayed
        if state is not None
        else getattr(args, '_junction_replayed', False)
    )
    policy = (dict(mode='selection_policy', definition=cfg.selection_policy)
              if cfg.selection_policy else dict(
                  mode='legacy DSL translation', filter=cfg.filter_expr,
                  score=cfg.score_expr or default_score_expr(cfg),
                  min_epitope_score=cfg.min_epitope_score, default_methods=cfg.default_methods))
    if not cfg.selection_policy:
        identities = pd.DataFrame([
            dict(kind=model['endpoint'], prediction_method_name=model['model'], predictor_version=model['version'])
            for model in _models(leaves)])
        policy['unqualified_methods'] = resolve_default_methods(cfg, identities)
        policy['unqualified_versions'] = [dict(kind=kind, model=model, version=version)
                                           for (kind, model), version in resolve_default_versions(cfg, identities).items()]
    candidate: dict[str, Any] = dict(
        status=executed or 'recorded evidence; no new inference', models=_models(leaves),
        configured_model_runs=configured_runs,
        alleles=sorted({p.allele for p in leaves if p.allele}),
        lengths=sorted({len(e.sequence) for e in epitopes}),
        context=('peptide_only' if getattr(args, 'external_peptide_only', False)
                 else 'source occurrences' if executed else 'recorded occurrence context'),
        cache=(dict(path=args.prediction_cache,
                    behavior='exact context/allele/kind lookup; version-checked fallback',
                    hit_counts='not recorded')
               if executed and getattr(args, 'prediction_cache', None) else None),
        coverage=('validated by Topiary for supplied occurrences' if executed in ('fresh', 'additive')
                  else 'recorded rows; completeness not inferred'),
        policy=policy,
        scoring=('selection_policy: ' + str(cfg.selection_policy.get('name', 'unnamed'))
                 if cfg.selection_policy else 'score = %s; filter = %s; minimum score = %s' % (
                     policy['score'], policy['filter'] or 'none', policy['min_epitope_score'])))
    if dataset is not None:
        candidate['additive_runs'] = dataset.result.extra.get('candidate_rescoring', {})
        for run in candidate['additive_runs'].values():
            for feature in run.get('features', {}).values():
                model = dict(model=feature['model'], version=feature.get('version'), endpoint=feature['kind'])
                if model not in candidate['models']:
                    candidate['models'].append(model)
    junction_records = [construct.elements.get('junction_swap', {})
                        for construct in products.get('mrna', ())]
    evidence = [record['prediction'] for record in junction_records if record.get('prediction')]
    junction = dict(
        status=('replayed evidence; no new inference' if evidence and junction_replayed
                else 'executed' if evidence else 'skipped'),
        reason=None if evidence else 'no enabled junction queries in emitted products',
        context='peptide_only', cache=None, runs=[{
            key: value for key, value in record.items() if key != 'requests'
        } for record in evidence])
    processing_models = []
    for prediction in processing.values():
        model = dict(model=prediction.predictor_name, version=prediction.predictor_version,
                     endpoint='proteasome_cleavage')
        if prediction.model_asset_sha256:
            model['model_asset_sha256'] = prediction.model_asset_sha256
        if model not in processing_models:
            processing_models.append(model)
    annotation = dict(
        status=('executed' if processing and getattr(args, 'processing_aware_annotation', False)
                else 'replayed evidence; no new inference' if processing else 'skipped'),
        reason=(None if processing else 'disabled' if not getattr(args, 'processing_aware_annotation', False)
                else 'enabled but no annotations returned: model unavailable or no assessable occurrences; see run log'),
        models=processing_models, alleles=[],
        lengths=sorted({len(p.peptide_sequence) for p in processing.values()}),
        context='exact source sequence and peptide offset',
        coverage=dict(annotated_occurrences=len(processing),
                      assessed_c_boundaries=sum(p.c_term_cleavage_prob is not None
                                                for p in processing.values())),
        scoring='annotation only: sqrt(c_term * (1 - max_internal)); not a calibrated probability',
        configuration=(dict(human_only=getattr(args, 'pepsickle_human_only', False),
                            threshold=getattr(args, 'pepsickle_threshold', 0.5))
                       if getattr(args, 'processing_aware_annotation', False) else (
                           recorded_pred_cfg or {}).get(
                               'processing', {}).get('configuration')),
        cache='retained native annotations' if processing else None)
    configuration = dict(candidate=candidate, junction=junction, processing=annotation)
    if dataset is not None:
        dataset.selection['processing_annotations'] = [asdict(p) for p in processing.values()]
    return configuration


def prediction_summary(configuration):
    """Compact readable rows shared by the text and rendered reports."""
    rows = []
    for name, stage in configuration.items():
        models = stage.get('models', [])
        if name == 'junction':
            models = [dict(model=m.get('predictor_name'), version=m.get('predictor_version'),
                           endpoint=m.get('kind'))
                      for run in stage.get('runs', []) for m in run.get('models', [])]
        labels = list(dict.fromkeys('%s [%s]: %s' % (
            model['model'] or 'unknown model', model['version'] or 'unknown version', model['endpoint'])
            for model in models))
        details = ['Models: ' + ('; '.join(labels) or 'none recorded'),
                   'Context: ' + stage['context']]
        inventories = (stage.get('configured_model_runs', []) if name == 'candidate' else
                       [run.get('configured_models', []) for run in stage.get('runs', [])])
        for inventory in inventories:
            for model in inventory:
                details.append('Configured %s: %s [%s]; alleles: %s; lengths: %s; flanks: %s' % (
                    model['model_class'], model['prediction_method_name'] or 'unknown method',
                    model['predictor_version'] or 'unknown version',
                    ', '.join(model['alleles']) if model['alleles'] is not None else 'unknown',
                    model['default_peptide_lengths'], model['protein_flank_lengths']))
        if name == 'junction':
            for run in stage.get('runs', []):
                details.append('Rank: %s; strong ≤ %s%%; mild ≤ %s%%; alleles: %s; lengths: %s; coverage: %s' % (
                    run.get('rank_kind', run.get('rank_kind_policy', 'unknown')),
                    run.get('rank_strong', 'unknown'), run.get('rank_mild', 'unknown'),
                    ', '.join(run.get('alleles', [])), ', '.join(map(str, run.get('peptide_lengths', []))),
                    run.get('coverage', 'not recorded')))
        else:
            coverage = stage['coverage']
            if isinstance(coverage, dict):
                coverage = '%d annotated occurrences; %d assessed C-boundaries' % (
                    coverage['annotated_occurrences'], coverage['assessed_c_boundaries'])
            details += ['Recorded alleles: ' + (', '.join(stage['alleles']) or 'none'),
                        'Lengths: ' + (', '.join(map(str, stage['lengths'])) or 'none'),
                        'Coverage: ' + coverage, 'Scoring: ' + stage['scoring']]
            if name == 'candidate' and stage['policy']['mode'] != 'selection_policy':
                policy = stage['policy']
                if policy.get('unqualified_methods'):
                    details.append('Default models for unqualified DSL references: ' + '; '.join(
                        '%s: %s' % item for item in policy['unqualified_methods'].items()))
                if policy.get('unqualified_versions'):
                    details.append('Default versions for unqualified DSL references: ' + '; '.join(
                        '%s/%s: %s' % (item['kind'], item['model'], item['version'])
                        for item in policy['unqualified_versions']))
        cache = stage.get('cache')
        if isinstance(cache, dict):
            cache = '%s (%s; hit counts %s)' % (cache['path'], cache['behavior'], cache['hit_counts'])
        details.append('Cache: ' + (cache or 'none used'))
        if stage.get('reason'):
            details.append(stage['reason'])
        if name == 'processing' and stage.get('configuration'):
            details.append('Human-only model: %s; cleavage threshold: %s' % (
                stage['configuration']['human_only'], stage['configuration']['threshold']))
        rows.append(dict(stage=name, status=stage['status'], details=details))
    return rows
