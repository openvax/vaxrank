"""Expression-first CTA inputs for the shared prediction/design pipeline."""

from dataclasses import asdict, dataclass, fields, replace
import base64
import hashlib
import io
import json
from pathlib import Path

import pandas as pd
from topiary import TopiaryPredictor

from .cta_admission import CTAAdmissionPolicy
from .cta_expression import CTAExpressionInput, CTAExpressionResult, CTATargetExclusionPolicy, admit_cta_expression
from .antigen_input import predict_antigens
from .external_report import ExternalReport
from .input_scope import (
    InputProvenance, InputScope, combine_scopes, normalize_alleles,
    resolved_reference_assembly, scope_dict, validate_input_scopes,
    resolve_host_scope,
)
from .native_serialization import to_native_json
from .reference_proteome import self_reference_matches
from .hitlist_evidence import capture_local_hitlist_evidence, hitlist_annotations

_DEFAULT_SELF_REFERENCE_MATCHES = self_reference_matches


def validate_cta_args(args):
    """Reject ambiguous input contracts before reference loading/prediction."""
    from .external_rescoring import cta_gene_expression_path, external_input_specs, normalize_external_prediction_mode

    standalone = bool(cta_gene_expression_path(args))
    if not standalone:
        if getattr(args, 'hitlist_evidence_bundle', None):
            raise ValueError('--hitlist-evidence-bundle requires --gene-expression with --cta-* options')
        explicit = getattr(args, '_explicit_cli_args', ())
        if any(name.startswith('cta_') and name not in ('cta_sequence_bundle', 'cta_target_policy') for name in explicit):
            raise ValueError('Declare CTA expression options per input in --input-manifest')
    required = ('cta_expression_level', 'cta_id_column', 'cta_value_column',
                'cta_expression_unit', 'cta_sample_id', 'cta_expression_source',
                'cta_expression_version', 'cta_expression_assay', 'cta_min_expression',
                'mhc_predictor')
    missing = ['--' + name.replace('_', '-') for name in required
               if getattr(args, name, None) is None]
    if standalone and missing:
        raise ValueError('CTA expression input requires ' + ', '.join(missing))
    specs = external_input_specs(args)
    if not any(fmt == 'cta_expression' for fmt, _, _ in specs):
        return
    if any(getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants', 'bam')) and not getattr(args, 'input_manifest', None):
        raise ValueError('Combine direct VCF/BAM and CTA expression in --input-manifest '
                         'to declare their shared patient, reference and genotype')
    if not getattr(args, 'mhc_predictor', None):
        raise ValueError('CTA expression inputs require --mhc-predictor')
    if (getattr(args, 'ensembl_release', None) is None
            and not getattr(args, 'host_reference', None)
            and any(fmt == 'cta_expression' and not d.get('host_reference') for fmt, _, d in specs)):
        raise ValueError('CTA expression inputs require --ensembl-release or a mapped host_reference')
    raw_policy = getattr(args, 'external_policy', None)
    if raw_policy is None:
        raw_policy = getattr(args, 'external_predictions', 'keep')
    if (normalize_external_prediction_mode(raw_policy) != 'input'
            or getattr(args, 'external_peptide_only', False)):
        raise ValueError('CTA expression inputs predict native proteins; --external-policy modes do not apply')
    if getattr(args, 'cta_no_gene_exclusions', False) and args.cta_exclude_gene_pattern:
        raise ValueError('--cta-no-gene-exclusions conflicts with --cta-exclude-gene-pattern')


def cta_options_from_args(args):
    """Translate the existing single-source flags into the manifest contract."""
    names = dict(measurement_level='expression_level', id_column='id_column',
                 value_column='value_column', expression_unit='expression_unit',
                 evidence_source='expression_source', evidence_version='expression_version',
                 assay='expression_assay', min_expression='min_expression')
    options = {key: getattr(args, 'cta_' + flag, None) for key, flag in names.items()}
    exclusions = {}
    if getattr(args, 'cta_no_gene_exclusions', False):
        exclusions['gene_patterns'] = []
    elif getattr(args, 'cta_exclude_gene_pattern', None) is not None:
        exclusions['gene_patterns'] = args.cta_exclude_gene_pattern
    if getattr(args, 'cta_allow_gene', None) is not None:
        exclusions['gene_exceptions'] = args.cta_allow_gene
    if exclusions:
        options['exclusion_policy'] = exclusions
    if getattr(args, 'hitlist_evidence_bundle', None):
        options['hitlist_evidence_bundle'] = str(args.hitlist_evidence_bundle)
    return options


def cta_expression_contract(options, scope, location):
    """Validate per-source options without annotation, admission or prediction."""
    names = {f.name for f in fields(CTAExpressionInput)} - {'sample_id'}
    allowed = names | {'min_expression', 'exclusion_policy', 'hitlist_evidence_bundle', 'overrides',
                       'evidence_snapshot', 'restriction_policy', 'restriction_evidence',
                       'selection_policy'}
    if not isinstance(options, dict) or set(options) - allowed:
        raise ValueError(f'{location}: invalid or unknown cta_expression options')
    missing = sorted(names - set(options))
    if missing:
        raise ValueError(f'{location}: CTA expression requires {", ".join(missing)}')
    minimum = options.get('min_expression')
    if isinstance(minimum, bool) or not isinstance(minimum, (int, float)):
        raise ValueError(f'{location}: CTA min_expression must be an explicit number')
    contract = CTAExpressionInput(sample_id=scope.sample_id, **{k: options[k] for k in names})
    policy = CTAAdmissionPolicy(minimum, contract.expression_unit)
    excluded = options.get('exclusion_policy',
                           None if scope.host_taxon_id is None else
                           {} if scope.host_taxon_id == 9606 and 'restriction_policy' not in options
                           else dict(gene_patterns=[], gene_exceptions=[]))
    # Manifest validation may precede reference resolution. Defer defaults.
    if excluded is not None or 'exclusion_policy' in options:
        if not isinstance(excluded, dict) or set(excluded) - {'gene_patterns', 'gene_exceptions'}:
            raise ValueError(f'{location}: invalid or unknown CTA exclusion_policy')
        if any(not isinstance(v, (list, tuple)) for v in excluded.values()):
            raise ValueError(f'{location}: CTA exclusions must be lists')
    exclusions = CTATargetExclusionPolicy(**excluded) if excluded is not None else None
    bundle = options.get('hitlist_evidence_bundle')
    if 'hitlist_evidence_bundle' in options and (not isinstance(bundle, str) or not bundle.strip()):
        raise ValueError(f'{location}: hitlist_evidence_bundle must be a nonempty path')
    snapshot = options.get('evidence_snapshot')
    if 'evidence_snapshot' in options and (not isinstance(snapshot, str) or not snapshot.strip()):
        raise ValueError(f'{location}: evidence_snapshot must be a nonempty path')
    from .species_cta import cta_overrides
    cta_overrides(options)
    restriction_options(options)
    return contract, policy, exclusions, bundle


def restriction_options(options):
    """Validate a declared common policy without acquiring any data/models."""
    from .cta_restriction import CTARestrictionPolicy
    record = options.get('restriction_policy')
    evidence = options.get('restriction_evidence')
    if record is None:
        if 'restriction_policy' in options or 'restriction_evidence' in options:
            raise ValueError('CTA restriction evidence requires an explicit policy object')
        return None, None
    if not isinstance(record, dict):
        raise ValueError('CTA restriction_policy must be an object')
    try:
        policy = CTARestrictionPolicy(**record)
    except TypeError as error:
        raise ValueError('Invalid CTA restriction policy fields') from error
    if 'restriction_evidence' in options and (not isinstance(evidence, str) or not evidence.strip()):
        raise ValueError('CTA restriction_evidence must be a nonempty path')
    if options.get('overrides') or options.get('hitlist_evidence_bundle'):
        raise ValueError('Common CTA restriction uses its declared evidence, without overrides or historical Hitlist bundles')
    return policy, evidence


@dataclass(frozen=True)
class CTAExpressionSource:
    """Experimental prepared admission evidence, before model acquisition."""

    admission: CTAExpressionResult
    provenance: InputProvenance
    bundle: dict | None = None
    target_reference: object | None = None

    @classmethod
    def load(cls, path, *, options, scope, genome, manifest_path=None, declarations=None, host_reference=None,
             sequence_bundle=None, target_reference=None, target_policy=None):
        if host_reference is not None:
            scope = host_reference.validate(scope, genome=genome, location=str(path))
        scope = resolve_host_scope(scope, genome, location=str(path))
        if scope.host_taxon_id is None:
            raise ValueError('CTA expression requires a resolved host species')
        if scope.host_taxon_id != 9606 and host_reference is None:
            raise ValueError('Nonhuman CTA expression requires a mapped host_reference '
                             'with species-specific evidence')
        contract, policy, exclusions, bundle_path = cta_expression_contract(options, scope, str(path))
        if bundle_path and scope.host_taxon_id != 9606:
            raise ValueError('Hitlist CTA bundles currently require the human expression contract')
        if genome is None and host_reference is None:
            raise ValueError('CTA expression requires a host annotation')
        if not scope.patient_id or not scope.mhc_alleles:
            raise ValueError('CTA expression requires declared patient_id and mhc_alleles')
        if genome is not None:
            assembly = resolved_reference_assembly(genome)
            scope = combine_scopes(scope, InputScope(
                reference_assembly=str(assembly) if assembly else None,
                annotation=str(genome.annotation_name) + ':' + str(genome.annotation_version)), str(path))
        validate_input_scopes([InputProvenance('validation', 'cta_expression', str(path), '', scope)],
                              genome=genome, host_reference=host_reference)
        from .species_cta import cta_overrides
        restriction_policy, restriction_evidence = restriction_options(options)
        if sequence_bundle is not None:
            if any(options.get(key) for key in ('restriction_policy', 'restriction_evidence', 'evidence_snapshot', 'overrides', 'exclusion_policy')):
                raise ValueError('Current CTA sequence policy cannot be combined with legacy admission overrides')
            from .cta_targeting import admit_expression, load_bundle
            target_reference = target_reference or load_bundle(sequence_bundle)
            admission = admit_expression(
                path, contract, policy, target_reference, scope, target_policy=target_policy)
        else:
            effective_selection_policy = options.get('selection_policy')
            if effective_selection_policy is None and options.get('overrides'):
                effective_selection_policy = 'legacy'
            admission = admit_cta_expression(path, input_contract=contract, admission_policy=policy,
                                        exclusion_policy=exclusions, genome=genome, host_reference=host_reference,
                                        overrides=cta_overrides(options), evidence_snapshot=options.get('evidence_snapshot'),
                                        restriction_policy=restriction_policy, restriction_evidence=restriction_evidence,
                                        selection_policy=effective_selection_policy)
        bundle = load_hitlist_bundle(bundle_path, admission) if bundle_path else None
        identity = dict(admission=to_native_json(admission), scope=scope_dict(scope),
                        bundle_manifest=bundle['manifest'] if bundle is not None else None)
        provenance = InputProvenance(
            input_id='cta:' + hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest(),
            source_format='cta_expression', path=str(path), content_sha256=admission.input_sha256,
            scope=scope, manifest_path=str(Path(manifest_path).resolve()) if manifest_path else None,
            manifest_declarations=dict(declarations or {}))
        return cls(admission, provenance, bundle, target_reference)


def load_hitlist_bundle(path, admission):
    """Capture the verified public contract, retaining rejected evidence too."""
    from importlib.metadata import version
    from hitlist.evidence_bundle import verify_evidence_bundle
    directory = Path(path)
    manifest = verify_evidence_bundle(directory)
    if manifest['kind'] != 'cta_expression':
        raise ValueError('Expected a Hitlist CTA-expression evidence bundle')
    expression = manifest['expression']
    contract = admission.input_contract
    expected = dict(level=contract.measurement_level, id_column=contract.id_column,
                    tpm_column=contract.value_column, units=contract.expression_unit,
                    ensembl_release=int(admission.annotation_version))
    if expression.get('oncoref_version') != version('oncoref'):
        raise ValueError('Hitlist bundle and CTA admission use different OncoRef reference versions')
    if (expression['input']['sha256'] != admission.input_sha256
            or any(expression.get(k) != v for k, v in expected.items())):
        raise ValueError('Hitlist bundle expression/reference contract differs from this input')
    bundle_cta_policy = expression.get('cta_policy')
    target_ref = getattr(admission, 'target_reference', None) or {}
    admission_ts = target_ref.get('target_selection')
    if admission_ts is not None:
        if bundle_cta_policy is None or bundle_cta_policy.get('selector') != 'target_selection':
            raise ValueError('Hitlist bundle CTA policy differs from target_selection CTA admission')
        if bundle_cta_policy.get('policy_id') != admission_ts.get('policy_id'):
            raise ValueError('Hitlist bundle and CTA admission use different target_selection policy IDs')
    elif bundle_cta_policy is not None and bundle_cta_policy.get('selector') == 'target_selection':
        raise ValueError('Hitlist target_selection CTA bundle requires target_selection CTA admission')
    artifacts = {}
    files = {}
    for name in manifest['artifacts']:
        file = directory / name
        raw = file.read_bytes()
        if hashlib.sha256(raw).hexdigest() != manifest['artifacts'][name]['sha256']:
            raise ValueError('Hitlist evidence artifact changed during capture: ' + name)
        files[name] = base64.b64encode(raw).decode('ascii')
        if file.suffix == '.parquet':
            # Pandas JSON normalizes nullable scalars and list-valued columns.
            frame = pd.read_parquet(io.BytesIO(raw))
            artifacts[name] = dict(columns=list(frame.columns),
                                   rows=json.loads(frame.to_json(orient='records') or '[]'))
        else:
            artifacts[name] = raw.decode('utf8')
    # Catch concurrent edits between verification and capture.
    if manifest != verify_evidence_bundle(directory):
        raise ValueError('Hitlist evidence changed during capture')
    return dict(manifest=manifest, artifacts=artifacts, files_base64=files)


def write_cta_admissions(args, sources):
    """Write source-specific admission records without merging their decisions."""
    if not sources:
        return
    explicit = getattr(args, 'output_cta_admission', None)
    directory = getattr(args, 'output_dir', None)
    if explicit and len(sources) != 1:
        raise ValueError('--output-cta-admission requires one CTA expression input; '
                         'use --output-dir for separate per-source files')
    if not explicit and not directory:
        return
    for source in sources:
        if explicit:
            path = Path(explicit)
        elif len(sources) == 1:
            assert directory is not None
            path = Path(directory) / 'cta_admission.json'
        else:
            assert directory is not None
            digest = source.provenance.input_id.split(':', 1)[1]
            path = Path(directory) / 'cta_admissions' / (digest + '.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        source.admission.save(path)


def prepare_cta_report(args, genome, epitope_config=None):
    """Compatibility entry point using the shared input preparation API."""
    from mhctools.cli import mhc_alleles_from_args
    from .external_rescoring import external_input_specs, read_reports
    validate_cta_args(args)
    specs = external_input_specs(args)
    if len(specs) != 1 or specs[0][0] != 'cta_expression':
        raise ValueError('prepare_cta_report requires one CTA expression input')

    def factory(scope):
        args.mhc_alleles = ','.join(scope.mhc_alleles)
        args.mhc_alleles_file = None
        from .prediction_policy import configured_prediction_models
        return TopiaryPredictor(models=configured_prediction_models(args, scope.mhc_alleles))

    return read_reports(
        [(fmt, path) for fmt, path, _ in specs], scopes=[s for _, _, s in specs],
        genome=genome, epitope_config=epitope_config, antigen_predictor_factory=factory,
        antigen_alleles=normalize_alleles(mhc_alleles_from_args(args), 'CTA patient genotype'),
        cta_admission_writer=lambda sources: write_cta_admissions(args, sources))[0]


def predict_cta_source(source, predictor, *, genome, epitope_config=None, host_reference=None):
    """Predict admitted occurrences, retaining every source admission decision."""
    admission, provenance, bundle = source.admission, source.provenance, source.bundle
    contract = admission.input_contract
    antigens = {a.source_identifier: a for a in admission.admitted_antigens}
    decisions = {d.assessment.antigen.source_identifier: d for d in admission.decisions if d.status == 'admitted'}
    local_evidence = None

    def annotate(frame):
        nonlocal local_evidence
        frame['canonical_gene_id'] = [decisions[n].gene_identity['canonical_gene_id']
                                      for n in frame.source_sequence_name]
        frame['transcript_id'] = [decisions[n].transcript_id for n in frame.source_sequence_name]
        frame['cta_expression_value'] = [decisions[n].value for n in frame.source_sequence_name]
        frame['cta_expression_unit'] = contract.expression_unit
        frame['cta_expression_level'] = contract.measurement_level
        if contract.expression_unit == 'TPM':
            frame['cta_' + contract.measurement_level + '_tpm'] = frame.cta_expression_value
        frame['source_class'] = 'self'
        if epitope_config is not None and epitope_config.ms_evidence is not None:
            return  # The common MS lookup captures and annotates this frame.
        if bundle is None:
            local_evidence = capture_local_hitlist_evidence(frame.peptide, frame.allele)
        annotations = hitlist_annotations(frame.peptide, bundle, frame.allele,
                                         local_evidence=local_evidence)
        for name in annotations:
            frame[name] = annotations[name]

    if antigens:
        effective_self_matcher = (
            None
            if self_reference_matches is _DEFAULT_SELF_REFERENCE_MATCHES
            else self_reference_matches
        )
        dataset = predict_antigens(antigens, predictor, genome=genome, provenance=provenance,
                                   config=epitope_config, annotate=annotate,
                                   self_matcher=effective_self_matcher, host_reference=host_reference,
                                   cta_bundle=source.target_reference)
    else:
        from .epitope_dataset import EpitopeDataset
        dataset = EpitopeDataset.from_predictions((), config=epitope_config)
        dataset.host_reference = host_reference
        dataset.provenance = (provenance,)
        dataset.selection['antigen_inputs'] = {provenance.input_id: {}}
    # CTA proteins are encoded by the host; the antigen-aware self match
    # separately retains matches outside the declared CTA source exclusions.
    dataset.epitopes = tuple(replace(e, occurs_in_reference=True, source_class='self')
                             for e in dataset.epitopes)
    dataset.result.df['occurs_in_reference'] = True
    dataset.selection['antigen_inputs'][provenance.input_id].update({
        d.assessment.antigen.source_identifier: asdict(d.assessment.antigen)
        for d in admission.decisions if d.assessment is not None})
    dataset.selection['cta_expression_admission'] = to_native_json(admission)
    if getattr(admission, 'target_reference', None) is not None and 'bundle_id' in admission.target_reference:
        reference = admission.target_reference
        ref_record = dict(
            schema='vaxrank.oncoref_target_reference.v1', manifest=reference['manifest'],
            coverage=reference['coverage'])
        if reference.get('target_policy') is not None:
            ref_record['target_policy'] = reference['target_policy']
        if reference.get('target_selection') is not None:
            ref_record['target_selection'] = reference['target_selection']
        dataset.selection.setdefault('source_evidence', {})[reference['bundle_id']] = ref_record
    if bundle is not None:
        dataset.selection['hitlist_evidence_bundle'] = bundle
    if local_evidence is not None:
        dataset.selection['hitlist_local_evidence'] = local_evidence
    report_frame = dataset.report_frame()
    report_frame.attrs['cta_predictor'] = predictor
    return ExternalReport('cta_expression', provenance.path,
                          report_df=report_frame, epitopes=dataset.epitopes,
                          dataset=dataset, input_provenance=provenance)
