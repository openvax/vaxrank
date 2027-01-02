"""Experimental sequence/evidence inputs shared by all tumor antigen kinds."""

from dataclasses import asdict, dataclass, field, fields, replace
import hashlib
import json
from pathlib import Path

import msgspec
from topiary import TopiaryResult

from .allele_validation import parse_prediction_allele, validate_prediction_frame
from .cells import text as cell_text
from .epitope_config import EpitopeConfig
from .epitope_dataset import EpitopeDataset
from .file_digest import file_sha256
from .input_scope import (
    InputProvenance, InputScope, SHARED_FIELDS, combine_scopes,
    scope_from_mapping, scope_dict, provenance_columns, provenance_dict, validate_input_scopes, validate_host_taxon,
)
from .native_serialization import _json_loads, to_native_json
from .reference_proteome import self_reference_matches
from .rna_support import RNASupportArchive
from .vaccine_antigen import (
    AminoAcidInterval, TargetableMask, TumorSpecificityAttestation,
    TumorSpecificityEvidence, VaccineAntigen,
)


ANTIGEN_DATASET_SCHEMA = 'vaxrank.antigen_dataset.v1'


def _typed_record(cls, value):
    if not isinstance(value, dict):
        raise ValueError(cls.__name__ + ' must be an object')
    unknown = set(value) - {f.name for f in fields(cls)}
    if unknown:
        raise ValueError('Unknown ' + cls.__name__ + ' fields: ' + ', '.join(sorted(unknown)))
    return msgspec.convert(value, type=cls, strict=True)


def _antigen_from_dict(value):
    value = dict(value)
    value['targetable_mask'] = _typed_record(TargetableMask, {
        **value['targetable_mask'],
        'intervals': tuple(_typed_record(AminoAcidInterval, i) for i in value['targetable_mask']['intervals']),
    })
    attestation = dict(value.get('tumor_specificity', {
        'status': 'held_out', 'evidence_kind': 'missing_tumor_specificity',
        'evidence_source': 'Antigen input', 'rationale_code': 'missing_tumor_specificity',
        'requires_review': True}))
    attestation['evidence_records'] = tuple(
        _typed_record(TumorSpecificityEvidence, r) for r in attestation.get('evidence_records', ()))
    value['tumor_specificity'] = _typed_record(TumorSpecificityAttestation, attestation)
    if value.get('origin') is not None:
        from .antigen_origin import AntigenOrigin, CodingReference, VariantOrigin, GenomicEndpoint, JunctionOrigin
        origin = dict(value['origin'])
        for name, cls in (('variants', VariantOrigin), ('coding_references', CodingReference)):
            origin[name] = tuple(_typed_record(cls, row) for row in origin.get(name, ()))
        origin['junctions'] = tuple(_typed_record(JunctionOrigin, {**row,
            'left': _typed_record(GenomicEndpoint, row['left']),
            'right': _typed_record(GenomicEndpoint, row['right'])}) for row in origin.get('junctions', ()))
        value['origin'] = _typed_record(AntigenOrigin, origin)
    if 'normal_observations' in value:
        from .normal_observations import MatchedNormalObservation
        value['normal_observations'] = tuple(
            _typed_record(MatchedNormalObservation, obs)
            for obs in value.get('normal_observations', ())
        )
    return _typed_record(VaccineAntigen, value)


@dataclass
class AntigenDataset:
    """Named antigen sequences and admission evidence before prediction.

    ``scope`` declares the patient and host reference, independently of the
    source species on each antigen. ``provenance`` retains input history;
    it does not assign measurements from one source to another antigen.
    Admission decisions are supplied evidence, not inferred by this container.
    """

    antigens: dict[str, VaccineAntigen]
    scope: InputScope = field(default_factory=InputScope)
    provenance: tuple[InputProvenance, ...] = ()
    source_evidence: dict = field(default_factory=dict)

    def __post_init__(self):
        self.antigens = dict(self.antigens)
        if any(not isinstance(k, str) or not k.strip() for k in self.antigens):
            raise ValueError('Antigen record identifiers must be nonempty strings')
        if any(not isinstance(a, VaccineAntigen) for a in self.antigens.values()):
            raise TypeError('Antigen records must contain VaccineAntigen objects')
        self.scope = scope_from_mapping(scope_dict(self.scope), 'Antigen dataset')
        self.provenance = tuple(self.provenance)
        self.source_evidence = json.loads(json.dumps(self.source_evidence, allow_nan=False))
        if not isinstance(self.source_evidence, dict):
            raise ValueError('Source evidence must be an object keyed by identity')
        for source in self.provenance:
            combine_scopes(self.scope, source.scope, source.path, SHARED_FIELDS)

    def to_dict(self):
        """Return versioned JSON data without Python class metadata."""
        archive = RNASupportArchive()
        antigens = archive.encode_tree({
            key: {k: v for k, v in asdict(a).items()
                  if (k not in ("rna_support", "source_protein_offset", "origin",
                                "source_protein_sha256", "source_protein_length",
                                "normal_observations") or v)
                  and not (k == "source_protein_completeness" and v == "unassessed")}
            for key, a in self.antigens.items()
        })
        payload = dict(schema=ANTIGEN_DATASET_SCHEMA, scope=scope_dict(self.scope),
                       antigens=antigens,
                       provenance=[provenance_dict(p) for p in self.provenance],
                       **({'source_evidence': self.source_evidence} if self.source_evidence else {}))
        archive.write_to_payload(payload)
        return payload

    def save(self, path):
        """Write the same portable evidence format accepted by the CLI."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(self.to_dict(), indent=2, sort_keys=True, allow_nan=False) + '\n')

    @classmethod
    def load(cls, path):
        """Load a versioned antigen file without imports, prediction or annotation."""
        document = _json_loads(Path(path).read_text())
        if not isinstance(document, dict) or document.get('schema') != ANTIGEN_DATASET_SCHEMA:
            raise ValueError('Expected antigen schema: ' + ANTIGEN_DATASET_SCHEMA)
        allowed = {'schema', 'scope', 'antigens', 'provenance', 'source_evidence',
                   'rna_measurements', 'rna_sampling_profiles'}
        if set(document) - allowed:
            raise ValueError('Unknown antigen dataset fields')
        if not isinstance(document.get('antigens'), dict):
            raise ValueError('Antigens must be an object keyed by record identifier')
        archive = RNASupportArchive.from_payload(document)
        antigens = archive.decode_tree(document['antigens'])
        try:
            provenance = tuple(_typed_record(InputProvenance, {
                **p, 'scope': scope_from_mapping(p['scope'], 'Antigen provenance'),
                'observed_mhc_alleles': tuple(p.get('observed_mhc_alleles', ())),
            }) for p in document.get('provenance', ()))
            return cls({key: _antigen_from_dict(a) for key, a in antigens.items()},
                       scope_from_mapping(document.get('scope', {}), 'Antigen dataset'), provenance,
                       document.get('source_evidence', {}))
        except (TypeError, KeyError) as error:
            raise ValueError('Malformed antigen dataset: ' + str(error)) from error

    @classmethod
    def from_epitope_dataset(cls, dataset):
        """Export resolved source antigens, retaining distinct evidence and input history.

        This exports sequences and admission evidence, not prediction values,
        wild-type comparators or resolved design policies. Keep the native
        EpitopeDataset for replay. Unresolved table rows are not invented as
        antigen sequences.
        """
        antigens = {}
        catalogs = dataset.selection.get('antigen_inputs', {})
        for input_id, records in catalogs.items():
            for name, antigen in records.items():
                key = name if len(catalogs) == 1 else input_id + ':' + name
                antigens[key] = _antigen_from_dict(antigen)
        captured = {to_native_json(a) for a in antigens.values()}
        seen_ids = {id(a) for a in antigens.values()}
        for antigen in dataset.antigens.values():
            antigen_id = id(antigen)
            if antigen_id in seen_ids:
                continue
            seen_ids.add(antigen_id)
            payload = to_native_json(antigen)
            if payload in captured:
                continue
            captured.add(payload)
            identity = hashlib.sha256(payload.encode()).hexdigest()
            antigens[identity] = antigen
        scope = InputScope()
        for source in dataset.provenance:
            scope = combine_scopes(scope, source.scope, source.path, SHARED_FIELDS)
        return cls(antigens, scope, dataset.provenance, dataset.selection.get('source_evidence', {}))

    def validate_for_prediction(self, genome, *, host_reference=None):
        """Check the common prediction contract before acquiring models."""
        if not self.antigens and not self.source_evidence:
            raise ValueError('Antigen input contains no resolved sequences')
        scope = self.scope
        if host_reference is not None:
            scope = host_reference.validate(scope, genome=genome)
            for antigen in self.antigens.values():
                host_reference.validate_antigen(antigen)
        elif scope.host_reference_sha256 is not None:
            raise ValueError('Antigen input requires its declared host_reference snapshot')
        missing = [name for name in ('patient_id', 'reference_assembly', 'mhc_alleles')
                   if getattr(scope, name) is None]
        if missing:
            message = (
                'Antigen prediction requires declared ' + ', '.join(missing)
                + ". Declare them in the antigen input's scope or in an --input-manifest"
            )
            if 'mhc_alleles' in missing:
                message += ' (or pass --mhc-alleles for alleles)'
            if 'patient_id' in missing:
                message += '; --output-patient-id only labels the report and does not declare patient_id'
            raise ValueError(message + '.')
        if scope.sample_id:
            for antigen in self.antigens.values():
                antigen.validate_evidence_sample(scope.sample_id)
        if genome is None and host_reference is None:
            raise ValueError('New antigen predictions require a host annotation for exact-self assessment')
        validate_input_scopes([InputProvenance('validation', 'antigens', '', '', scope)],
                              genome=genome, host_reference=host_reference)
        if genome is None:
            return scope
        release = getattr(genome, 'release', None)
        annotation = ('ensembl:' + str(release) if release is not None else
                      str(genome.annotation_name) + ':' + str(genome.annotation_version))
        return combine_scopes(scope, InputScope(annotation=annotation), 'Selected host annotation')

    def prediction_provenance(self, *, genome=None, path='', manifest_path=None,
                              manifest_declarations=None, host_reference=None):
        """Resolve identity and scope before acquiring prediction models."""
        scope = self.validate_for_prediction(genome, host_reference=host_reference)
        resolved = dict(self.to_dict(), scope=scope_dict(scope))
        digest = hashlib.sha256(json.dumps(resolved, sort_keys=True, allow_nan=False).encode()).hexdigest()
        return InputProvenance(
            input_id='antigens:' + digest, source_format='antigens', path=str(path),
            content_sha256=file_sha256(path) if path else digest,
            scope=scope,
            manifest_path=str(Path(manifest_path).resolve()) if manifest_path else None,
            manifest_declarations=dict(manifest_declarations or {}),
            report_declarations={'input_history': [provenance_dict(p) for p in self.provenance]})

    def predict(self, predictor, *, genome=None, config=None, path='', host_reference=None,
                patient_backgrounds=None):
        """Predict native occurrences through Topiary and return shared evidence.

        ``patient_backgrounds`` accepts a list of exact Isovar pair exports,
        paths or PatientBackgroundPairs, one per sample/read set. The config
        must select the matching patient-background baseline. Comparisons apply
        only to exact retained Isovar protein-hypothesis contexts.
        """
        if host_reference is not None:
            from .host_reference import HostReference
            host_reference = HostReference.load(host_reference)
        provenance = self.prediction_provenance(genome=genome, path=path, host_reference=host_reference)
        return predict_antigens(self.antigens, predictor, genome=genome,
                                provenance=provenance, config=config, host_reference=host_reference,
                                source_evidence=self.source_evidence, patient_backgrounds=patient_backgrounds)


def antigens_from_variant(variant, *, extra_orfs=(), germline=None, padding_around_mutation=11,
                          scope=None, species='', extra_scorers=()):
    """Collect transcript and additional ORF predictions for one DNA allele.

    Parameters
    ----------
    variant : varcode.Variant
        Annotated allele with a live genome.
    extra_orfs : iterable
        Bound ORFdata models for Varcode to evaluate alongside transcripts.
    germline : varcode.GermlineContext, optional
        Patient background for paired baseline and mutant products.
    padding_around_mutation : int
        Amino acids of context requested from Topiary on each side.
    scope : InputScope, optional
        Sample and reference declarations.
    species : str
        Source species.
    extra_scorers : sequence of orfdata.models.SiteScorer, optional
        Reusable local initiation scorers for both products, such as TITER.

    Returns
    -------
    AntigenDataset
        Distinct model outcomes for review. Predictions alone supply neither
        observed RNA support nor a tumor specificity attestation.
    """
    from topiary import VariantReport, fragments_from_effects
    from .antigen_origin import AntigenOrigin, CodingReference, VariantOrigin

    allele = VariantOrigin.from_variant(variant)
    scope = combine_scopes(scope or InputScope(), InputScope(reference_assembly=allele.reference_assembly),
                           'Varcode variant')
    effects = variant.effects(extra_orfs=list(extra_orfs), germline=germline)
    report = VariantReport(assess_initiation=True, initiation_scorers=extra_scorers)
    fragments = fragments_from_effects(effects, padding_around_mutation, variant_report=report)
    transcripts = {f.transcript_id for f in fragments}
    boundaries = {}
    for context in variant.exon_contexts():
        transcript_id = context.transcript.id
        if transcript_id in transcripts:
            boundaries.setdefault(transcript_id, []).append({
                side: [dict(exon_number=b.exon_number, position=b.position, keeps=b.keeps) for b in candidates]
                for side, candidates in (('upstream', context.upstream_boundaries),
                                         ('downstream', context.downstream_boundaries))})

    evidence: dict = dict(variant=asdict(allele), exon_boundaries=boundaries, fragments={}, orf_models=[])
    antigens = {}
    for fragment in fragments:
        key = fragment.fragment_id
        if key in evidence['fragments']:
            raise ValueError('Duplicate Topiary fragment identity: ' + key)
        record = fragment.to_dict()
        info = record['annotations'] = dict(record['annotations'])
        model = info.pop('varcode_orf_annotation', None)
        if model is not None:
            # Several phase outcomes share one complete paired-product archive.
            if model not in evidence['orf_models']:
                evidence['orf_models'].append(model)
            info['orf_model_index'] = evidence['orf_models'].index(model)
        evidence['fragments'][key] = record
    identity = 'topiary:' + hashlib.sha256(json.dumps(evidence, sort_keys=True, allow_nan=False).encode()).hexdigest()
    for fragment in fragments:
        info = fragment.annotations
        orf_id = info.get('orf_id')
        coding = CodingReference(kind='extra_orf' if orf_id else 'annotated', orf_id=orf_id,
            source_transcript_id=fragment.transcript_id, orf_type=info.get('orf_biotype'), source=info.get('orf_source'))
        antigens[fragment.fragment_id] = VaccineAntigen(
            kind='SV' if allele.variant_type == 'SV' else 'mutation', amino_acids=fragment.sequence,
            origin=AntigenOrigin(variants=(allele,), coding_references=(coding,)),
            targetable_mask=TargetableMask(tuple(AminoAcidInterval(*i) for i in fragment.target_intervals)),
            tumor_specificity=TumorSpecificityAttestation(status='held_out', evidence_kind='dna_prediction',
                evidence_source='Varcode', rationale_code='missing_tumor_specificity', requires_review=True),
            gene_name=fragment.gene or '', gene_id=fragment.gene_id or '', species=species,
            transcript_ids=(fragment.transcript_id,) if fragment.transcript_id else (),
            protein_ids=(orf_id,) if orf_id else (), source_identifier=fragment.fragment_id,
            source_protein_offset=info.get('_subsequence_offset', 0),
            source_metadata=(('topiary_fragment_id', fragment.fragment_id),
                             ('topiary_source_type', fragment.source_type), ('topiary_evidence_id', identity)))
    return AntigenDataset(antigens, scope=scope, source_evidence={identity: evidence})


def _batched_self_matches(frame, antigens, genome):
    """Share exhaustive queries, retaining each source's own match metadata."""
    grouped_peptides = {}
    for name, peptide in zip(
        frame['source_sequence_name'].tolist(),
        frame['peptide'].tolist(),
    ):
        if name is not None and name == name:
            grouped_peptides.setdefault(name, {})[peptide] = None
    queries = {name: tuple(peptides) for name, peptides in grouped_peptides.items()}
    groups = {}
    for name, peptides in queries.items():
        antigen = antigens[name]
        excluded = antigen.self_reference_excluded_gene_ids
        for exclusions in (excluded, ()) if excluded else ((),):
            key = (antigen.kind, exclusions)
            if key not in groups:
                groups[key] = (replace(antigen, self_reference_excluded_gene_ids=exclusions), {})
            groups[key][1].update(dict.fromkeys(peptides))
    answers = {key: self_reference_matches(peptides, antigen, genome)
               for key, (antigen, peptides) in groups.items()}
    matches, host_matches = {}, {}
    for name, peptides in queries.items():
        antigen = antigens[name]
        matches[name] = {p: answers[(antigen.kind, antigen.self_reference_excluded_gene_ids)][p]
                         for p in peptides}
        host_matches[name] = {p: answers[(antigen.kind, ())][p] for p in peptides}
    return matches, host_matches


def predict_antigens(antigens, predictor, *, genome, provenance, config=None,
                     annotate=None, self_matcher=None, host_reference=None, source_evidence=None,
                     patient_backgrounds=None, cta_bundle=None, allow_empty_predictions=False,
                     raw_predictions_out=None, window_scope='saved_input',
                     context_source='saved_input'):
    """Shared native-protein prediction for source-specific admission adapters.

    ``annotate`` may add source evidence columns to the prediction frame before
    scoring. It must not change sequence coordinates or measurements.
    Distinct source names and repeated native occurrences remain distinct.
    """
    from .patient_background import load_patient_backgrounds, attach_antigen_backgrounds
    config = config or EpitopeConfig()
    patient_backgrounds = load_patient_backgrounds(patient_backgrounds, config)
    if config.cta_sequence_bundle is not None and any(a.kind == 'CTA' for a in antigens.values()):
        from .cta_targeting import load_bundle, bundle_scope
        cta_bundle = cta_bundle or load_bundle(config.cta_sequence_bundle)
        combine_scopes(provenance.scope, bundle_scope(cta_bundle), 'OncoRef sequence bundle')
    batch_reference_queries = self_matcher is None and host_reference is None
    if host_reference is not None:
        from .host_reference import HostReference
        host_reference = HostReference.load(host_reference)
        provenance = replace(provenance, scope=host_reference.validate(provenance.scope, genome=genome))
        for antigen in antigens.values():
            host_reference.validate_antigen(antigen)

        def _host_self_matcher(peptides, antigen, genome):
            return host_reference.matches(peptides, antigen)

        self_matcher = _host_self_matcher
    elif provenance.scope.host_reference_sha256 is not None:
        raise ValueError('Prediction requires its declared host_reference snapshot')
    validate_input_scopes([provenance], genome=genome, host_reference=host_reference)
    self_matcher = self_matcher or self_reference_matches
    alleles = provenance.scope.mhc_alleles
    if not alleles:
        raise ValueError('Antigen prediction requires a declared patient genotype')
    if not antigens and source_evidence:
        dataset = EpitopeDataset.from_predictions((), config=config)
        dataset.host_reference = host_reference
        dataset.provenance = (provenance,)
        dataset.selection['antigen_inputs'] = {provenance.input_id: {}}
        dataset.selection['source_evidence'] = source_evidence
        if config.comparison_reference == 'patient_background':
            attach_antigen_backgrounds(dataset, predictor, patient_backgrounds, source_evidence)
        return dataset
    from .epitope_logic import (
        predict_candidate_fragments,
        predict_candidate_sequences,
        prediction_window_for_antigen,
        predictor_uses_fragment_path,
        rebase_windowed_prediction_frame,
    )
    pred_antigens: dict[str, VaccineAntigen] = {}
    slice_offset_by_name: dict[str, int] = {}
    full_intervals_by_name: dict[str, str] = {}
    for name, antigen in antigens.items():
        pred_window = (
            prediction_window_for_antigen(antigen)
            if config.ms_evidence is None
            else None
        )
        if pred_window is not None:
            pred_antigens[name] = antigen.sliced(pred_window[0], pred_window[1])
            slice_offset_by_name[name] = pred_window[0]
            full_intervals_by_name[name] = json.dumps(
                [(i.start, i.end) for i in antigen.targetable_mask.intervals]
            )
        else:
            pred_antigens[name] = antigen
    if predictor_uses_fragment_path(predictor):
        fragments = [
            antigen.to_protein_fragment(
                name,
                sample_name=provenance.scope.sample_id,
                window_scope=window_scope,
                context_source=context_source,
            )
            for name, antigen in pred_antigens.items()
        ]
        frame = predict_candidate_fragments(
            predictor,
            fragments,
            host_taxon_id=provenance.scope.host_taxon_id,
        )
    else:
        frame = predict_candidate_sequences(
            predictor,
            {name: a.amino_acids for name, a in pred_antigens.items()},
            host_taxon_id=provenance.scope.host_taxon_id,
        )
    if slice_offset_by_name and not frame.empty:
        frame = rebase_windowed_prediction_frame(
            frame,
            slice_offset_by_name,
            full_intervals_by_name,
        )
    if raw_predictions_out is not None and not frame.empty:
        raw_predictions_out.append(frame.copy())
    if config.ms_evidence is not None:
        from .ms_lookup import complete_candidate_frame
        frame = complete_candidate_frame(frame, {n: a.amino_acids for n, a in antigens.items()},
                                         predictor, alleles=alleles)
    if frame.empty:
        if not allow_empty_predictions:
            raise ValueError('Antigen predictor returned no peptide measurements')
        dataset = EpitopeDataset.from_predictions((), config=config)
        dataset.antigens = {
            provenance.input_id + ':unmeasured:' + name: antigen
            for name, antigen in antigens.items()
        }
        dataset.provenance = (provenance,)
        dataset.host_reference = host_reference
        dataset.selection['antigen_inputs'] = {
            provenance.input_id: {name: asdict(a) for name, a in antigens.items()}
        }
        if source_evidence:
            dataset.selection['source_evidence'] = source_evidence
        if config.comparison_reference == 'patient_background':
            attach_antigen_backgrounds(dataset, predictor, patient_backgrounds, source_evidence)
        return dataset
    frame = frame.reset_index(drop=True)
    validate_prediction_frame(
        frame,
        'Native antigen prediction',
        kind_support=getattr(predictor, 'kind_support', None),
    )
    reference = host_reference.proteome.reference if host_reference is not None else genome
    validate_host_taxon(provenance.scope, reference, 'Native antigen predictor output',
                        [a for a in frame.allele if cell_text(a)])
    if any(cell_text(a) and parse_prediction_allele(cell_text(a)) not in alleles for a in frame.allele):
        raise ValueError('Antigen predictor returned an allele outside the declared patient genotype')
    if not set(frame.source_sequence_name) <= set(antigens):
        raise ValueError('Antigen predictor returned an unknown source sequence')
    for column, values in {
        'source_sequence': [antigens[n].amino_acids for n in frame.source_sequence_name],
        'gene_id': [antigens[n].gene_id for n in frame.source_sequence_name],
        'gene_name': [antigens[n].display_gene_name for n in frame.source_sequence_name],
        'source_species': [antigens[n].species for n in frame.source_sequence_name],
    }.items():
        frame[column] = values
    frame['sample_name'] = provenance.scope.sample_id
    # Establish native occurrences before adding evidence that can differ by
    # allele. Generic source grouping treats such annotations as distinct
    # observations, while these rows describe one known protein occurrence.
    adapted = EpitopeDataset.from_topiary(
        TopiaryResult(frame), label=provenance.input_id, source_antigens=antigens)
    if annotate is not None:
        annotate(frame)
    ms_lookup = None
    if config.ms_evidence is not None:
        from .ms_lookup import MSLookup
        ms_lookup = MSLookup(config.ms_evidence)
        ms_lookup(frame)

    occurrence_id_cache: dict[tuple[str, str, int], str] = {}

    def occurrence_id(name, peptide, offset):
        key = (name, peptide, int(offset))
        cached = occurrence_id_cache.get(key)
        if cached is None:
            cached = provenance.input_id + ':' + hashlib.sha256(
                json.dumps([name, peptide, key[2]]).encode()).hexdigest()
            occurrence_id_cache[key] = cached
        return cached

    src_names = frame['source_sequence_name'].tolist()
    peptides_col = frame['peptide'].tolist()
    offsets_col = frame['peptide_offset'].tolist()
    frame['prediction_id'] = [
        occurrence_id(name, pep, off)
        for name, pep, off in zip(src_names, peptides_col, offsets_col)
    ]
    candidates = tuple(replace(e, prediction_id=occurrence_id(e.source_name, e.sequence, e.offset))
                       for e in adapted.epitopes)
    dataset = EpitopeDataset.from_predictions(candidates, result=TopiaryResult(frame))
    for name, value in provenance_columns(provenance).items():
        dataset.result.df[name] = value
    dataset.result.df['input_source'] = provenance.input_id
    dataset.result.df['input_format'] = provenance.source_format
    dataset.result.df['input_path'] = provenance.path
    if ms_lookup is not None:
        dataset.selection['hitlist_local_queries'] = ms_lookup.queries
    dataset.antigens = {e.prediction_id: antigens[e.source_name] for e in candidates}
    # Preserve sequences for which the predictor emitted no observations too.
    observed = {e.source_name for e in candidates}
    dataset.antigens.update({provenance.input_id + ':unmeasured:' + name: a
                            for name, a in antigens.items() if name not in observed})
    reference_antigens = {name: antigen for name, antigen in antigens.items()
                          if cta_bundle is None or antigen.kind != 'CTA'}
    reference_frame = frame[frame.source_sequence_name.isin(reference_antigens)]
    if batch_reference_queries:
        matches, host_matches = _batched_self_matches(reference_frame, reference_antigens, genome)
    else:
        matches = {name: self_matcher(frame.loc[frame.source_sequence_name.eq(name), 'peptide'], antigen, genome)
                   for name, antigen in reference_antigens.items() if name in observed}
        host_matches = {name: self_matcher(
            frame.loc[frame.source_sequence_name.eq(name), 'peptide'],
            replace(antigen, self_reference_excluded_gene_ids=()), genome)
            if antigen.self_reference_excluded_gene_ids else matches[name]
            for name, antigen in reference_antigens.items() if name in observed}
    # The current bundle supplies both exact host occurrences and targeting
    # roles below. Do not also run the historical gene-exclusion self policy.
    for name, antigen in antigens.items():
        if name not in reference_antigens and name in observed:
            matches[name] = host_matches[name] = {
                p: antigen.self_reference_match(p, False)
                for p in frame.loc[frame.source_sequence_name.eq(name), 'peptide']}
            if host_reference is not None:
                host_matches[name] = host_reference.matches(
                    frame.loc[frame.source_sequence_name.eq(name), 'peptide'],
                    replace(antigen, self_reference_excluded_gene_ids=()))
    dataset.epitopes = tuple(replace(
        e, input_provenance=provenance, patient_alleles=alleles,
        occurs_in_reference=host_matches[e.source_name][e.sequence].occurs,
        occurs_in_non_CTA_reference=matches[e.source_name][e.sequence].occurs,
        self_reference_match=matches[e.source_name][e.sequence],
        host_reference_match=(host_matches[e.source_name][e.sequence]
                              if host_reference is not None else None)) for e in dataset.epitopes)
    dataset.result.df['occurs_in_reference'] = [
        host_matches[str(name)][str(pep)].occurs
        for name, pep in zip(src_names, peptides_col)
    ]
    dataset.result.df['occurs_in_non_CTA_reference'] = [
        matches[str(name)][str(pep)].occurs
        for name, pep in zip(src_names, peptides_col)
    ]
    dataset.provenance = (provenance,)
    dataset.host_reference = host_reference
    dataset.config = config or EpitopeConfig()
    dataset.selection['antigen_inputs'] = {provenance.input_id: {name: asdict(a) for name, a in antigens.items()}}
    if source_evidence:
        dataset.selection['source_evidence'] = source_evidence
    if config.comparison_reference == 'patient_background':
        attach_antigen_backgrounds(dataset, predictor, patient_backgrounds, source_evidence)
    if cta_bundle is not None:
        from .cta_targeting import apply_cta_targeting
        apply_cta_targeting(dataset, cta_bundle, target_policy=config.cta_target_policy)
    return dataset


def validate_antigen_args(args):
    from .external_rescoring import external_input_specs, normalize_external_prediction_mode
    specs = external_input_specs(args)
    if not any(fmt in ('antigens', 'isovar', 'fusions') for fmt, _, _ in specs):
        return
    if any(getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants', 'bam')) and not getattr(args, 'input_manifest', None):
        raise ValueError('Combine direct VCF/BAM and antigen/fusion inputs in --input-manifest '
                         'to declare their shared patient, reference and genotype')
    if not getattr(args, 'mhc_predictor', None):
        raise ValueError('Sequence/fusion inputs (--input-antigens, --input-isovar, --fusions) require --mhc-predictor for new predictions')
    raw_policy = getattr(args, 'external_policy', None)
    if raw_policy is None:
        raw_policy = getattr(args, 'external_predictions', 'keep')
    if (normalize_external_prediction_mode(raw_policy) != 'input'
            or getattr(args, 'external_peptide_only', False)):
        raise ValueError('Sequence/fusion inputs predict native sequences; --external-policy modes do not apply')


def antigen_report(inputs, predictor, *, genome, provenance, config=None, host_reference=None,
                   patient_backgrounds=None, cta_bundle=None, allow_empty_predictions=False):
    """Adapt validated sequences into the common report representation."""
    from .external_report import ExternalReport
    raw_frames = []
    dataset = predict_antigens(inputs.antigens, predictor, genome=genome,
                               provenance=provenance, config=config, host_reference=host_reference,
                               source_evidence=inputs.source_evidence, patient_backgrounds=patient_backgrounds,
                               cta_bundle=cta_bundle, allow_empty_predictions=allow_empty_predictions,
                               raw_predictions_out=raw_frames)
    return ExternalReport(provenance.source_format, provenance.path, report_df=dataset.report_frame(),
                          epitopes=dataset.epitopes, dataset=dataset,
                          input_provenance=provenance,
                          topiary_frames=tuple(raw_frames))
