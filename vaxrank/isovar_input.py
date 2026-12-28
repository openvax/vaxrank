"""Run or replay Isovar sources through the native Vaxrank input pipeline."""

from contextlib import ExitStack
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace
from typing import Any
import gzip
import json

import msgspec

from .input_scope import InputScope, combine_scopes, scope_from_mapping
from .isovar_antigens import (
    antigens_from_fragments,
    antigens_from_isovar,
    fragments_for_isovar_result,
    is_isovar_result_document,
    isovar_result_family,
)
from .isovar_options import FAMILIES, IsovarSourceOptions, merge_options, producer_options, source_options
from .native_serialization import _json_loads


ISOVAR_INPUT_SCHEMA = 'vaxrank.isovar_input.v1'


def _read_json(path):
    path = Path(path)
    content = gzip.decompress(path.read_bytes()).decode() if path.suffix == '.gz' else path.read_text()
    return _json_loads(content)


def _configured_read_collector(family, settings):
    """Validate controls against the owner and preserve its family defaults."""
    from isovar import ReadCollector

    excluded = ('read_filter', 'clip_reference')
    baseline = ReadCollector.for_rna_paths() if family in ('viral', 'isoforms') else ReadCollector()
    names = producer_options(ReadCollector, {}, exclude=excluded)
    resolved = producer_options(
        ReadCollector,
        settings,
        exclude=excluded,
        defaults={name: getattr(baseline, name) for name in names},
        nullable=('read_end_profile',),
    )
    if resolved.get('read_end_profile') not in (None, 'auto'):
        raise ValueError(
            "ReadCollector.read_end_profile in options.reads must be null or 'auto'; "
            "pass custom ReadEndProfile objects directly to Isovar and replay the result"
        )
    return ReadCollector(**resolved), resolved


def _run_isovar_producer(family, *, inputs, options=None):
    """Run the underlying Isovar producer and return ``(raw_result, resolved_controls)``."""
    import isovar

    if family not in FAMILIES:
        raise ValueError('Unknown Isovar source family: ' + str(family))
    options = source_options(options)
    data = dict(inputs)
    read_families = ('variant_orfs', 'sv', 'viral', 'isoforms')
    if options.reads and family not in read_families:
        raise ValueError('ReadCollector controls apply only to variant_orfs, sv, viral and isoforms')
    if 'read_collector' in data:
        raise ValueError('Configure ReadCollector through options.reads, or reconstruct in Isovar and replay its result')
    if options.protein and family != 'variant_orfs':
        raise ValueError('ProteinSequenceCreator controls apply only to variant_orfs')
    resolved = dict(admission=msgspec.to_builtins(options.admission))
    if family in read_families:
        collector, reads = _configured_read_collector(family, options.reads)
        resolved['reads'] = reads
        if family != 'variant_orfs':
            data['read_collector'] = collector
        elif 'read_evidence' not in data:
            data['read_evidence'] = collector.read_evidence_for_variant(data['variant'], data.pop('bam'))
        elif 'bam' in data or options.reads:
            raise ValueError('Supplied ReadEvidence cannot also use BAM/ReadCollector controls')
    functions = dict(variant_orfs=isovar.reconstruct_variant_orfs, sv=isovar.reconstruct_sv_rna,
                     fusion=isovar.reconstruct_fusion, viral=isovar.reconstruct_viral_sequences,
                     isoforms=isovar.reconstruct_antigen_isoforms,
                     protein_hypotheses=isovar.export_protein_hypotheses)
    if family == 'variant_orfs':
        protein = producer_options(isovar.ProteinSequenceCreator, options.protein,
                                   defaults={'max_protein_sequences_per_variant': 0},
                                   nullable=('max_protein_sequences_per_variant',))
        if protein['max_protein_sequences_per_variant'] not in (0, None):
            raise ValueError('variant_orfs retains all reference models; protein count caps do not apply')
        data['protein_sequence_creator'] = isovar.ProteinSequenceCreator(**protein)
        resolved['protein'] = protein
    function = functions[family]
    # Data objects and paths have their own namespace, even when Isovar makes
    # them optional. This prevents ignored controls and accidental overrides.
    data_keys = ('bam', 'variant', 'read_evidence', 'reference_orfs', 'fusion', 'references', 'reads',
                 'targets', 'sample_id', 'source', 'genome_fasta', 'contigs', 'reference_identity',
                 'event_id', 'reference_name', 'donor', 'acceptor', 'regions', 'event_provenance',
                 'read_collector', 'protein_sequence_creator', 'isovar_results', 'alignment_header',
                 'library_index', 'read_filter_identity',
                 'germline_variants', 'co_somatic_variants', 'known_variants',
                 'cell_labels', 'base_quality_policy', 'rna_support_scopes', 'scratch_dir', 'reference_cache')
    controls = producer_options(function, options.reconstruction, exclude=data_keys,
                                nullable=('reference_profile',) if family == 'viral' else ())
    overlap = set(data).intersection(controls)
    if overlap:
        raise ValueError('Reconstruction controls belong in options, not inputs: ' + ', '.join(sorted(overlap)))
    resolved['reconstruction'] = controls
    return function(**data, **controls), resolved, options


def _fragment_candidate_ids(fragments) -> set[str]:
    ids: set[str] = set()
    for fragment in fragments:
        annotations = getattr(fragment, 'annotations', None) or {}
        cid = str(annotations.get('isovar_candidate_id') or getattr(fragment, 'fragment_id', '') or '')
        if cid:
            ids.add(cid)
    return ids


def _scope_candidate_mapping(mapping, candidate_ids: set[str]):
    if not mapping:
        return None
    scoped = {k: v for k, v in mapping.items() if k in candidate_ids}
    return scoped or None


def _validate_consumed_candidate_keys(
    candidate_attestations,
    candidate_normal_observations,
    seen_candidate_ids: set[str],
) -> None:
    unknown_att = set(candidate_attestations or ()) - seen_candidate_ids
    if unknown_att:
        raise ValueError(
            'Attestations name unknown Isovar candidates: ' + ', '.join(sorted(unknown_att))
        )
    unknown_norm = set(candidate_normal_observations or ()) - seen_candidate_ids
    if unknown_norm:
        raise ValueError(
            'Normal observations name unknown Isovar candidates: ' + ', '.join(sorted(unknown_norm))
        )


def reconstruct_isovar_antigens(family, *, inputs, options=None, scope=None, species='',
                                tumor_specificity=None, candidate_attestations=None, somatic=False,
                                normal_observations=(), candidate_normal_observations=None,
                                normal_conflict_policy='hold_for_review'):
    """Call a public Isovar producer and adapt its complete result.

    ``inputs`` contains the selected function's typed data arguments: for
    example a Varcode Variant, ReadEvidence and ORFdata TranscriptORFs for
    ``variant_orfs``. A BAM plus ReadCollector controls can replace supplied
    ReadEvidence. Functions, controls and evidence have the same names as the
    CLI source-file contract; no global Isovar state is modified.
    """
    result, resolved, options = _run_isovar_producer(family, inputs=inputs, options=options)
    dataset = antigens_from_isovar(result, scope=scope, species=species,
        somatic=somatic,
        tumor_specificity=tumor_specificity, candidate_attestations=candidate_attestations,
        normal_observations=normal_observations,
        candidate_normal_observations=candidate_normal_observations,
        normal_conflict_policy=normal_conflict_policy,
        options=IsovarSourceOptions(admission=options.admission))
    for evidence in dataset.source_evidence.values():
        evidence['reconstruction'] = dict(controls=resolved,
            versions={name: version(name) for name in ('isovar', 'varcode', 'orfdata')})
    return dataset


def _resolve_path(value, base):
    if not isinstance(value, str) or not value.strip():
        raise ValueError('Isovar input paths must be nonempty strings')
    return str((base / value).expanduser().resolve())


def _catalog_records_by_transcript(catalog):
    """Index ORFdata catalogue records by base transcript ID (primary + member transcripts)."""
    by_tid: dict[str, list[tuple[Any, bool]]] = {}
    for record in catalog.records:
        primary_base = str(record.transcript_id).split('.')[0]
        by_tid.setdefault(primary_base, []).append((record, False))
        seen_members = {primary_base}
        for member in getattr(record, 'members', ()) or ():
            member_base = str(member.transcript_id).split('.')[0]
            if member_base not in seen_members:
                seen_members.add(member_base)
                by_tid.setdefault(member_base, []).append((record, True))
    return by_tid


def _bind_catalog_orfs_for_transcript(catalog, transcript, *, records_by_tid=None):
    """Bind matching ORFdata catalogue records to ``transcript`` via ``varcode.bind_orf_reference``.

    Allows cross-annotation-release placement on the same genome assembly (e.g.
    an Ensembl 107/115 bundled catalogue evaluated against Ensembl 93 GRCh38)
    while still enforcing assembly, species, taxon, transcript-ID, spliced
    coding-path, and translated-protein agreement.
    """
    from orfdata.model import match_transcript_id
    from orfdata.reference import ReferenceContext, canonical_species
    from varcode import bind_orf_reference

    genome = transcript.genome
    reference_name = getattr(genome, 'reference_name', None)
    if reference_name != catalog.genome_build:
        raise ValueError('Catalogue transcript assembly mismatch')
    species = getattr(genome, 'species', None)
    if species is not None and canonical_species(species) != canonical_species(catalog.species):
        raise ValueError('Catalogue transcript species mismatch')
    resolved = ReferenceContext.from_genome(genome)
    if resolved.taxon_id != catalog.taxon_id:
        raise ValueError('Catalogue transcript taxon mismatch')

    index = records_by_tid if records_by_tid is not None else _catalog_records_by_transcript(catalog)
    base_tid = str(transcript.id).split('.')[0]
    candidates = index.get(base_tid, ())
    bound = []
    for record, is_member in candidates:
        if not is_member:
            if match_transcript_id(record.transcript_id, transcript) is not None:
                bound.append(
                    bind_orf_reference(
                        record,
                        transcript,
                        reference_name,
                        reference_context=resolved,
                    )
                )
        elif any(
            match_transcript_id(member.transcript_id, transcript) is not None
            for member in (getattr(record, 'members', ()) or ())
        ):
            bound.append(
                bind_orf_reference(
                    record,
                    transcript,
                    reference_name,
                    reference_context=resolved,
                    any_transcript=True,
                )
            )
    return tuple(bound)


def _reference_orfs(entries, genome, base):
    from orfdata import TranscriptORF, load_catalog
    if genome is None:
        raise ValueError('variant_orfs requests require a selected host annotation')
    references = []
    for entry in entries:
        entry = dict(entry)
        transcript = genome.transcript_by_id(entry.pop('transcript_id'))
        if 'catalog' in entry:
            path = _resolve_path(entry.pop('catalog'), base)
            checksum = entry.pop('expected_sha256')
            if entry:
                raise ValueError('Catalog ORFs accept transcript_id, catalog and expected_sha256 only')
            catalog = load_catalog(path, expected_sha256=checksum)
            references.extend(_bind_catalog_orfs_for_transcript(catalog, transcript))
        elif entry.get('annotated') is True:
            if set(entry) != {'annotated'}:
                raise ValueError('Annotated ORF requires only transcript_id and annotated: true')
            references.append(TranscriptORF.from_annotation(transcript))
        else:
            # Source-defined positions are validated and translated by ORFdata;
            # optional expected protein/source evidence must agree with them.
            references.append(TranscriptORF.at(transcript, **entry))
    return references


def resolve_cram_reference_input(inputs, base, *, pop=False):
    """Resolve an optional ``cram_reference`` or ``reference_filename`` path."""
    getter = inputs.pop if pop else inputs.get
    cram_ref = getter('cram_reference', None)
    ref_file = getter('reference_filename', None)
    resolved_cram = _resolve_path(cram_ref, base) if cram_ref is not None else None
    resolved_ref = _resolve_path(ref_file, base) if ref_file is not None else None
    if resolved_cram is not None and resolved_ref is not None and resolved_cram != resolved_ref:
        raise ValueError(
            'Specify cram_reference or reference_filename, not both with different paths'
        )
    return resolved_cram if resolved_cram is not None else resolved_ref


def _request_inputs(family, inputs, genome, base, stack):
    import isovar
    from isovar.cli.rna_args import alignment_file_from_args
    from isovar import NUM_RNA_DECOMPRESSION_THREADS
    data = dict(inputs)
    if family == 'protein_hypotheses':
        raise ValueError('Replay a protein_hypotheses result file; live exports accept typed IsovarResult objects in Python')
    if family == 'fusion':
        from isovar.fusion import fusion_from_dict
        fusion, references, reads = fusion_from_dict(data)
        return dict(fusion=fusion, references=references, reads=reads)
    bam_path = _resolve_path(data.pop('bam'), base)
    cram_ref = resolve_cram_reference_input(data, base, pop=True)
    viral_fasta = (
        _resolve_path(data['genome_fasta'], base)
        if family == 'viral' and data.get('genome_fasta') is not None
        else None
    )
    bam = stack.enter_context(alignment_file_from_args(
        SimpleNamespace(
            bam=bam_path,
            cram_reference=cram_ref,
            genome_fasta=viral_fasta,
            num_rna_decompression_threads=data.pop(
                'num_rna_decompression_threads', NUM_RNA_DECOMPRESSION_THREADS
            ),
        ),
        genome=genome,
    ))
    data['bam'] = bam
    if family == 'variant_orfs':
        from varcode import Variant
        data['reference_orfs'] = _reference_orfs(data['reference_orfs'], genome, base)
        data['variant'] = Variant(genome=genome, **data['variant'])
        if 'germline_vcf' in data:
            if 'germline_variants' in data or 'known_variants' in data:
                raise ValueError('Declare germline_vcf without germline_variants or known_variants')
            germline_vcf = data.pop('germline_vcf')
            if germline_vcf is not None:
                data['germline_variants'] = _resolve_path(germline_vcf, base)
        if 'co_somatic_vcf' in data:
            if 'co_somatic_variants' in data or 'known_variants' in data:
                raise ValueError('Declare co_somatic_vcf without co_somatic_variants or known_variants')
            co_somatic_vcf = data.pop('co_somatic_vcf')
            if co_somatic_vcf is not None:
                data['co_somatic_variants'] = _resolve_path(co_somatic_vcf, base)
        elif 'co_somatic_variants' in data and data['co_somatic_variants'] is not None:
            if 'known_variants' in data:
                raise ValueError('Declare co_somatic_variants without known_variants')
            data['co_somatic_variants'] = [
                Variant(genome=genome, **entry) if isinstance(entry, dict) else entry
                for entry in data['co_somatic_variants']
            ]
    elif family == 'sv':
        from isovar.sv_rna import sv_rna_input_from_dict
        event = data.pop('event')
        if isinstance(event, str):
            event = _read_json(_resolve_path(event, base))
        event = sv_rna_input_from_dict(event)
        if set(data).intersection(event):
            raise ValueError('Declare SV event identity once inside event')
        data.update(event)
    elif family == 'viral':
        data['genome_fasta'] = _resolve_path(data['genome_fasta'], base)
    elif family == 'isoforms':
        data['targets'] = [isovar.IsoformTarget(**{
            **row, 'reference': isovar.FusionReference(**row['reference'])}) for row in data['targets']]
    for key in ('scratch_dir', 'reference_cache'):
        if key in data:
            data[key] = _resolve_path(data[key], base)
    return data


def _reconstruct_catalog_input(inputs, genome, base, options, adapter):
    """Apply a bundled or pinned ORFdata catalogue to all overlapping VCF variants."""
    import isovar
    from varcode import load_vcf
    from orfdata import load_catalog
    from isovar.cli.rna_args import alignment_file_from_args
    from isovar import NUM_RNA_DECOMPRESSION_THREADS
    from .antigen_input import AntigenDataset
    allowed = {
        'vcf', 'bam', 'catalog', 'expected_sha256',
        'num_rna_decompression_threads', 'germline_vcf',
        'cram_reference', 'reference_filename',
    }
    catalog_spec = inputs.get('catalog')
    using_bundled = catalog_spec in ('bundled', True)
    required = {'vcf', 'bam', 'catalog'} if using_bundled else {'vcf', 'bam', 'catalog', 'expected_sha256'}
    if set(inputs) - allowed or not required <= set(inputs):
        raise ValueError(
            'Catalogue reconstruction requires vcf, bam, catalog (and expected_sha256 unless '
            'catalog="bundled"; optional: germline_vcf, cram_reference, reference_filename, '
            'num_rna_decompression_threads)'
        )
    if genome is None:
        raise ValueError('Catalogue reconstruction requires a selected host annotation')
    if using_bundled:
        catalog, _index = isovar.resolve_nc_orf_catalog('bundled', genome=genome)
        if catalog is None:
            raise ValueError(
                f'Bundled ORFdata ncORF catalogue does not match host annotation {getattr(genome, "reference_name", genome)!r}'
            )
    else:
        catalog = load_catalog(_resolve_path(catalog_spec, base), expected_sha256=inputs['expected_sha256'])
    variants = load_vcf(_resolve_path(inputs['vcf'], base), genome=genome)
    germline_vcf = inputs.get('germline_vcf')
    germline_path = _resolve_path(germline_vcf, base) if germline_vcf is not None else None
    germline_variants = load_vcf(germline_path, genome=genome) if germline_path is not None else None
    known_variants = (
        isovar.KnownVariants(somatic=variants, germline=germline_variants or ())
        if germline_variants is not None or len(variants) > 1
        else None
    )
    scope = adapter['scope']
    if not scope.sample_id:
        raise ValueError('Catalogue reconstruction requires a declared RNA sample_id')
    result = AntigenDataset({}, scope=scope)
    records_by_tid = _catalog_records_by_transcript(catalog)
    cram_ref = resolve_cram_reference_input(inputs, base)
    all_attestations = adapter.get('candidate_attestations')
    all_normals = adapter.get('candidate_normal_observations')
    seen_candidate_ids: set[str] = set()
    with alignment_file_from_args(
        SimpleNamespace(
            bam=_resolve_path(inputs['bam'], base),
            cram_reference=cram_ref,
            num_rna_decompression_threads=inputs.get(
                'num_rna_decompression_threads', NUM_RNA_DECOMPRESSION_THREADS
            ),
        ),
        genome=genome,
    ) as bam:
        for variant in variants:
            references = [
                orf
                for transcript in variant.transcripts
                for orf in _bind_catalog_orfs_for_transcript(
                    catalog, transcript, records_by_tid=records_by_tid
                )
            ]
            call_inputs = dict(variant=variant, bam=bam, reference_orfs=references,
                               sample_id=scope.sample_id, source=str(inputs['bam']))
            if known_variants is not None:
                call_inputs['known_variants'] = known_variants
            raw_result, resolved_controls, parsed_options = _run_isovar_producer(
                'variant_orfs', inputs=call_inputs, options=options
            )
            # Convert once (keeping partial/ambiguous candidates) so per-variant
            # attestation scoping sees the exact candidate set adapted below.
            fragments, raw_dict, source_family = fragments_for_isovar_result(
                raw_result, sample_hint=scope.sample_id
            )
            variant_cids = _fragment_candidate_ids(fragments)
            seen_candidate_ids.update(variant_cids)
            per_variant_adapter = dict(
                adapter,
                candidate_attestations=_scope_candidate_mapping(all_attestations, variant_cids),
                candidate_normal_observations=_scope_candidate_mapping(all_normals, variant_cids),
            )
            dataset = antigens_from_fragments(
                fragments,
                source_result=raw_dict,
                source_family=source_family,
                options=IsovarSourceOptions(admission=parsed_options.admission),
                **per_variant_adapter,
            )
            for evidence in dataset.source_evidence.values():
                evidence['reconstruction'] = dict(
                    controls=resolved_controls,
                    versions={name: version(name) for name in ('isovar', 'varcode', 'orfdata')},
                )
                if germline_path is not None:
                    evidence['reconstruction']['germline_vcf'] = germline_path
            for name, antigen in dataset.antigens.items():
                if name in result.antigens and result.antigens[name] != antigen:
                    raise ValueError('Catalogue variants produced conflicting candidate identities')
                result.antigens[name] = antigen
            result.source_evidence.update(dataset.source_evidence)
    if not result.source_evidence:
        raise ValueError('Catalogue reconstruction VCF contains no variants')
    _validate_consumed_candidate_keys(all_attestations, all_normals, seen_candidate_ids)
    return result


def load_isovar_input(path, *, scope=None, genome=None, options=None, configured_sources=None):
    """Read one source request/result, resolving file paths beside its envelope.

    Raw producer JSON is also accepted, with default held-out admission. The
    envelope adds scope, species, independent attestations and options. Saved
    results never run reconstruction or consult the current ORF annotation.
    """
    path = Path(path).resolve()
    document = _read_json(path)
    if not isinstance(document, dict):
        raise ValueError('Isovar input must be an object')
    if is_isovar_result_document(document):
        document = dict(schema=ISOVAR_INPUT_SCHEMA, result=document)
    if document.get('schema') != ISOVAR_INPUT_SCHEMA:
        raise ValueError('Expected ' + ISOVAR_INPUT_SCHEMA + ' or a supported Isovar result')
    allowed = {'schema', 'scope', 'species', 'somatic', 'tumor_specificity', 'candidate_attestations',
               'normal_observations', 'candidate_normal_observations', 'normal_conflict_policy',
               'options', 'result', 'reconstruct'}
    if set(document) - allowed:
        raise ValueError('Unknown Isovar input fields: ' + ', '.join(sorted(set(document) - allowed)))
    if ('result' in document) == ('reconstruct' in document):
        raise ValueError('Isovar input requires exactly one of result or reconstruct')
    scope = combine_scopes(scope or InputScope(), scope_from_mapping(document.get('scope', {}), str(path)), str(path))
    adapter = dict(scope=scope, species=document.get('species', ''),
                   somatic=document.get('somatic', False),
                   tumor_specificity=document.get('tumor_specificity'),
                   candidate_attestations=document.get('candidate_attestations'),
                   normal_observations=document.get('normal_observations', ()),
                   candidate_normal_observations=document.get('candidate_normal_observations'),
                   normal_conflict_policy=document.get('normal_conflict_policy', 'hold_for_review'))
    sources = configured_sources or {}
    if set(sources) - set(FAMILIES):
        raise ValueError('Unknown Isovar configured source families: ' + ', '.join(sorted(set(sources) - set(FAMILIES))))
    if 'result' in document:
        result = document['result']
        if isinstance(result, str):
            result = _read_json(_resolve_path(result, path.parent))
        family = isovar_result_family(result)
        resolved = merge_options(document.get('options'), sources.get(family), options)
        dataset = antigens_from_isovar(result, options=resolved, **adapter)
    else:
        request = document['reconstruct']
        if not isinstance(request, dict) or set(request) != {'family', 'inputs'} or request['family'] not in FAMILIES:
            raise ValueError('Isovar reconstruct requires a known family and inputs')
        family = request['family']
        resolved = merge_options(document.get('options'), sources.get(family), options)
        raw_inputs, base = request['inputs'], path.parent
        if isinstance(raw_inputs, str):
            input_path = Path(_resolve_path(raw_inputs, base))
            raw_inputs, base = _read_json(input_path), input_path.parent
        if family == 'variant_orfs' and 'vcf' in raw_inputs:
            dataset = _reconstruct_catalog_input(raw_inputs, genome, base, resolved, adapter)
        else:
            with ExitStack() as stack:
                data = _request_inputs(family, raw_inputs, genome, base, stack)
                dataset = reconstruct_isovar_antigens(family, inputs=data, options=resolved, **adapter)
        for evidence in dataset.source_evidence.values():
            evidence['reconstruction']['request'] = json.loads(json.dumps(request))
    return dataset


def nc_orf_antigens_from_isovar_results(
    isovar_results,
    *,
    scope=None,
    species='',
    somatic=False,
    options=None,
    tumor_specificity=None,
    candidate_attestations=None,
    normal_observations=(),
    candidate_normal_observations=None,
    normal_conflict_policy='hold_for_review',
):
    """Adapt bundled or explicit ``IsovarResult`` ncORF outputs into an ``AntigenDataset``.

    In Isovar >= 1.106.0, ``run_isovar(..., nc_orf_catalog="bundled")`` screens
    overlapping GRCh38 ORFdata ncORF/uORF models by default and attaches
    ``result.nc_orf_result["result"]`` and ``result.nc_orf_protein_candidates``.
    When an embedded ``nc_orf_result["result"]`` dict is present, it is adapted
    through :func:`antigens_from_isovar`; otherwise, live
    ``nc_orf_protein_candidates`` on ``IsovarResult`` are converted via
    :func:`topiary.nc_orf_fragments_from_isovar_result` and adapted through
    :func:`antigens_from_fragments`.
    """
    from topiary import nc_orf_fragments_from_isovar_result
    from .antigen_input import AntigenDataset

    resolved_scope = scope or InputScope()
    combined_scope = resolved_scope
    combined = AntigenDataset({}, scope=resolved_scope)
    seen_candidate_ids: set[str] = set()
    for isovar_result in isovar_results:
        nc_orf_result = getattr(isovar_result, 'nc_orf_result', None)
        inner = nc_orf_result.get('result') if isinstance(nc_orf_result, dict) else None
        if isinstance(inner, dict):
            fragments, raw_dict, source_family = fragments_for_isovar_result(
                inner, sample_hint=resolved_scope.sample_id or None
            )
            source_result_arg: Any = raw_dict
        elif getattr(isovar_result, 'nc_orf_protein_candidates', None):
            fragments = list(nc_orf_fragments_from_isovar_result(isovar_result))
            if not fragments:
                continue
            source_result_arg = None
            source_family = 'variant_orfs'
        else:
            continue
        result_cids = _fragment_candidate_ids(fragments)
        seen_candidate_ids.update(result_cids)
        dataset = antigens_from_fragments(
            fragments,
            source_result=source_result_arg,
            source_family=source_family,
            scope=resolved_scope,
            species=species,
            somatic=somatic,
            options=options,
            tumor_specificity=tumor_specificity,
            candidate_attestations=_scope_candidate_mapping(
                candidate_attestations, result_cids
            ),
            normal_observations=normal_observations,
            candidate_normal_observations=_scope_candidate_mapping(
                candidate_normal_observations, result_cids
            ),
            normal_conflict_policy=normal_conflict_policy,
        )
        combined_scope = combine_scopes(combined_scope, dataset.scope, 'Isovar ncORF results')
        for name, antigen in dataset.antigens.items():
            if name in combined.antigens and combined.antigens[name] != antigen:
                raise ValueError('Isovar ncORF results produced conflicting candidate identities')
            combined.antigens[name] = antigen
        combined.source_evidence.update(dataset.source_evidence)
    _validate_consumed_candidate_keys(
        candidate_attestations, candidate_normal_observations, seen_candidate_ids
    )
    return AntigenDataset(
        combined.antigens,
        scope=combined_scope,
        source_evidence=combined.source_evidence,
    )
