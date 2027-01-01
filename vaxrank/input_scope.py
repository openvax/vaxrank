"""Shared patient/reference declarations, separate from measured evidence.

Manifest values are user declarations, not facts inferred from filenames or
prediction coverage. Explicit custom reference contexts remain portable.
"""

from dataclasses import asdict, dataclass, field, fields, replace
from functools import lru_cache
import json
from numbers import Integral, Real
from pathlib import Path
import re
from typing import Any, cast

import pandas as pd
from mhcgnomes import ParseError
from serializable import DataclassSerializable
import yaml
import yaml.resolver

from . import cells
from .allele_validation import parse_prediction_allele
from .file_digest import is_sha256_digest


MANIFEST_SCHEMA = "vaxrank.input_manifest.v1"
PROVENANCE_SCHEMA = "vaxrank.input_provenance.v1"


@dataclass(frozen=True)
class InputScope(DataclassSerializable):
    patient_id: str | None = None
    reference_assembly: str | None = None
    annotation: str | None = None
    mhc_alleles: tuple[str, ...] | None = None
    sample_id: str | None = None
    timepoint: str | None = None
    library_id: str | None = None
    host_taxon_id: int | None = None
    mhc_species: tuple[str, ...] | None = None
    host_reference_sha256: str | None = None
    rna_evidence_extent: str | None = None

    def __post_init__(self):
        if self.rna_evidence_extent not in (None, 'whole_library', 'regional_subset', 'targeted'):
            raise ValueError('rna_evidence_extent must be whole_library, regional_subset or targeted')
        if self.host_taxon_id is not None and (
                type(self.host_taxon_id) is not int or self.host_taxon_id < 1):
            raise ValueError("host_taxon_id must be a positive integer NCBI taxonomy ID")
        if self.mhc_species is not None:
            object.__setattr__(self, 'mhc_species', normalize_mhc_species(self.mhc_species))
        if self.host_reference_sha256 is not None and not is_sha256_digest(
                self.host_reference_sha256):
            raise ValueError('host_reference_sha256 must be a SHA-256')

    @classmethod
    def from_dict(cls, state_dict):
        return scope_from_mapping(state_dict, 'Input scope')


SCOPE_FIELDS = tuple(f.name for f in fields(InputScope))
DECLARATION_FIELDS = (*SCOPE_FIELDS, "host_species")
SPECIES_FIELDS = ("host_taxon_id", "mhc_species")
SPECIES_DECLARATIONS = (*SPECIES_FIELDS, "host_species")
SHARED_FIELDS = ("patient_id", "reference_assembly", "annotation", "mhc_alleles", *SPECIES_FIELDS,
                 "host_reference_sha256")
REQUIRED_POOLED_FIELDS = ("patient_id", "reference_assembly", "mhc_alleles")


@dataclass(frozen=True)
class InputProvenance(DataclassSerializable):
    input_id: str
    source_format: str
    path: str
    content_sha256: str
    scope: InputScope
    manifest_path: str | None = None
    manifest_declarations: dict = field(default_factory=dict)
    report_declarations: dict = field(default_factory=dict)
    observed_mhc_alleles: tuple[str, ...] = ()


def scope_dict(scope):
    """Keep historical identities unchanged when no host taxon was declared."""
    result = asdict(scope)
    for name in (*SPECIES_FIELDS, 'host_reference_sha256', 'rna_evidence_extent'):
        if result[name] is None:
            del result[name]
    return result


def provenance_dict(provenance):
    result = asdict(provenance)
    result['scope'] = scope_dict(provenance.scope)
    return result


def normalize_alleles(values, location):
    if not isinstance(values, (list, tuple)) or not values:
        raise ValueError(f"{location}: mhc_alleles must be a nonempty list, or null if unknown")
    try:
        return tuple(sorted({parse_prediction_allele(a) for a in values}))
    except (ParseError, TypeError, ValueError) as error:
        raise ValueError(f"{location}: invalid mhc_alleles: {error}") from error


def normalize_host_species(value):
    """Resolve a name or taxonomy ID to the canonical host taxon."""
    from orfdata.reference import species_taxon
    if isinstance(value, str):
        value = value.strip()
        value = int(value) if value.isdecimal() else species_taxon(value)
    if type(value) is not int or value < 1:
        raise ValueError('host_species requires a known species name or positive NCBI taxonomy ID')
    return value


def normalize_mhc_species(values):
    """Resolve an explicit repertoire, including transgenic/chimeric animals."""
    from mhcgnomes import Species
    from orfdata.reference import canonical_species
    if isinstance(values, (str, int)):
        values = [values]
    if not isinstance(values, (list, tuple)) or not values:
        raise ValueError('mhc_species requires a species name or taxonomy ID, or a nonempty list')
    result = set()
    for value in values:
        if isinstance(value, str):
            value = value.strip()
            if value.isdecimal():
                value = int(value)
        species = (_species_for_taxon(value) if type(value) is int else
                   Species.get(canonical_species(value).replace('_', ' ').capitalize())
                   if isinstance(value, str) else None)
        if species is None or species.is_group:
            raise ValueError(f'mhc_species requires a known concrete species, got {value!r}')
        result.add(species.name)
    return tuple(sorted(result))


def species_scope_from_args(args):
    return scope_from_mapping(
        {name: getattr(args, name, None) for name in SPECIES_DECLARATIONS}, 'CLI species')


def load_reference_context(value):
    """Load an explicit ORFdata context without guessing custom Genome metadata."""
    from orfdata import ReferenceContext
    if value is None:
        return None
    if isinstance(value, ReferenceContext):
        context = value
    else:
        if isinstance(value, dict):
            record = value
        elif isinstance(value, (str, Path)):
            with Path(value).open() as stream:
                record = json.load(stream)
        else:
            raise ValueError('reference_context requires an ORFdata ReferenceContext, serialized object or JSON file')
        if not isinstance(record, dict) or set(record) - {f.name for f in fields(ReferenceContext)}:
            raise ValueError('reference_context requires a serialized ORFdata ReferenceContext')
        try:
            context = ReferenceContext(**record)
        except (TypeError, ValueError) as error:
            raise ValueError(f'Invalid reference_context: {error}') from error
    if context.genome_build is None or context.annotation_name is None or context.annotation_version is None:
        raise ValueError('Direct reference_context requires assembly, annotation name and version')
    return context


def _context_scope(context):
    return InputScope(host_taxon_id=context.taxon_id,
                      reference_assembly=context.genome_build,
                      annotation=f'{context.annotation_name}:{context.annotation_version}')


def validate_prediction_species(args, references, alleles, location, *, state=None):
    """Check live candidate/junction queries before acquiring a model."""
    recorded_scope = (
        state.input_species_scope
        if state is not None and state.input_species_scope
        else getattr(args, '_input_species_scope', {})
    )
    scope = combine_scopes(scope_from_mapping(recorded_scope, location),
                           species_scope_from_args(args), location)
    context = load_reference_context(getattr(args, 'reference_context', None))
    if context is not None:
        scope = combine_scopes(scope, _context_scope(context), location)
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )
    host_reference = getattr(dataset, 'host_reference', None)
    if host_reference is not None:
        scope = host_reference.validate(scope, location=location)
    references = [reference for reference in references if reference is not None]
    if not references and host_reference is None:
        if context is not None:
            references = [context]
        elif scope.reference_assembly is not None:
            references = [scope.reference_assembly]
    fallback = host_reference.proteome.reference if host_reference is not None else context
    for reference in references or (fallback,):
        validate_host_taxon(scope, resolve_input_genome(reference), location, alleles,
                            reference_context=context)
        scope = resolve_host_scope(scope, context or reference, location=location)
    return scope


def with_species_declarations(declarations, scope, location):
    """Apply CLI assertions without replacing manifest or adapter options."""
    existing = scope_from_mapping(
        {k: v for k, v in declarations.items() if k in SPECIES_DECLARATIONS}, location)
    combined = combine_scopes(existing, scope, location, SPECIES_FIELDS)
    return {**declarations, **{k: list(v) if isinstance(v, tuple) else v
                              for k, v in scope_dict(combined).items()
                              if k in SPECIES_FIELDS}}


def scope_from_mapping(values, location):
    """Validate declaration types without guessing missing identifiers."""
    values = dict(values)
    host_species = values.pop('host_species', None)
    if host_species is not None:
        taxon = normalize_host_species(host_species)
        declared = values.get('host_taxon_id')
        if declared is not None and declared != taxon:
            raise ValueError(f'{location}: conflicting host_species and host_taxon_id')
        if declared is None:
            values['host_taxon_id'] = taxon
    normalized = {}
    for name, value in values.items():
        if name not in SCOPE_FIELDS:
            raise ValueError(f"{location}: unknown scope field {name!r}")
        if value is None:
            normalized[name] = None
        elif name == "mhc_alleles":
            normalized[name] = normalize_alleles(value, location)
        elif name == "mhc_species":
            normalized[name] = normalize_mhc_species(value)
        elif name == "host_taxon_id":
            if type(value) is not int or value < 1:
                raise ValueError(f"{location}: host_taxon_id must be a positive integer NCBI taxonomy ID")
            normalized[name] = value
        elif not isinstance(value, str) or not value.strip():
            raise ValueError(f"{location}: {name} must be a nonempty string, or null if unknown")
        else:
            normalized[name] = value.strip()
    return InputScope(**normalized)


def combine_scopes(left, right, location, names=SCOPE_FIELDS):
    """Fill unknowns, rejecting contradictory stated declarations."""
    values = asdict(left)
    for name in names:
        a, b = getattr(left, name), getattr(right, name)
        if a is not None and b is not None and a != b:
            raise ValueError(f"{location}: conflicting {name}: {a!r} versus {b!r}")
        if b is not None:
            values[name] = b
    return InputScope(**values)


class _ManifestLoader(yaml.SafeLoader):
    pass


def _unique_mapping(loader, node):
    pairs = loader.construct_pairs(node, deep=True)
    result = {}
    for key, value in pairs:
        if not isinstance(key, str):
            raise ValueError("Input manifest keys must be strings")
        if key in result:
            raise ValueError(f"Duplicate input manifest key: {key}")
        result[key] = value
    return result


_ManifestLoader.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _unique_mapping)


def read_input_manifest(path, *, include_direct=False):
    """Return paths and declarations; resolve paths beside the manifest."""
    path = Path(path).resolve()
    with path.open() as stream:
        document = yaml.load(stream, Loader=_ManifestLoader)
    if not isinstance(document, dict) or document.get("schema") != MANIFEST_SCHEMA:
        raise ValueError(f"{path}: expected schema: {MANIFEST_SCHEMA}")
    unknown = set(document) - {"schema", "inputs", "direct", "host_reference", *DECLARATION_FIELDS}
    if unknown:
        raise ValueError(f"{path}: unknown manifest fields: {sorted(unknown)}")
    shared = {k: v for k, v in document.items() if k in DECLARATION_FIELDS}
    shared_scope = scope_from_mapping(shared, str(path))
    if 'host_reference' in document:
        reference = document['host_reference']
        if isinstance(reference, str) and reference.strip():
            shared['host_reference'] = str((path.parent / reference).resolve())
        elif (isinstance(reference, dict) and {'path', 'identity'} <= set(reference)
              and not set(reference) - {'path', 'identity', 'catalogues'}
              and isinstance(reference['path'], str) and reference['path'].strip()):
            shared['host_reference'] = {**reference, 'path': str((path.parent / reference['path']).resolve())}
        else:
            raise ValueError(f'{path}: host_reference requires a snapshot path or path/identity mapping with optional catalogues')
    inputs = document.get("inputs")
    if not isinstance(inputs, list) or not inputs:
        raise ValueError(f"{path}: inputs must be a nonempty list")
    specs = []
    for index, item in enumerate(inputs, start=1):
        location = f"{path}, input {index}"
        if not isinstance(item, dict):
            raise ValueError(f"{location}: expected an input object")
        unknown = set(item) - {"format", "path", "exacto", "cta_expression", "isovar", "fusions", *DECLARATION_FIELDS}
        if unknown:
            raise ValueError(f"{location}: unknown input fields: {sorted(unknown)}")
        from .external_rescoring import INPUT_FORMATS
        if item.get("format") not in INPUT_FORMATS:
            raise ValueError(f"{location}: format must be one of {', '.join(INPUT_FORMATS)}")
        if not isinstance(item.get("path"), str) or not item["path"].strip():
            raise ValueError(f"{location}: path must be a nonempty string")
        local = {k: v for k, v in item.items() if k in DECLARATION_FIELDS}
        local_scope = scope_from_mapping(local, location)
        # Shared patient/reference/genotype assertions cannot be overridden.
        # Sample/timepoint/library defaults can differ between inputs.
        combine_scopes(shared_scope, local_scope, location, SHARED_FIELDS)
        declarations = {**shared, **{k: v for k, v in local.items()
                                   if v is not None or k not in shared}}
        if 'fusions' in item:
            if item['format'] != 'fusions' or not isinstance(item['fusions'], dict):
                raise ValueError(f'{location}: fusions options require a fusions input object')
            allowed_fusions = {
                'min_supporting_reads', 'padding_around_junction',
                'min_confidence', 'include_frameshifts',
            }
            if set(item['fusions']) - allowed_fusions:
                raise ValueError(
                    f'{location}: unknown fusions options: {sorted(set(item["fusions"]) - allowed_fusions)}'
                )
            declarations['fusions'] = dict(item['fusions'])
        if 'isovar' in item:
            from .isovar_options import source_options
            if item['format'] != 'isovar':
                raise ValueError(f'{location}: isovar options require an Isovar input')
            source_options(item['isovar'])
            declarations['isovar'] = item['isovar']
        if item['format'] == 'cta_expression' or 'cta_expression' in item:
            from .cta_input import cta_expression_contract
            if item['format'] != 'cta_expression':
                raise ValueError(f'{location}: cta_expression options require a CTA expression input')
            options = item.get('cta_expression')
            cta_expression_contract(options, scope_from_mapping(
                {k: v for k, v in declarations.items() if k != 'host_reference'}, location), location)
            options = dict(options)
            if 'hitlist_evidence_bundle' in options:
                options['hitlist_evidence_bundle'] = str((path.parent / options['hitlist_evidence_bundle']).resolve())
            if 'evidence_snapshot' in options:
                options['evidence_snapshot'] = str((path.parent / options['evidence_snapshot']).resolve())
            if 'restriction_evidence' in options:
                options['restriction_evidence'] = str((path.parent / options['restriction_evidence']).resolve())
            declarations['cta_expression'] = options
        if 'exacto' in item:
            options = item['exacto']
            if item['format'] != 'exacto' or not isinstance(options, dict):
                raise ValueError(f"{location}: exacto options require an Exacto input object")
            allowed = {'schema', 'primary_structures', 'transcript_read_support', 'read_set_id', 'tag'}
            if set(options) - allowed:
                raise ValueError(f"{location}: unknown Exacto options: {sorted(set(options) - allowed)}")
            if any(not isinstance(v, str) or not v.strip() for v in options.values()):
                raise ValueError(f"{location}: Exacto options must be nonempty strings")
            options = dict(options)
            for name in ('primary_structures', 'transcript_read_support'):
                if name in options:
                    options[name] = str((path.parent / options[name]).resolve())
            declarations['exacto'] = options
        specs.append((item["format"], str((path.parent / item["path"]).resolve()),
                      declarations))
    direct = document.get("direct", {})
    if not isinstance(direct, dict):
        raise ValueError(f"{path}: direct must be a scope object")
    direct_scope_fields = {k: v for k, v in direct.items() if k != "file_sha256"}
    direct_scope = scope_from_mapping(direct_scope_fields, f"{path}, direct input")
    combine_scopes(shared_scope, direct_scope, str(path), SHARED_FIELDS)
    direct_file_sha256 = None
    if "file_sha256" in direct:
        raw_hashes = direct["file_sha256"]
        if not isinstance(raw_hashes, dict):
            raise ValueError(
                f"{path}, direct input: file_sha256 must be a mapping of file path to SHA-256"
            )
        direct_file_sha256 = {}
        for raw_p, raw_digest in raw_hashes.items():
            if not isinstance(raw_p, str) or not raw_p.strip():
                raise ValueError(
                    f"{path}, direct input: file_sha256 keys must be nonempty path strings"
                )
            if not is_sha256_digest(raw_digest):
                raise ValueError(
                    f"{path}, direct input: file_sha256 for {raw_p!r} must be a 64-character lowercase hex SHA-256"
                )
            resolved_p = str((path.parent / raw_p).resolve())
            direct_file_sha256[resolved_p] = raw_digest
    if include_direct:
        if 'host_reference' in shared:
            raise ValueError('host_reference requires saved native VCF/BAM evidence as an epitopes input')
        declarations = {**shared, **{k: v for k, v in direct_scope_fields.items()
                                    if v is not None or k not in shared}}
        if direct_file_sha256 is not None:
            declarations['file_sha256'] = direct_file_sha256
        return specs, declarations
    return specs


def normalize_scope_columns(frame, location):
    """Restore nullable integer taxon IDs at the table ingestion boundary.

    Pandas promotes an integer column with blanks to floats. Normalize that
    representation here, leaving manifest/API validation strictly typed.
    """
    for name in (*SPECIES_DECLARATIONS, *("input_" + n for n in SPECIES_DECLARATIONS)):
        if name not in frame:
            continue
        values = []
        for value in frame[name]:
            if cells.missing(value):
                values.append(None)
                continue
            if isinstance(value, str):
                try:
                    parsed = json.loads(value)
                except ValueError as error:
                    if name.endswith('host_taxon_id'):
                        raise ValueError(f'{location}: invalid {name}: {value!r}') from error
                else:
                    if name.endswith('host_taxon_id') or isinstance(parsed, (Real, bool)):
                        value = parsed
            if not name.endswith('host_taxon_id') and isinstance(value, (str, list, tuple)):
                values.append(value)
                continue
            if isinstance(value, Integral) and not isinstance(value, bool):
                value = int(value)
            elif (isinstance(value, Real) and not isinstance(value, bool)
                  and value > 0 and value < 2**53 and int(value) == value):
                value = int(value)
            if type(value) is not int or value < 1:
                raise ValueError(f'{location}: {name} must be a positive integer NCBI taxonomy ID')
            values.append(value)
        frame[name] = pd.Series(values, index=frame.index, dtype=object)
    return frame


def report_declarations(path, source_format, *, frame=None):
    """Read explicit scope columns before a format normalizer drops them.

    These exact column names are also accepted in annotated producer tables.
    Per-row HLA prediction columns are deliberately not genotype declarations.
    LENS ERV origin identifiers independently state an assembly, not a patient.
    """
    # Reading the path preserves pandas' support for compressed TSVs and Parquet.
    if frame is None:
        from .text_io import is_parquet_file, native_table_separator, open_text_auto, pandas_compression

        wanted_cols = set(DECLARATION_FIELDS) | {"origin_descriptor"}
        if is_parquet_file(path):
            import pyarrow.parquet as pq

            schema_cols = [c for c in pq.read_schema(path).names if c in wanted_cols]
            if schema_cols:
                frame = pd.read_parquet(path, columns=schema_cols)
                for col in schema_cols:
                    frame[col] = frame[col].map(
                        lambda v: "" if v is None or (isinstance(v, float) and pd.isna(v)) else str(v)
                    )
            else:
                frame = pd.DataFrame()
        else:
            native = source_format == 'epitopes'
            skiprows = 0
            sep = '\t'
            if native:
                with open_text_auto(path) as stream:
                    for line in stream:
                        if not line.startswith('#'):
                            sep = native_table_separator(path, line)
                            break
                        skiprows += 1
            frame = pd.read_csv(path, sep=sep,
                               compression=pandas_compression(path),
                               skiprows=skiprows, dtype=str,
                               keep_default_na=False,
                               usecols=lambda name: name in wanted_cols)
    normalize_scope_columns(frame, str(path))
    result = {}
    resolved = InputScope()
    for name in DECLARATION_FIELDS:
        if name not in frame:
            continue
        values = []
        for value in frame[name]:
            if not cells.missing(value) and value not in values:
                values.append(value)
        for value in values:
            parsed = value
            if name in {"mhc_alleles", "mhc_species"} and isinstance(value, str):
                if name == 'mhc_alleles' or value.lstrip().startswith(('[', '"')):
                    parsed = json.loads(value)
            claim = scope_from_mapping({name: parsed}, str(path))
            resolved = combine_scopes(resolved, claim, str(path))
        if values:
            result[name] = values
    if source_format == "lens" and "origin_descriptor" in frame:
        markers = {}
        for value in frame["origin_descriptor"].unique():
            text_val = cells.text(value)
            if not text_val:
                continue
            match = re.match(r"^Hsap(37|38)\.", text_val)
            if match:
                assembly = "GRCh" + match.group(1)
                # The prefix is the assembly declaration; retaining every
                # genomic coordinate here would duplicate the entire source
                # table on every candidate's provenance record.
                markers[match.group(0)] = assembly
                resolved = combine_scopes(
                    resolved, InputScope(reference_assembly=assembly), str(path))
        if markers:
            result["origin_descriptor"] = markers
    return resolved, result


def resolve_input_genome(genome):
    """Resolve a configured name/release with Varcode's existing reference API."""
    if isinstance(genome, (str, int)):
        from varcode.reference import infer_genome
        return infer_genome(genome)[0]
    return genome


def resolved_reference_assembly(genome):
    """Use a resolved biological assembly when the provider exposes one."""
    missing = object()
    assembly = getattr(genome, "assembly", missing)
    return getattr(genome, "reference_name", None) if assembly is missing else assembly


def resolve_host_scope(scope, reference=None, *, location='Host reference'):
    """Derive one host taxon from reference metadata, checking declarations.

    MHC repertoire and antigen source species never establish the host.
    Missing metadata remains unknown instead of implying a human reference.
    """
    from orfdata import ReferenceContext
    from orfdata.reference import species_taxon

    reference = resolve_input_genome(reference)
    if isinstance(reference, ReferenceContext):
        taxon = reference.taxon_id
    else:
        species = getattr(reference, 'species', None)
        if species is None and getattr(reference, 'reference_name', None):
            from pyensembl import find_species_by_reference
            try:
                species = find_species_by_reference(reference.reference_name)
            except ValueError:
                pass
        name = getattr(species, 'latin_name', species)
        taxon = species_taxon(name) if isinstance(name, str) else None
    return combine_scopes(scope, InputScope(host_taxon_id=taxon), location, SPECIES_FIELDS)


def host_scope_from_args(args, references=(), *, location='Host reference', state=None):
    """Reconcile current and retained host evidence for downstream defaults."""
    recorded_scope = (
        state.input_species_scope
        if state is not None and state.input_species_scope
        else getattr(args, '_input_species_scope', {})
    )
    scope = combine_scopes(
        scope_from_mapping(recorded_scope, location),
        species_scope_from_args(args), location)
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )
    context = reference_context_from_provenance(
        getattr(dataset, 'provenance', ()), getattr(args, 'reference_context', None))
    host = getattr(dataset, 'host_reference', None)
    if host is not None:
        scope = host.validate(scope, location=location)
    references = tuple(reference for reference in
                       (*references, getattr(args, 'genome', None), context) if reference is not None)
    for reference in references:
        scope = resolve_host_scope(scope, reference, location=location)
    if scope.reference_assembly is not None and not references and host is None:
        scope = resolve_host_scope(scope, scope.reference_assembly, location=location)
    return scope


def validate_processing_host(args, references=(), *, state=None):
    """The experimental human training subset needs a known human host."""
    if (getattr(args, 'processing_aware_annotation', True)
            and getattr(args, 'pepsickle_human_only', False)
            and host_scope_from_args(args, references, state=state).host_taxon_id != 9606):
        raise ValueError('--pepsickle-human-only requires a resolved human host; '
                         'the default mammalian model also supports human runs')


@lru_cache(maxsize=128)
def _species_for_taxon(taxon_id):
    """Resolve taxonomy without requiring an annotation for that species."""
    from mhcgnomes import Species
    from orfdata.reference import species_name_for_taxon
    name = species_name_for_taxon(taxon_id)
    return Species.get(name.replace('_', ' ').capitalize()) if name is not None else None


def reference_context_from_provenance(provenance, explicit=None):
    """Reconcile retained explicit contexts without inferring missing taxonomy."""
    context = load_reference_context(explicit)
    for source in provenance:
        recorded = load_reference_context(source.report_declarations.get('reference_context'))
        if recorded is not None:
            if context is not None and context.key != recorded.key:
                raise ValueError(f'{source.path}: conflicting reference_context declarations')
            context = recorded
    return context


def validate_host_taxon(scope, reference, location, observed_alleles=(), *, reference_context=None):
    """Validate an explicit host independently of antigen source species.

    ORFdata owns taxon aliases; mhcgnomes owns allele species and group
    compatibility (for example DLA's Canis group). An unknown allele taxon
    cannot establish host identity. New prediction inputs also validate the
    actual annotation, while saved evidence can be replayed without one.
    """
    from mhcgnomes import Species, parse
    from orfdata import ReferenceContext

    if reference_context is not None:
        if not isinstance(reference_context, ReferenceContext):
            raise TypeError('reference_context must be a ReferenceContext')
        if reference is not None and not isinstance(reference, ReferenceContext):
            try:
                ReferenceContext.from_genome(reference, context=reference_context)
            except (TypeError, ValueError) as error:
                raise ValueError(f'{location}: reference_context disagrees with annotation: {error}') from error
        elif isinstance(reference, ReferenceContext) and reference != reference_context:
            raise ValueError(f'{location}: reference_context disagrees with host reference')
        reference = reference_context
    if reference is not None:
        if scope.host_taxon_id is not None or isinstance(reference, ReferenceContext):
            try:
                context = (reference if isinstance(reference, ReferenceContext)
                           else ReferenceContext.from_genome(reference))
            except (TypeError, ValueError) as error:
                raise ValueError(f"{location}: cannot validate host_taxon_id against annotation: {error}") from error
            reference = context
    scope = resolve_host_scope(scope, reference, location=location)
    host_species = _species_for_taxon(scope.host_taxon_id) if scope.host_taxon_id else None
    if host_species is None and isinstance(reference, ReferenceContext):
        # Custom snapshots carry their scientific name even when a reverse
        # taxonomy alias has not been registered by the annotation provider.
        from orfdata.reference import canonical_species
        host_species = Species.get(canonical_species(reference.species).replace('_', ' ').capitalize())
    if scope.host_taxon_id is not None and host_species is None:
        raise ValueError(f'{location}: cannot resolve host_taxon_id {scope.host_taxon_id} to an MHC species')
    expected = ([Species.get(name) for name in scope.mhc_species]
                if scope.mhc_species is not None else [host_species] if host_species else [])
    for allele in set(scope.mhc_alleles or ()) | set(observed_alleles):
        species = cast(Any, parse(parse_prediction_allele(allele), infer_class2_pairing=False)).species
        if expected and not any(item.compatible_with(species) for item in expected):
            label = (f'mhc_species {scope.mhc_species}' if scope.mhc_species is not None else
                     f'host_taxon_id {scope.host_taxon_id}' if scope.host_taxon_id else
                     f'host species {host_species.name if host_species is not None else "unknown"}')
            raise ValueError(f'{location}: allele {allele} conflicts with {label}. '
                             'For a chimeric/transgenic animal, declare its intended mhc_species.')


def validate_input_scopes(provenance, *, genome=None, prediction_alleles=(),
                          retained_genomes=None, host_reference=None, reference_context=None):
    """Validate the whole batch before DSL scoring, output or live prediction."""
    shared = InputScope()
    genome = resolve_input_genome(genome)
    provenance = tuple(provenance)
    context = reference_context_from_provenance(provenance, reference_context)
    retained_genomes = retained_genomes or {}
    for source in provenance:
        shared = combine_scopes(shared, source.scope, source.path, SHARED_FIELDS)
    if context is not None:
        shared = combine_scopes(shared, _context_scope(context), 'Direct reference_context')
    if host_reference is not None:
        from .host_reference import HostReference
        host_reference = HostReference.load(host_reference)
        shared = host_reference.validate(shared, genome=genome)
    for source in provenance:
        # A shared host assertion applies to every source, including older
        # evidence which did not itself declare a host taxon.
        host_scope = replace(source.scope, **{name: getattr(shared, name) for name in SPECIES_FIELDS})
        if len(provenance) > 1:
            missing = [name for name in REQUIRED_POOLED_FIELDS
                       if getattr(source.scope, name) is None]
            if missing:
                raise ValueError(
                    f"{source.path}: combining reports requires declared "
                    f"{', '.join(missing)}. Use --input-manifest to declare the "
                    "shared patient, reference_assembly and mhc_alleles; "
                    "--output-patient-id is only an output label.")
        genotype = source.scope.mhc_alleles
        if genotype is not None:
            outside = set(source.observed_mhc_alleles) - set(genotype)
            if outside:
                raise ValueError(f"{source.path}: reported alleles outside declared "
                                 f"mhc_alleles: {sorted(outside)}")
        references = list(retained_genomes.get(source.input_id, ()))
        if genome is not None:
            references.append(genome)
        observed_alleles = (*source.observed_mhc_alleles, *prediction_alleles)
        if host_reference is not None:
            host_reference.validate(source.scope, location=source.path)
        if not references and host_reference is not None:
            validate_host_taxon(host_scope, host_reference.proteome.reference, source.path, observed_alleles,
                                reference_context=context)
        elif not references and source.scope.reference_assembly is not None:
            # Variant adapters historically skip unresolvable rows. Reject a
            # bad declared assembly here instead of silently dropping them.
            if context is not None:
                declared_reference = context
            else:
                try:
                    declared_reference = resolve_input_genome(source.scope.reference_assembly)
                except (TypeError, ValueError) as error:
                    raise ValueError(f"{source.path}: unsupported reference_assembly "
                                     f"{source.scope.reference_assembly!r}: {error}") from error
            # Assembly metadata identifies species, not the saved annotation release.
            validate_host_taxon(host_scope, declared_reference, source.path,
                                observed_alleles, reference_context=context)
        elif not references:
            validate_host_taxon(host_scope, None, source.path, observed_alleles,
                                reference_context=context)
        for reference in references:
            validate_host_taxon(host_scope, reference, source.path, observed_alleles,
                                reference_context=context)
            assembly = resolved_reference_assembly(reference)
            if source.scope.reference_assembly is not None and assembly is None:
                raise ValueError(f"{source.path}: configured genome has no resolved assembly "
                                 "to validate against reference_assembly")
            release = getattr(reference, "release", None)
            configured = InputScope(
                reference_assembly=assembly,
                annotation=f"ensembl:{release}" if release is not None else None)
            combine_scopes(source.scope, configured,
                           f"{source.path}, configured or retained genome",
                           ("reference_assembly", "annotation"))
    if prediction_alleles and shared.mhc_alleles is not None:
        requested = normalize_alleles(prediction_alleles, "Fresh prediction")
        outside = set(requested) - set(shared.mhc_alleles)
        if outside:
            raise ValueError(f"Fresh prediction alleles outside declared mhc_alleles: {sorted(outside)}")
    return shared


def provenance_columns(provenance):
    """Plain table columns plus a complete, reloadable provenance record."""
    scope = scope_dict(provenance.scope)
    scope["mhc_alleles"] = (json.dumps(scope["mhc_alleles"])
                            if scope["mhc_alleles"] is not None else None)
    if scope.get('mhc_species') is not None:
        scope['mhc_species'] = json.dumps(scope['mhc_species'])
    return {
        **{"input_" + name: value for name, value in scope.items()},
        "input_observed_mhc_alleles": json.dumps(provenance.observed_mhc_alleles),
        "input_provenance_json": json.dumps(provenance_dict(provenance), sort_keys=True),
    }
