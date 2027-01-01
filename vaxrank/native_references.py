"""Verified relative resources for native custom annotation references."""

from copy import deepcopy
import json
from pathlib import Path
import shutil
import tempfile

from pyensembl import Genome

from .file_digest import file_sha256, is_sha256_digest
from .native_serialization import _json_loads


REFERENCE_FIELD = "__vaxrank_reference__"
REFERENCE_SCHEMA = "vaxrank.native_reference.v1"
SHARED_RECORD_FIELD = "__vaxrank_shared__"
_GENOME_FREE_CLASS_KEYS = frozenset({
    ("mhctools.pred", "Prediction"),
    ("vaxrank.candidate_epitope", "CandidateEpitope"),
    ("vaxrank.candidate_epitope", "Peptide"),
    ("vaxrank.allele_evidence", "AlleleAttribution"),
    ("vaxrank.vaccine_antigen", "VaccineAntigen"),
    ("vaxrank.vaccine_antigen", "SelfReferenceMatch"),
    ("vaxrank.vaccine_antigen", "SelfReferenceSource"),
    ("vaxrank.input_scope", "InputScope"),
    ("vaxrank.input_scope", "InputProvenance"),
})


def is_shared_record_ref(serialized) -> bool:
    """Return True when a serialized slot holds a shared-record reference."""
    if not isinstance(serialized, str) or SHARED_RECORD_FIELD not in serialized:
        return False
    parsed = _json_loads(serialized)
    return isinstance(parsed, dict) and SHARED_RECORD_FIELD in parsed


class NativeReferences:
    """Bundle available files; restore identities without acquiring resources."""

    def __init__(self, path, previous=None):
        self.root = Path(path).resolve().parent
        self.directory = Path(Path(path).name + ".references")
        self.availability = []
        self.genomes = {}
        self._digests = {}
        self._expected = {item['resolved_path']: item for item in
                          (previous.availability if previous is not None else ())}

    @classmethod
    def combine(cls, references):
        """Retain reference identities when native sources are composed."""
        references = [reference for reference in references if reference is not None]
        if not references:
            return None
        combined = deepcopy(references[0])
        for reference in references[1:]:
            combined.availability.extend(reference.availability)
            combined.genomes.update(reference.genomes)
        return combined

    def _file_digest(self, path):
        stat = path.stat()
        key = (path, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        if key not in self._digests:
            self._digests[key] = file_sha256(path)
        return self._digests[key]

    def _relative_path(self, relative):
        path = Path(relative)
        if path.is_absolute() or ".." in path.parts:
            raise ValueError("Native reference path must stay inside the dataset directory")
        resolved = (self.root / path).resolve()
        if not resolved.is_relative_to(self.root):
            raise ValueError("Native reference path escapes the dataset directory")
        return resolved

    def _bundle_file(self, source):
        digest = self._file_digest(source)
        suffix = "".join(source.suffixes[-2:]) if source.suffix == ".gz" else source.suffix
        relative = self.directory / (digest + suffix)
        destination = self._relative_path(relative)
        destination.parent.mkdir(parents=True, exist_ok=True)
        if destination.exists():
            if self._file_digest(destination) != digest:
                raise ValueError(f"Native reference bundle is corrupt: {destination}")
        else:
            with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as stream:
                temporary = Path(stream.name)
            try:
                shutil.copyfile(source, temporary)
                if file_sha256(temporary) != digest:
                    raise ValueError(f"Reference changed during export: {source}")
                temporary.replace(destination)
            finally:
                temporary.unlink(missing_ok=True)
        return dict(path=str(relative), sha256=digest, size=destination.stat().st_size)

    def _resource(self, source, *, identity=False):
        expected = self._expected.get(str(source.resolve()))
        if source.is_file():
            if expected is not None and (source.stat().st_size != expected['size']
                    or self._file_digest(source) != expected['sha256']):
                raise ValueError(f"Native reference checksum mismatch: {source}")
            if identity:
                return dict(sha256=self._file_digest(source), size=source.stat().st_size)
            return self._bundle_file(source)
        if expected is not None:
            # Evidence-only exports retain the identity of absent resources;
            # absence must not silently erase a previously recorded checksum.
            if identity:
                return dict(sha256=expected['sha256'], size=expected['size'])
            return dict(path=str(self.directory / Path(expected['path']).name),
                        sha256=expected['sha256'], size=expected['size'])
        return None

    def _encode_genome(self, value, *, identity=False):
        metadata = value["__class__"]
        state = {key: item for key, item in value.items() if key != "__class__"}
        resources = []
        if (metadata.get("__module__"), metadata.get("__name__")) == ("pyensembl.genome", "Genome"):
            genome = Genome(**state)
            # Public inspection does not download, copy, index or open a DB.
            files = iter(genome.required_local_files())
            fields = []
            if state.get("genome_fasta_path_or_url"):
                fields.append(("genome_fasta_path_or_url", None))
            if state.get("gtf_path_or_url"):
                fields.append(("gtf_path_or_url", None))
            for key in ("transcript_fasta_paths_or_urls", "protein_fasta_paths_or_urls"):
                fields.extend((key, index) for index, _ in enumerate(state.get(key) or []))
            for field, index in fields:
                source = Path(next(files))
                resource = self._resource(source, identity=identity)
                if resource is not None:
                    resources.append(dict(field=field, index=index, **resource))
        else:
            # Exact Ensembl release/species is already portable. Attached local
            # reference DNA is the only source path in its public state.
            source = state.get("genome_fasta")
            resource = self._resource(Path(source), identity=identity) if isinstance(source, str) else None
            if resource is not None:
                resources.append(dict(field="genome_fasta", index=None, **resource))
        if identity:
            value = dict(value)
            for resource in resources:
                field, index = resource['field'], resource['index']
                content = dict(sha256=resource['sha256'], size=resource['size'])
                if index is None:
                    value[field] = content
                else:
                    updated_list = list(value[field])
                    updated_list[int(index)] = content
                    value[field] = updated_list
            for key in ('cache_directory_path', 'copy_local_files_to_cache', 'decompress_on_download'):
                value.pop(key, None)
        elif resources:
            value = dict(value)
            value[REFERENCE_FIELD] = dict(schema=REFERENCE_SCHEMA, resources=resources)
        return value

    def source_identity_repr(self, parsed, memo=None):
        """Identify already-parsed native object graphs by verified content."""
        return self._walk(
            parsed,
            lambda value: self._encode_genome(value, identity=True),
            memo={} if memo is None else memo,
        )

    def source_identity(self, payload):
        """Identify native sources by verified content, including absent bundles.

        This reads available files or retained checksums; it never downloads,
        indexes or copies annotation resources. Unverified locations stay exact.
        """
        parsed = _json_loads(payload)
        if isinstance(payload, str) and "pyensembl." not in payload:
            return parsed
        return self.source_identity_repr(parsed)

    def _decode_genome(self, value):
        manifest = value.pop(REFERENCE_FIELD, None)
        if manifest is None:
            return value  # Legacy references retain their exact identity.
        if not isinstance(manifest, dict) or manifest.get("schema") != REFERENCE_SCHEMA:
            raise ValueError("Unsupported native reference manifest")
        resources = manifest.get("resources")
        if not isinstance(resources, list) or not resources:
            raise ValueError("Native reference manifest requires resources")
        metadata = value["__class__"]
        custom = (metadata.get("__module__"), metadata.get("__name__")) == ("pyensembl.genome", "Genome")
        seen = set()
        for resource in resources:
            if not isinstance(resource, dict) or set(resource) != {"field", "index", "path", "sha256", "size"}:
                raise ValueError("Malformed native reference resource")
            digest, size = resource["sha256"], resource["size"]
            if not is_sha256_digest(digest) or type(size) is not int or size < 0:
                raise ValueError("Invalid native reference checksum or size")
            field, index = resource["field"], resource["index"]
            if field not in ({"gtf_path_or_url", "genome_fasta_path_or_url",
                              "transcript_fasta_paths_or_urls", "protein_fasta_paths_or_urls"}
                             if custom else {"genome_fasta"}):
                raise ValueError("Invalid native reference resource field")
            key = (field, index)
            if key in seen:
                raise ValueError("Duplicate native reference resource")
            seen.add(key)
            path = self._relative_path(resource["path"])
            available = path.is_file()
            if available and (path.stat().st_size != resource["size"]
                              or self._file_digest(path) != resource["sha256"]):
                raise ValueError(f"Native reference checksum mismatch: {path}")
            self.availability.append(dict(resource, available=available, resolved_path=str(path)))
            if field.endswith("_paths_or_urls"):
                if type(index) is not int or not 0 <= index < len(value.get(field) or []):
                    raise ValueError("Invalid native reference resource index")
                value[field][index] = str(path)
            else:
                if index is not None:
                    raise ValueError("Invalid native reference scalar index")
                value[field] = str(path)
        if custom:
            # Derived indexes belong to this relocated bundle, never the old
            # annotation cache. Their creation remains an explicit operation.
            value["cache_directory_path"] = str(self.root / self.directory / "indexes")
            value["copy_local_files_to_cache"] = False
            value["decompress_on_download"] = False
            state = {key: item for key, item in value.items() if key != "__class__"}
            self.genomes[json.dumps(state, sort_keys=True)] = state
        return value

    def _walk(self, value, operation, memo=None):
        if isinstance(value, list):
            memoize = memo is not None and len(value) >= 8
            if memoize:
                cached = memo.get(id(value))
                if cached is not None and cached[0] is value:
                    return cached[1]
            out_list = None
            for idx, item in enumerate(value):
                if isinstance(item, (dict, list)):
                    new_item = self._walk(item, operation, memo)
                    if new_item is not item:
                        if out_list is None:
                            out_list = list(value)
                        out_list[idx] = new_item
            result = value if out_list is None else out_list
            if memo is not None and memoize:
                memo[id(value)] = (value, result)
            return result
        if not isinstance(value, dict):
            return value
        memoize = memo is not None and len(value) >= 4
        if memo is not None and memoize:
            cached = memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        original = value
        metadata = value.get("__class__")
        if isinstance(metadata, dict):
            class_key = (metadata.get("__module__"), metadata.get("__name__"))
            if class_key in _GENOME_FREE_CLASS_KEYS:
                return value
            if class_key in {
                ("pyensembl.genome", "Genome"),
                ("pyensembl.ensembl_release", "EnsemblRelease"),
            }:
                value = operation(value)
        out_dict = None
        for key, item in value.items():
            if key == "__class__":
                continue
            if key == "window_selection" and isinstance(item, dict) and "__class__" not in item:
                continue
            if isinstance(item, (dict, list)):
                new_item = self._walk(item, operation, memo)
                if new_item is not item:
                    if out_dict is None:
                        out_dict = dict(value)
                    out_dict[key] = new_item
        result = value if out_dict is None else out_dict
        if memo is not None and memoize:
            memo[id(original)] = (original, result)
        return result

    def restore_value(self, value):
        """Resolve portable genome references in a single native value."""
        return self._walk(value, self._decode_genome)

    def transform(self, payload, *, decode=False):
        """Transform only native object fields, leaving source evidence intact."""
        def native(value):
            if value is None:
                return None
            # Native CandidateEpitope dicts store predictions/provenance directly
            # without pyensembl.Genome wrappers (#1331).
            if isinstance(value, dict):
                return value
            # Only records carrying a native reference manifest (on decode) or
            # custom pyensembl.genome.Genome / EnsemblRelease(genome_fasta=...)
            # paths (on encode) are modified by _walk. Skipping JSON parse+walk
            # +dump for standard EnsemblRelease payloads avoids walking hundreds
            # of megabytes of no-op JSON on large runs (#1346).
            if isinstance(value, str):
                if decode:
                    if REFERENCE_FIELD not in value:
                        return value
                elif "pyensembl.genome" not in value and '"genome_fasta"' not in value:
                    return value
            parsed = _json_loads(value)
            return json.dumps(self.restore_value(parsed) if decode else self._walk(parsed, self._encode_genome))
        host_reference = payload.get('host_reference')
        # Shallow-copy only top-level payload and the specific nested sections
        # mutated below (avoiding deepcopy over millions of representatives /
        # immutable epitope JSON strings).
        payload = {key: value for key, value in payload.items() if key != 'host_reference'}
        if 'direct_sources' in payload:
            payload['direct_sources'] = [dict(source) for source in payload['direct_sources']]
        if 'construction_reports' in payload:
            payload['construction_reports'] = [dict(report) for report in payload['construction_reports']]
        if 'selection' in payload and isinstance(payload['selection'], dict):
            selection_copy = dict(payload['selection'])
            for key in ('construct_assembly', 'cta_assembly'):
                if key in selection_copy and isinstance(selection_copy[key], dict):
                    selection_copy[key] = {
                        mod: dict(saved) if isinstance(saved, dict) else saved
                        for mod, saved in selection_copy[key].items()
                    }
            payload['selection'] = selection_copy
        if host_reference is not None:
            from .host_reference import HostReference
            if decode:
                if (not isinstance(host_reference, dict)
                        or not {'path', 'sha256', 'size', 'identity'} <= set(host_reference)
                        or set(host_reference) - {'path', 'sha256', 'size', 'identity', 'coverage'}):
                    raise ValueError('Malformed native host reference resource')
                source = self._relative_path(host_reference['path'])
                if (not source.is_file() or source.stat().st_size != host_reference['size']
                        or self._file_digest(source) != host_reference['sha256']):
                    raise ValueError(f'Native host reference is missing or corrupt: {source}')
                payload['host_reference'] = HostReference.load({
                    'path': source, 'identity': host_reference['identity']}, coverage=host_reference.get('coverage'))
            else:
                host_reference = HostReference.load(host_reference)
                # ORFdata writes deterministic snapshots. Bundle once, then use
                # the same verified relative-resource transport as annotations.
                self.root.mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory(dir=self.root) as temporary:
                    source = Path(temporary) / 'host.proteome.json.gz'
                    host_reference.save(source)
                    resource = self._bundle_file(source)
                payload['host_reference'] = dict(resource, identity=host_reference.identity, coverage=host_reference.coverage)
        for field in ("epitopes", "provenance"):
            payload[field] = [native(value) for value in payload[field]]
        for field in ("shared_antigens", "shared_fragments"):
            if field in payload:
                if not isinstance(payload[field], dict):
                    raise ValueError(f"Native {field} must be an object")
                payload[field] = {key: native(value) for key, value in payload[field].items()}
        for field in ("antigens", "mutation_fragments"):
            payload[field] = {
                key: value if is_shared_record_ref(value) else native(value)
                for key, value in payload.get(field, {}).items()
            }
        for source in payload.get("direct_sources", []):
            source["variant"] = native(source["variant"])
        for report in payload.get("construction_reports", []):
            report["genome"] = native(report.get("genome"))
            report["rows"] = native(report["rows"])
            report["records"] = [native(value) for value in report["records"]]
        for key in ('construct_assembly', 'cta_assembly'):
            for saved in payload.get('selection', {}).get(key, {}).values():
                for field in ('products', 'source_graph'):
                    if saved.get(field) is not None:
                        saved[field] = native(saved[field])
        return payload

    def index(self):
        """Prepare verified local annotations explicitly, without downloads."""
        missing = []
        for item in self.availability:
            path = Path(item["resolved_path"])
            if not path.is_file():
                missing.append(str(path))
            elif path.stat().st_size != item["size"] or self._file_digest(path) != item["sha256"]:
                raise ValueError(f"Native reference checksum mismatch: {path}")
        if missing:
            raise ValueError("Native reference resources are unavailable: " + ", ".join(sorted(set(missing))))
        for state in self.genomes.values():
            genome = Genome(**state)
            if not genome.required_local_files_exist():
                raise ValueError("Native annotation requires unavailable resources: " + str(genome))
            genome.index()
