from __future__ import annotations

import warnings
from copy import deepcopy
from importlib.resources import files
from typing import Any

import msgspec

from .schema import VaxrankConfigSchema
from ..file_digest import file_sha256
from ..modalities import known_modalities

# Top-level YAML keys that have been renamed across versions. Each
# entry deprecates the OLD key and routes its value to the NEW key,
# erroring if both are set in the same config.
_LEGACY_KEY_MAP = {
    "epitope_config": "epitopes",
    "vaccine_config": "vaccine_peptides",
}


# Top-level YAML keys that hold mapping sections (empty YAML headers like
# ``vaccine_peptides:\n`` decode to ``None`` and should be treated as ``{}``).
_TOP_LEVEL_MAPPING_SECTIONS = frozenset(
    set(VaxrankConfigSchema.__struct_fields__) - {"name"}
) | frozenset({"epitope_config", "vaccine_config", "manufacturability", "vaccine_constructs"})


def _normalize_empty_mapping_sections(raw: dict[str, Any]) -> dict[str, Any]:
    for key in _TOP_LEVEL_MAPPING_SECTIONS:
        if key in raw and raw[key] is None:
            raw[key] = {}
    return raw


def _drop_none(value: Any) -> Any:
    if isinstance(value, dict):
        return {
            key: (nested_value if key == "selection_policy" else _drop_none(nested_value))
            for key, nested_value in value.items()
            if nested_value is not None
        }
    if isinstance(value, list):
        return [_drop_none(item) for item in value]
    return value


def _schema_to_dict(schema: VaxrankConfigSchema) -> dict[str, Any]:
    return _drop_none(msgspec.to_builtins(schema))


def _read_single_config_file(config_path: str) -> dict[str, Any]:
    config_path = resolve_config_path(config_path)
    try:
        with open(config_path) as f:
            content = f.read()
    except FileNotFoundError as error:
        raise FileNotFoundError("config file not found: %s" % config_path) from error

    if not content.strip():
        return {}

    raw = msgspec.yaml.decode(content, type=dict)
    if raw is None:
        return {}
    if not isinstance(raw, dict):
        raise TypeError(
            f"Expected top-level YAML object in {config_path} to be a mapping"
        )
    _normalize_empty_mapping_sections(raw)
    if config_path == resolve_config_path('builtin:openvax-v1'):
        # Expand compatibility settings without changing the frozen definition.
        raw.setdefault('vaccine_peptides', {}).setdefault('max_windows_per_antigen_source', None)
        raw['vaccine_peptides'].setdefault('antigen_allocation', {'mode': 'ranked'})
    return raw


def resolve_config_path(path):
    """Resolve an explicit bundled name or a user-supplied YAML path."""
    if str(path).startswith("builtin:"):
        name = str(path).removeprefix("builtin:")
        if not name or any(c not in "abcdefghijklmnopqrstuvwxyz0123456789-_" for c in name):
            raise ValueError("Invalid built-in configuration name: %r" % name)
        target = files("vaxrank.config").joinpath(name + ".yaml")
        if not target.is_file():
            raise ValueError("Unknown built-in configuration: %s" % name)
        return target
    return path


def _invalidate_policy_expansion(policy, overridden_fields):
    """Re-expand intentionally edited saved policies; still validate originals."""
    expressions = {'criteria', 'score_by', 'filter_by', 'ranking_by'}
    if 'expanded' in policy and expressions.intersection(overridden_fields):
        from topiary import SelectionPolicy
        SelectionPolicy.from_dict(policy)
        policy.pop('expanded')


def _deep_merge(base: dict[str, Any], overlay: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge ``overlay`` into ``base``. Overlay scalars replace
    base scalars; nested mappings merge key-by-key."""
    for key, overlay_value in overlay.items():
        base_value = base.get(key)
        if isinstance(base_value, dict) and isinstance(overlay_value, dict):
            if key == 'selection_policy' and 'expanded' not in overlay_value:
                _invalidate_policy_expansion(base_value, overlay_value)
            _deep_merge(base_value, overlay_value)
        else:
            base[key] = overlay_value
    return base


def _read_config_files(config_paths: list[str] | str | None) -> dict[str, Any]:
    if not config_paths:
        return {}

    if isinstance(config_paths, str):
        config_paths = [config_paths]

    merged: dict[str, Any] = {}
    for path in config_paths:
        if not path:
            continue
        _deep_merge(merged, _read_single_config_file(path))
    return merged


def _split_override(override: str) -> tuple[str, str]:
    if "=" not in override:
        raise ValueError(
            f"Invalid config override '{override}'. Expected dotted.path=value."
        )
    path, value = override.split("=", 1)
    path = path.strip()
    if not path:
        raise ValueError(
            f"Invalid config override '{override}'. Override path cannot be empty."
        )
    return path, value


def _decode_override_value(value: str) -> Any:
    value = value.strip()
    if value == "":
        return ""
    try:
        return msgspec.yaml.decode(value, type=Any)
    except msgspec.DecodeError:
        return value


def _set_nested_value(target: dict[str, Any], path: str, value: Any) -> None:
    keys = path.split(".")
    if keys[:2] == ['epitopes', 'selection_policy'] and len(keys) > 2:
        epitopes_section = target.get('epitopes')
        policy = epitopes_section.get('selection_policy') if isinstance(epitopes_section, dict) else None
        if isinstance(policy, dict):
            _invalidate_policy_expansion(policy, [keys[2]])
    current = target
    for key in keys[:-1]:
        existing = current.get(key)
        if existing is None:
            existing = {}
            current[key] = existing
        elif not isinstance(existing, dict):
            raise TypeError(
                f"Cannot assign config override '{path}': '{key}' is not a mapping."
            )
        current = existing
    current[keys[-1]] = value


# Antigen-design knobs that, post-2.19, live under ``vaccine_peptides:``
# but pre-2.19 lived at the ``vaccine_constructs:`` top level. Used by
# the back-compat migration AND by ``extract_construct_kwargs`` to
# thread these into the per-modality construct kwargs (so the
# construct assemblers receive them at the same place they always have).
_ANTIGEN_DESIGN_KNOBS = (
    "antigen_allocation",
    "antigen_content",
    "epitopes_per_antigen",
    "candidates_per_slot",
    "min_antigen_length_aa",
    "max_antigen_length_aa",
)


def _ensure_mapping_section(raw: dict[str, Any], key: str) -> dict[str, Any]:
    """Return ``raw[key]`` as a mutable dict, coercing empty YAML ``None`` to ``{}``."""
    section = raw.get(key)
    if section is None:
        section = {}
        raw[key] = section
    if not isinstance(section, dict):
        raise TypeError(
            "Config key %r must be a mapping; got %r"
            % (key, type(section).__name__)
        )
    return section


def _migrate_legacy_layout(raw: dict[str, Any]) -> None:
    """Translate the pre-2.19 YAML layout into the post-2.19 shape
    in-place, with one ``DeprecationWarning`` per migrated section.
    Errors when both layouts are mixed for the same logical section.

    Migrations:

    * ``vaccine_peptides.manufacturability`` →
      ``peptide.manufacturability`` (was previously renamed to
      top-level ``manufacturability``; pre-2.19 it had also lived
      under vaccine_peptides).
    * top-level ``manufacturability`` → ``peptide.manufacturability``.
    * ``vaccine_constructs.<modality>`` → top-level ``<modality>:``.
    * ``vaccine_constructs.<antigen-design knob>`` →
      ``vaccine_peptides.<knob>`` (e.g. ``antigen_content``,
      ``epitopes_per_antigen``, ``candidates_per_slot``,
      ``min_antigen_length_aa``, ``max_antigen_length_aa``).
    """
    # 0. ``included_antigen_sources`` → ``included_lens_sources`` (it only
    # ever gated LENS source labels).
    vp = raw.get("vaccine_peptides")
    if isinstance(vp, dict) and "included_antigen_sources" in vp:
        if "included_lens_sources" in vp:
            raise ValueError(
                "Cannot set both 'vaccine_peptides.included_antigen_sources' "
                "and 'vaccine_peptides.included_lens_sources'. Keep "
                "'included_lens_sources'.")
        # Silent: the frozen builtin:openvax-v1 definition still uses the
        # older key, so every run of it would warn.
        vp["included_lens_sources"] = vp.pop("included_antigen_sources")

    # 1. ``vaccine_peptides.manufacturability`` → top-level for the
    # next stage to migrate further.
    vp = raw.get("vaccine_peptides")
    if isinstance(vp, dict) and vp.get("manufacturability") is not None:
        if raw.get("manufacturability") is not None:
            raise ValueError(
                "Cannot set both 'vaccine_peptides.manufacturability' and "
                "top-level 'manufacturability'. Both are deprecated — pick "
                "one and prefer 'peptide.manufacturability'.")
        warnings.warn(
            "Config key 'vaccine_peptides.manufacturability' is deprecated; "
            "move it to 'peptide.manufacturability'. Auto-migrating.",
            DeprecationWarning,
            stacklevel=4,
        )
        raw["manufacturability"] = vp.pop("manufacturability")

    # 2. top-level ``manufacturability`` → ``peptide.manufacturability``.
    if raw.get("manufacturability") is not None:
        peptide_section = _ensure_mapping_section(raw, "peptide")
        if peptide_section.get("manufacturability") is not None:
            raise ValueError(
                "Cannot set both top-level 'manufacturability' and "
                "'peptide.manufacturability'. Top-level form is "
                "deprecated — keep just 'peptide.manufacturability'.")
        warnings.warn(
            "Config key 'manufacturability' (top-level) is deprecated; "
            "move it under 'peptide.manufacturability'. Manufacturability "
            "rules describe peptide-synthesis difficulty and don't apply "
            "to mRNA constructs. Auto-migrating.",
            DeprecationWarning,
            stacklevel=4,
        )
        peptide_section["manufacturability"] = raw.pop("manufacturability")

    # 3. ``vaccine_constructs:`` wrapper → top-level modality
    # sections + antigen-design knobs into ``vaccine_peptides:``.
    vc = raw.pop("vaccine_constructs", None)
    if isinstance(vc, dict) and vc:
        warnings.warn(
            "Config key 'vaccine_constructs' is deprecated. Move "
            "modality-specific entries to top-level 'peptide:' / "
            "'mrna:' sections; move antigen-design knobs "
            "(antigen_content, epitopes_per_antigen, "
            "candidates_per_slot, min/max_antigen_length_aa) under "
            "'vaccine_peptides:'. Auto-migrating.",
            DeprecationWarning,
            stacklevel=4,
        )
        modalities = set(known_modalities())
        for key, value in vc.items():
            if key in modalities:
                target = _ensure_mapping_section(raw, key)
                if value is None:
                    continue
                if not isinstance(value, dict):
                    raise TypeError(
                        "vaccine_constructs.%s must be a mapping; got %r"
                        % (key, type(value).__name__))
                # Modality value at the new top level wins on
                # collision — the user's explicit new-layout entry
                # is more specific than the legacy wrapper.
                for k, v in value.items():
                    target.setdefault(k, v)
            elif key in _ANTIGEN_DESIGN_KNOBS:
                vp_section = _ensure_mapping_section(raw, "vaccine_peptides")
                vp_section.setdefault(key, value)
            else:
                # Unknown key under the legacy wrapper — let msgspec
                # surface it as a forbid_unknown_fields error rather
                # than guess where it goes.
                raise ValueError(
                    "Unknown legacy 'vaccine_constructs.%s'; remove "
                    "it or move under one of the known modality "
                    "sections (%s)." % (
                        key, ", ".join(sorted(modalities))))


def load_vaxrank_config(
    args=None,
    *,
    config_path: str | list[str] | None = None,
    set_overrides: list[str] | None = None,
    expr_overrides: list[str] | None = None,
    ordered_overrides: list[tuple[str, str]] | None = None,
    base_config: dict | None = None,
    state: Any = None,
) -> dict[str, Any]:
    if args is not None:
        config_path = getattr(args, "config", config_path)
        set_overrides = getattr(args, "config_set_overrides", set_overrides)
        expr_overrides = getattr(args, "config_expr_overrides", expr_overrides)
        ordered_overrides = getattr(args, "config_overrides", ordered_overrides)
        if base_config is None:
            if state is not None and state.saved_construct_config is not None:
                base_config = state.saved_construct_config
            else:
                base_config = getattr(args, '_saved_construct_config', base_config)

    raw = _deep_merge(deepcopy(base_config or {}), _read_config_files(config_path))
    _normalize_empty_mapping_sections(raw)
    if "schema_version" in raw:
        raise ValueError(
            "schema_version is not supported yet. Use the current unversioned config schema."
        )

    for legacy_key, new_key in _LEGACY_KEY_MAP.items():
        if legacy_key in raw:
            warnings.warn(
                f"Config key '{legacy_key}' is deprecated, use '{new_key}' instead. "
                f"Support for '{legacy_key}' will be removed in a future release.",
                DeprecationWarning,
                stacklevel=2,
            )
            if new_key in raw:
                raise ValueError(
                    f"Cannot use both '{legacy_key}' and '{new_key}' in the same config. "
                    f"Rename '{legacy_key}' to '{new_key}'."
                )
            raw[new_key] = raw.pop(legacy_key)

    _migrate_legacy_layout(raw)

    if ordered_overrides is not None:
        for kind, override in ordered_overrides:
            path, value_text = _split_override(override)
            if kind == "set":
                value = _decode_override_value(value_text)
            elif kind == "expr":
                value = value_text.strip()
            else:
                raise ValueError(f"Unknown config override kind '{kind}'")
            _set_nested_value(raw, path, value)
    else:
        for override in set_overrides or []:
            path, value_text = _split_override(override)
            _set_nested_value(raw, path, _decode_override_value(value_text))

        for override in expr_overrides or []:
            path, value_text = _split_override(override)
            _set_nested_value(raw, path, value_text.strip())

    try:
        schema = msgspec.convert(raw, VaxrankConfigSchema)
    except msgspec.ValidationError as error:
        # The merged result is what failed, so say which inputs built it.
        inputs = [str(path) for path in ([config_path] if isinstance(config_path, str)
                                         else config_path or [])]
        applied = ([override for _, override in ordered_overrides]
                   if ordered_overrides is not None
                   else list(set_overrides or []) + list(expr_overrides or []))
        inputs += applied
        if inputs:
            raise type(error)("%s (configuration built from: %s)" % (error, "; ".join(inputs))) from error
        raise
    resolved = _schema_to_dict(schema)
    # Null explicitly requests legacy window selection; an absent key uses
    # the fresh-design default. Other historical null-as-unset fields keep it.
    vp_raw = raw.get('vaccine_peptides')
    if isinstance(vp_raw, dict) and 'max_windows_per_antigen_source' in vp_raw:
        resolved.setdefault('vaccine_peptides', {})['max_windows_per_antigen_source'] = (
            vp_raw['max_windows_per_antigen_source'])
    from ..isovar_options import FAMILIES, source_options
    sources = (resolved.get('isovar') or {}).get('sources') or {}
    if set(sources) - set(FAMILIES):
        raise ValueError('Unknown Isovar source families: ' + ', '.join(sorted(set(sources) - set(FAMILIES))))
    for value in sources.values():
        source_options(value)
    return resolved


def configuration_provenance(args, *, state=None):
    """Describe YAML derivation without mutating the caller's namespace."""
    from ..selection_policy import canonical_digest
    resolved = load_vaxrank_config(args, state=state)
    paths = getattr(args, 'config', None) or []
    if isinstance(paths, str):
        paths = [paths]
    sources = []
    for path in paths:
        sources.append(dict(path=str(path), sha256=file_sha256(resolve_config_path(path))))
    return dict(name=resolved.get('name'), sources=sources,
                ordered_overrides=getattr(args, 'config_overrides', None),
                set_overrides=getattr(args, 'config_set_overrides', None),
                expr_overrides=getattr(args, 'config_expr_overrides', None),
                configuration=resolved, sha256=canonical_digest(resolved))


_MISSING = object()

# Declarative mapping: (dotted config path) → (EpitopeConfig kwarg name)
_EPITOPE_CONFIG_MAPPING: list[tuple[str, str]] = [
    ("evidence.ms", "ms_evidence"),
    ("epitopes.min_score", "min_epitope_score"),
    ("epitopes.scoring_mode", "scoring_mode"),
    ("epitopes.logistic_midpoint", "logistic_epitope_score_midpoint"),
    ("epitopes.logistic_width", "logistic_epitope_score_width"),
    ("epitopes.affinity_cutoff", "binding_affinity_cutoff"),
    ("epitopes.percentile_rank_cutoff", "percentile_rank_cutoff"),
    ("epitopes.filter_expr", "filter_expr"),
    ("epitopes.score_expr", "score_expr"),
    ("epitopes.default_methods", "default_methods"),
    ("epitopes.selection_policy", "selection_policy"),
    ("epitopes.allele_free_evidence", "allele_free_evidence"),
    ("epitopes.allele_selection_axis", "allele_selection_axis"),
    ("epitopes.comparison_reference", "comparison_reference"),
    ("epitopes.patient_background_baseline", "patient_background_baseline"),
]

# Declarative mapping: (dotted config path) → (VaccineConfig kwarg name)
#
# Post-2.20 manufacturability lives on its own struct
# (:class:`vaxrank.manufacturability_config.ManufacturabilityConfig`)
# threaded into the ranker as a separate parameter — see
# ``_MANUFACTURABILITY_CONFIG_MAPPING`` below. ``VaccineConfig``
# carries only modality-agnostic ranking knobs.
_VACCINE_CONFIG_MAPPING: list[tuple[str, str]] = [
    ("vaccine_peptides.max_windows_per_antigen_source", "max_windows_per_antigen_source"),
    ("vaccine_peptides.antigen_allocation", "antigen_allocation"),
    ("vaccine_peptides.window_selection", "window_selection"),
    ("vaccine_peptides.preferred_length", "preferred_peptide_length"),
    ("vaccine_peptides.min_length", "min_peptide_length"),
    ("vaccine_peptides.max_length", "max_peptide_length"),
    ("vaccine_peptides.padding_around_mutation", "padding_around_mutation"),
    ("vaccine_peptides.per_mutation", "max_vaccine_peptides_per_variant"),
    ("vaccine_peptides.score_fraction_of_best", "score_fraction_of_best"),
    ("vaccine_peptides.combined_score_expr", "combined_score_expr"),
    ("vaccine_peptides.ranking_rules", "ranking_rules"),
    ("vaccine_peptides.included_lens_sources", "included_lens_sources"),
    ("vaccine_peptides.require_target_epitopes_in_variant",
     "require_target_epitopes_in_variant"),
    ("vaccine_peptides.shared_sequence_rna_policy", "shared_sequence_rna_policy"),
    ("vaccine_peptides.min_proxy_expression_tpm", "min_proxy_expression_tpm"),
]


def saved_construct_configuration(record):
    """Return saved construct defaults for overlay by current YAML/CLI choices.

    Restores the recorded effective VaccineConfig, including legacy CLI
    settings absent from the original YAML. Epitope policy restoration remains
    source-local. Old records without effective construct settings yield None.
    The stored digest is checked before using the retained citation/configuration.
    """
    if not record or record.get('effective_vaccine_peptides') is None:
        return None
    from ..selection_policy import configuration_digest
    from ..vaccine_config import VaccineConfig
    if record.get('effective_sha256') != configuration_digest(record):
        raise ValueError('Saved run configuration digest does not match its definition')
    retained_vaccine = dict(record['effective_vaccine_peptides'])
    if 'included_antigen_sources' in retained_vaccine:
        # Records written before the field was renamed for what it gates.
        retained_vaccine.setdefault(
            'included_lens_sources',
            retained_vaccine['included_antigen_sources'])
        del retained_vaccine['included_antigen_sources']
    retained_vaccine.setdefault('max_windows_per_antigen_source', None)
    retained_vaccine.setdefault('antigen_allocation', {'mode': 'ranked'})
    vaccine = msgspec.to_builtins(msgspec.convert(retained_vaccine, VaccineConfig))
    original = record.get('configuration', {})
    base = {key: deepcopy(original[key]) for key in ('name', 'policy_metadata', *known_modalities())
            if key in original}
    from ..selection_policy import modality_configuration
    from .schema import MODALITY_CONFIG_SCHEMAS
    for modality, schema in MODALITY_CONFIG_SCHEMAS.items():
        retained = modality_configuration(modality, record.get('effective_constructs', {}).get(modality, {}))
        base.setdefault(modality, {}).update({key: value for key, value in retained.items()
                                             if key in schema.__struct_fields__})
    for path, field in _VACCINE_CONFIG_MAPPING:
        _set_nested_value(base, path, vaccine[field])
    _set_nested_value(base, 'vaccine_peptides.max_epitopes_per_candidate',
                      vaccine['num_target_epitopes_to_keep'])
    return base


# Declarative mapping: (dotted config path) → (ManufacturabilityConfig kwarg name)
_MANUFACTURABILITY_CONFIG_MAPPING: list[tuple[str, str]] = [
    ("peptide.manufacturability.max_c_terminal_hydropathy",
     "max_c_terminal_hydropathy"),
    ("peptide.manufacturability.min_kmer_hydropathy",
     "min_kmer_hydropathy"),
    ("peptide.manufacturability.max_kmer_hydropathy_low_priority",
     "max_kmer_hydropathy_low_priority"),
    ("peptide.manufacturability.max_kmer_hydropathy_high_priority",
     "max_kmer_hydropathy_high_priority"),
    ("peptide.manufacturability.rules", "rules"),
    ("peptide.manufacturability.process_profile", "process_profile"),
    ("peptide.manufacturability.max_failure_probability",
     "max_failure_probability"),
]


def _resolve_dotted(config: dict[str, Any], dotted_path: str) -> Any:
    """Resolve a dotted path like 'a.b.c' to a value in a nested dict."""
    keys = dotted_path.split(".")
    current = config
    for key in keys:
        if not isinstance(current, dict) or key not in current:
            return _MISSING
        current = current[key]
    return current


def _extract_via_mapping(
    config: dict[str, Any],
    mapping: list[tuple[str, str]],
) -> dict[str, Any]:
    """Extract kwargs from config using a declarative mapping."""
    kwargs: dict[str, Any] = {}
    for config_path, kwarg_name in mapping:
        value = _resolve_dotted(config, config_path)
        if value is not _MISSING:
            kwargs[kwarg_name] = value
    return kwargs


def extract_epitope_config_kwargs(config: dict[str, Any]) -> dict[str, Any]:
    return _extract_via_mapping(config, _EPITOPE_CONFIG_MAPPING)


def extract_construct_kwargs(
    config: dict[str, Any],
    modality: str,
) -> dict[str, Any]:
    """Resolve construct-assembly kwargs for ``modality`` ('peptide',
    'mrna', or any other registered modality) by reading the
    top-level modality section, then layering on the antigen-design
    knobs from ``vaccine_peptides:`` (so each modality picks them up
    unless it overrides them in its own section).

    Empty dict when no inputs apply — same shape as before so code
    paths that don't use the per-modality section behave identically.
    """
    out: dict[str, Any] = {}
    # Antigen-design knobs from vaccine_peptides: thread into every
    # modality. Modality-specific overrides in ``<modality>:`` win.
    vp = _resolve_dotted(config, 'vaccine_peptides')
    if isinstance(vp, dict):
        for k in _ANTIGEN_DESIGN_KNOBS:
            v = vp.get(k)
            if v is not None:
                out[k] = v
    section = _resolve_dotted(config, modality)
    if isinstance(section, dict):
        for k, v in section.items():
            # ``manufacturability`` is a sub-section in the YAML
            # schema; it never goes into the construct-config kwargs
            # (those are flat). The per-modality manufacturability
            # config rides through ``_VACCINE_CONFIG_MAPPING`` for
            # now (will move onto PeptideConstructConfig once the
            # in-code split lands).
            if k == 'manufacturability':
                continue
            if v is None:
                continue
            out[k] = v
    return out


def extract_manufacturability_config_kwargs(
    config: dict[str, Any],
) -> dict[str, Any]:
    """Extract ManufacturabilityConfig kwargs from the YAML
    ``peptide.manufacturability`` sub-section. Returns an empty dict
    when the sub-section is absent — caller should use
    ``ManufacturabilityConfig()`` defaults in that case."""
    from ..manufacturability import resolve_manufacturability_rules

    kwargs = _extract_via_mapping(
        config, _MANUFACTURABILITY_CONFIG_MAPPING)
    if "rules" in kwargs and kwargs["rules"] is not None:
        kwargs["rules"] = resolve_manufacturability_rules(kwargs["rules"])
    return kwargs


def extract_safety_policy_config_kwargs(
    config: dict[str, Any],
) -> dict[str, Any]:
    """Extract :class:`SafetyPolicyConfig` kwargs from ``vaccine_peptides.safety``."""
    section = _resolve_dotted(config, "vaccine_peptides.safety")
    if not isinstance(section, dict):
        return {}
    out = {
        k: v for k, v in section.items()
        if v is not None or k in ("max_shift_aa", "tissue_groups", "hitlist_release_path")
    }
    if out.get("mode") is False:
        # PyYAML 1.1 parses unquoted `mode: off` as boolean False.
        out["mode"] = "off"
    elif out.get("mode") is True:
        raise ValueError(
            "vaccine_peptides.safety.mode must be 'off', 'avoid', 'audit', or 'enforce' (got boolean true)"
        )
    return out


def extract_vaccine_config_kwargs(config: dict[str, Any]) -> dict[str, Any]:
    kwargs = _extract_via_mapping(config, _VACCINE_CONFIG_MAPPING)

    # VaccineConfig declares ranking_rules as Optional[tuple[str, ...]];
    # YAML gives us a list, so coerce. Manufacturability rules live
    # on ManufacturabilityConfig now (post-2.20) and are coerced in
    # ``extract_manufacturability_config_kwargs``.
    if "ranking_rules" in kwargs and kwargs["ranking_rules"] is not None:
        kwargs["ranking_rules"] = tuple(kwargs["ranking_rules"])
    if (
        "included_lens_sources" in kwargs
        and kwargs["included_lens_sources"] is not None
    ):
        kwargs["included_lens_sources"] = tuple(
            kwargs["included_lens_sources"]
        )

    # When preferred_peptide_length is set but min/max are not,
    # default them to match preferred so the range is consistent.
    if "preferred_peptide_length" in kwargs:
        pref = kwargs["preferred_peptide_length"]
        kwargs.setdefault("min_peptide_length", pref)
        kwargs.setdefault("max_peptide_length", pref)

    # Handle num_target_epitopes_to_keep from two possible locations;
    # error if both are set.
    from_vaccine = _resolve_dotted(
        config, "vaccine_peptides.max_epitopes_per_candidate"
    )
    from_epitopes = _resolve_dotted(
        config, "epitopes.top_epitopes_per_candidate"
    )
    if from_vaccine is not _MISSING and from_epitopes is not _MISSING:
        raise ValueError(
            "Cannot set both vaccine_peptides.max_epitopes_per_candidate "
            "and epitopes.top_epitopes_per_candidate. Use one or the other."
        )
    if from_vaccine is not _MISSING:
        kwargs["num_target_epitopes_to_keep"] = from_vaccine
    elif from_epitopes is not _MISSING:
        kwargs["num_target_epitopes_to_keep"] = from_epitopes

    return kwargs
