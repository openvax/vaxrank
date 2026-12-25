"""Resolve RNA reconstruction settings without changing peptide/DNA padding."""

from isovar import PROTEIN_SEQUENCE_DEFAULTS

from ..config.defaults import DEFAULT_PREFERRED_PEPTIDE_LENGTH

# Only these Isovar options have YAML counterparts. Keep explicit CLI values,
# including those equal to an upstream default, distinguishable until merging.
ISOVAR_CONFIG_FIELDS = (
    "protein_sequence_length",
    "protein_context_peptide_length",
    "protein_sequence_preference",
    "min_protein_sequence_support_fraction",
    "min_variant_sequence_coverage",
)


def resolve_isovar_args(args, vaccine_config, merged_config):
    """Apply explicit CLI > YAML > defaults before creating Isovar's creator.

    An explicit protein length takes precedence over legacy padding. With
    neither supplied, leave the length unset so Isovar derives its adaptive
    request from the resolved peptide size. Keep the effective settings on
    the namespace for saved run provenance; no RNA policy is applied to
    external predictions, cached reports, or the DNA-only fallback.
    """
    config = merged_config.get("isovar", {})
    vaccine = merged_config.get("vaccine_peptides", {})
    explicit_protein_len = (
        getattr(args, "protein_sequence_length", None) is not None
        or config.get("protein_sequence_length") is not None
    )
    explicit_context_pep_len = (
        getattr(args, "protein_context_peptide_length", None) is not None
        or config.get("protein_context_peptide_length") is not None
    )
    explicit_vaccine_size = (
        getattr(args, "vaccine_peptide_length", None) is not None
        or vaccine.get("preferred_length") is not None
        or vaccine_config.preferred_peptide_length != DEFAULT_PREFERRED_PEPTIDE_LENGTH
    )
    for name in ISOVAR_CONFIG_FIELDS:
        value = getattr(args, name, None)
        if value is None:
            value = config.get(name)
        if value is None:
            if name == "protein_context_peptide_length" and explicit_vaccine_size:
                value = vaccine_config.preferred_peptide_length
            else:
                value = PROTEIN_SEQUENCE_DEFAULTS[name]
        setattr(args, name, value)

    padding = getattr(args, "padding_around_mutation", None)
    if padding is None:
        padding = vaccine.get("padding_around_mutation")
    explicit_padding_applied = False
    if args.protein_sequence_length is None and padding is not None:
        args.protein_sequence_length = vaccine_config.preferred_peptide_length + 2 * padding
        explicit_padding_applied = True

    default_ctx_len = PROTEIN_SEQUENCE_DEFAULTS["protein_context_peptide_length"]
    matches_isovar_default = (
        args.protein_sequence_length is None
        and args.protein_context_peptide_length == default_ctx_len
    )
    if explicit_protein_len:
        context_source = "explicit_protein_length"
    elif explicit_padding_applied:
        context_source = "explicit_padding"
    elif explicit_context_pep_len:
        context_source = "explicit_context_peptide_length"
    elif not matches_isovar_default and explicit_vaccine_size:
        context_source = "vaccine_design_size"
    else:
        context_source = "isovar_default"

    args.vaxrank_context_source = context_source
    args.vaxrank_window_scope = (
        "isovar_default" if matches_isovar_default else "vaccine_design_extended"
    )
