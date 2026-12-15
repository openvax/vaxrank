"""Actionable allele checks at prediction input boundaries, not rendering."""

from functools import lru_cache

from mhcgnomes import ParseError
from topiary import canonical_allele_name
from topiary.ranking import KIND_ALIASES

from . import cells
from .allele_evidence import is_allele_scoped_kind


@lru_cache(maxsize=4096)
def parse_prediction_allele(allele):
    return canonical_allele_name(allele)


_ALLELE_FREE_METHOD_KINDS = frozenset({
    ("calis", "immunogenicity"),
    ("neoag_gbm", "immunogenicity"),
    ("neoag-gbm", "immunogenicity"),
    ("repitope", "immunogenicity"),
})


def _resolved_mhc_dependence(kind, predictor_name=None, kind_support=None, mhc_dependence=None):
    dep = cells.text(mhc_dependence)
    if dep:
        return dep
    method = cells.text(predictor_name)
    if kind_support and method:
        method_lower = method.lower()
        for key, per_kind in kind_support.items():
            if str(key).lower() == method_lower and isinstance(per_kind, dict):
                entry = per_kind.get(kind)
                if isinstance(entry, dict) and entry.get("mhc_dependence"):
                    return str(entry["mhc_dependence"])
    if method and (method.lower(), kind) in _ALLELE_FREE_METHOD_KINDS:
        return "none"
    return None


def validate_prediction_allele(
    kind,
    allele,
    location,
    *,
    predictor_name=None,
    kind_support=None,
    mhc_dependence=None,
):
    """Require an allele for MHC-scoped evidence, leaving peptide data free."""
    kind = KIND_ALIASES.get(str(kind).lower(), kind)
    text = cells.text(allele)
    if not text:
        dep = _resolved_mhc_dependence(
            kind,
            predictor_name=predictor_name,
            kind_support=kind_support,
            mhc_dependence=mhc_dependence,
        )
        if dep == "none":
            return
        if dep == "single_allele" or is_allele_scoped_kind(kind):
            raise ValueError(f"{location}: {kind} prediction requires a patient allele")
        return
    try:
        parse_prediction_allele(text)
    except (ParseError, TypeError, ValueError) as error:
        raise ValueError(f"{location}: invalid allele {text!r} for {kind}: {error}") from error


def validate_peptide_alleles(peptide, location, *, kind_support=None):
    """Validate all leaves and comparator contexts without changing objects."""
    for prediction in peptide.predictions_flat():
        validate_prediction_allele(
            prediction.kind,
            prediction.allele,
            f"{location}, peptide {peptide.sequence!r}, predictor {prediction.predictor_name!r}",
            predictor_name=prediction.predictor_name,
            kind_support=kind_support,
        )
    for name, comparator in getattr(peptide, "comparators", {}).items():
        validate_peptide_alleles(
            comparator,
            f"{location}, comparator {name!r}",
            kind_support=kind_support,
        )


def validate_prediction_frame(frame, location, *, kind_support=None):
    """Validate normalized predictor output, preserving its row provenance."""
    for row_number, (_, row) in enumerate(frame.iterrows(), start=2):
        validate_prediction_allele(
            row.get("kind"),
            row.get("allele"),
            f"{location}, normalized row {row_number}, "
            f"variant {cells.text(row.get('variant'))!r}, peptide {row.get('peptide')!r}",
            predictor_name=row.get("prediction_method_name"),
            kind_support=kind_support,
            mhc_dependence=row.get("source_prediction_mhc_dependence") or row.get("mhc_dependence"),
        )


def validate_allele_arguments(args):
    """Reject an unparseable ``--mhc-alleles`` or ``--mhc-alleles-file`` entry as typed.

    mhctools normalizes names it cannot parse (it strips the ``*`` separator),
    so by the time a later check fails the message shows a spelling the user
    never wrote. Checking the raw tokens first names the flag and the entry.
    """
    entries = [("--mhc-alleles", token)
               for group in (getattr(args, "mhc_alleles", None) or "").split(",")
               for token in group.split()]
    path = getattr(args, "mhc_alleles_file", None)
    if path:
        from .text_io import open_text_auto

        try:
            with open_text_auto(path) as stream:
                entries += [("--mhc-alleles-file", line.strip()) for line in stream if line.strip()]
        except UnicodeDecodeError as error:
            raise ValueError(
                f"--mhc-alleles-file: {path!r} is not valid UTF-8 text: {error}"
            ) from error
    for flag, token in entries:
        try:
            parse_prediction_allele(token)
        except (ParseError, TypeError, ValueError) as error:
            raise ValueError(f"{flag}: cannot parse {token!r} as an MHC allele") from error
