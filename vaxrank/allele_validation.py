"""Actionable allele checks at prediction input boundaries, not rendering."""

from functools import lru_cache

from mhcgnomes import ParseError
from topiary import canonical_allele_name

from . import cells
from .allele_evidence import (
    canonical_kind_name,
    mhc_dependence_text,
    resolved_mhc_dependence,
)


@lru_cache(maxsize=4096)
def parse_prediction_allele(allele):
    return canonical_allele_name(allele)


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
    canonical_kind = canonical_kind_name(kind)
    text = cells.text(allele)
    if not text:
        dep = resolved_mhc_dependence(
            canonical_kind,
            predictor_name=predictor_name,
            kind_support=kind_support,
            mhc_dependence=mhc_dependence,
        )
        if dep == "single_allele":
            raise ValueError(f"{location}: {canonical_kind} prediction requires a patient allele")
        return
    try:
        parse_prediction_allele(text)
    except (ParseError, TypeError, ValueError) as error:
        raise ValueError(
            f"{location}: invalid allele {text!r} for {canonical_kind}: {error}"
        ) from error


def validate_peptide_alleles(
    peptide,
    location,
    *,
    kind_support=None,
    validated_keys=None,
):
    """Validate all leaves and comparator contexts without changing objects."""
    for prediction in peptide.predictions_flat():
        key = (
            _validation_cache_key(
                prediction.kind,
                prediction.allele,
                prediction.predictor_name,
                None,
            )
            if validated_keys is not None
            else None
        )
        if validated_keys is not None and key is not None and key in validated_keys:
            continue
        validate_prediction_allele(
            prediction.kind,
            prediction.allele,
            f"{location}, peptide {peptide.sequence!r}, predictor {prediction.predictor_name!r}",
            predictor_name=prediction.predictor_name,
            kind_support=kind_support,
        )
        if validated_keys is not None and key is not None:
            validated_keys.add(key)
    for name, comparator in getattr(peptide, "comparators", {}).items():
        validate_peptide_alleles(
            comparator,
            f"{location}, comparator {name!r}",
            kind_support=kind_support,
            validated_keys=validated_keys,
        )


def _validation_cache_key(kind, allele, method, dep):
    """Return a hashable cache key for scalar cell values, or ``None`` for exotic objects.

    Normalizes ``float('nan')`` to ``None`` so repeated missing-allele rows hit
    the cache, while refusing to collapse unhashable or custom values into
    ``None`` (which would alias invalid objects onto already-validated blank rows).
    """
    tokens = []
    for value in (kind, allele, method, dep):
        if value is None or isinstance(value, (str, int, bool)):
            tokens.append((type(value), value))
        elif isinstance(value, float):
            tokens.append((None, None) if value != value else (float, value))
        else:
            return None
    return tuple(tokens)


def validate_prediction_frame(frame, location, *, kind_support=None):
    """Validate normalized predictor output, preserving its row provenance."""
    n_rows = len(frame)
    if n_rows == 0:
        return
    cols = frame.columns
    kinds = frame["kind"].tolist() if "kind" in cols else [None] * n_rows
    alleles = frame["allele"].tolist() if "allele" in cols else [None] * n_rows
    methods = (
        frame["prediction_method_name"].tolist()
        if "prediction_method_name" in cols
        else [None] * n_rows
    )
    src_deps = (
        frame["source_prediction_mhc_dependence"].tolist()
        if "source_prediction_mhc_dependence" in cols
        else None
    )
    raw_deps = (
        frame["mhc_dependence"].tolist()
        if "mhc_dependence" in cols
        else None
    )
    variants = frame["variant"].tolist() if "variant" in cols else None
    peptides = frame["peptide"].tolist() if "peptide" in cols else None

    validated_keys: set[tuple] = set()
    for idx in range(n_rows):
        kind = kinds[idx]
        allele = alleles[idx]
        method = methods[idx]
        src_dep = mhc_dependence_text(src_deps[idx]) if src_deps is not None else ""
        raw_dep = mhc_dependence_text(raw_deps[idx]) if raw_deps is not None else ""
        dep = src_dep or raw_dep or None
        cache_key = _validation_cache_key(kind, allele, method, dep)
        if cache_key is not None and cache_key in validated_keys:
            continue
        row_number = idx + 2
        variant = variants[idx] if variants is not None else None
        peptide = peptides[idx] if peptides is not None else None
        validate_prediction_allele(
            kind,
            allele,
            f"{location}, normalized row {row_number}, "
            f"variant {cells.text(variant)!r}, peptide {peptide!r}",
            predictor_name=method,
            kind_support=kind_support,
            mhc_dependence=dep,
        )
        if cache_key is not None:
            validated_keys.add(cache_key)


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
