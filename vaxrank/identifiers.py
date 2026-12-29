# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.

"""Canonical forms for biological identifiers used across vaxrank."""

from collections.abc import Iterable
from typing import Optional

from pyensembl import normalize_ensembl_id
from topiary import canonical_allele_name


def clean_gene_name(value: str | Iterable[str] | None) -> str:
    """Normalize a gene name or semicolon-joined gene list by stripping blank entries (#1391).

    Prevents unnamed/intergenic transcripts alongside named genes from emitting
    leading, trailing, or repeated semicolons such as ``";NUSAP1"`` or ``"OC90;"``.
    """
    if value is None:
        return ""
    if isinstance(value, str):
        parts = value.split(";")
    else:
        parts = []
        for item in value:
            if item is None:
                continue
            parts.extend(str(item).split(";"))
    cleaned: list[str] = []
    seen: set[str] = set()
    for part in parts:
        token = part.strip()
        if token and token not in seen:
            seen.add(token)
            cleaned.append(token)
    return ";".join(cleaned)


def normalize_ensembl_gene_id(value: Optional[str]) -> str:
    """Strip whitespace and an optional Ensembl/GENCODE version suffix while preserving ``_PAR_Y``."""
    if value is None:
        return ""
    cleaned = str(value).strip()
    if not cleaned:
        return ""
    if cleaned.startswith("ENS"):
        normalized = normalize_ensembl_id(cleaned, preserve_par_y=True)
        if normalized != cleaned:
            return normalized
    if cleaned.endswith("_PAR_Y"):
        stem = cleaned[:-6].split(".", 1)[0]
        return f"{stem}_PAR_Y"
    return cleaned.split(".", 1)[0]


def normalize_mhc_allele(value: str) -> str:
    """Compatibility alias for Topiary's expressed-allele canonicalizer.

    Uses mhcgnomes through Topiary, matching prediction and exposure inputs.
    Genes, serotypes, allele groups and null alleles are not prediction alleles.
    """
    return canonical_allele_name(value)
