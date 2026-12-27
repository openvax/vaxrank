# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Single source of truth for the set of vaccine modalities vaxrank
knows how to design (today: ``peptide`` and ``mrna``; future:
``dna``, …).
"""

from __future__ import annotations

from typing import Any

_MODALITIES = ('peptide', 'mrna')


def known_modalities() -> tuple[str, ...]:
    """Names of registered modalities, in registration order."""
    return _MODALITIES


def resolve_vaccine_types(args_or_types: Any = None) -> list[str]:
    """Return the ordered, deduplicated list of active vaccine modalities.

    Parameters
    ----------
    args_or_types : object, str, sequence of str, or None, optional
        Either a CLI/config object exposing ``vaccine_type``, a single modality
        name, an iterable of modality names, or ``None`` (defaults to all
        registered modalities in :func:`known_modalities`).

    Returns
    -------
    list of str
    """
    from collections.abc import Iterable, Mapping

    if args_or_types is None:
        raw: Any = list(_MODALITIES)
    elif isinstance(args_or_types, str):
        raw = [args_or_types]
    elif isinstance(args_or_types, Iterable) and not isinstance(args_or_types, (bytes, bytearray, Mapping)):
        raw = list(args_or_types) or list(_MODALITIES)
    else:
        raw = getattr(args_or_types, 'vaccine_type', None) or list(_MODALITIES)
        if isinstance(raw, str):
            raw = [raw]
        elif isinstance(raw, Iterable) and not isinstance(raw, (bytes, bytearray, Mapping)):
            raw = list(raw) or list(_MODALITIES)
    known = set(_MODALITIES)
    seen: set[str] = set()
    types: list[str] = []
    for modality in raw:
        if modality in seen:
            continue
        seen.add(modality)
        if modality not in known:
            raise ValueError(
                "Unknown vaccine type %r. Known: %s." % (
                    modality, sorted(known)))
        types.append(modality)
    return types
