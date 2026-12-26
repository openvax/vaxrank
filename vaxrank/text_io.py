# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Lightweight text/tabular file helpers with magic-byte gzip detection."""

from __future__ import annotations

import gzip
from os import PathLike
from pathlib import Path
from typing import Literal

GZIP_MAGIC = b"\x1f\x8b"
DATASET_METADATA = "vaxrank_epitope_dataset"


def is_gzip_file(path: str | PathLike[str]) -> bool:
    """Return True if *path* begins with the two-byte gzip magic header."""
    try:
        with open(path, "rb") as raw:
            return raw.read(2) == GZIP_MAGIC
    except OSError:
        return False


def open_text_auto(path: str | PathLike[str], encoding: str = "utf-8"):
    """Open *path* as UTF-8 text, transparently decompressing gzip by magic bytes."""
    if is_gzip_file(path):
        return gzip.open(path, "rt", encoding=encoding)
    return open(path, "r", encoding=encoding)


def is_tsv_path(path: str | PathLike[str]) -> bool:
    """Return True if *path* is a TSV filename (allowing a trailing ``.gz``)."""
    name = Path(path).name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return name.endswith(".tsv")


def pandas_compression(path: str | PathLike[str]) -> Literal["gzip", "infer"]:
    """Return ``'gzip'`` when *path* has gzip magic bytes, else ``'infer'``."""
    return "gzip" if is_gzip_file(path) else "infer"


def native_table_separator(path, header=None):
    """Detect tab vs comma delimiter for tabular exports (``.tsv``, ``.csv``,
    Salmon ``quant.sf``, RSEM ``.results``, ``.tab``, ``.txt``, etc.)."""
    name = Path(path).name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if is_tsv_path(path):
        if header is None:
            if not Path(path).is_file():
                return "\t"
            with open_text_auto(path) as stream:
                header = next((line for line in stream if not line.startswith("#")), "")
        return "," if "," in header and "\t" not in header else "\t"
    if name.endswith((".sf", ".tab", ".results")):
        if header is None:
            if not Path(path).is_file():
                return "\t"
            with open_text_auto(path) as stream:
                header = next((line for line in stream if not line.startswith("#")), "")
        return "," if "," in header and "\t" not in header else "\t"
    if header is None and Path(path).is_file():
        with open_text_auto(path) as stream:
            header = next((line for line in stream if not line.startswith("#")), "")
    if header is not None and "\t" in header and header.count("\t") >= header.count(","):
        return "\t"
    return ","
