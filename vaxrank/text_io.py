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
PARQUET_MAGIC = b"PAR1"
DATASET_METADATA = "vaxrank_epitope_dataset"
DATASET_METADATA_V2 = "vaxrank_epitope_dataset_v2"


def is_gzip_file(path: str | PathLike[str]) -> bool:
    """Return True if *path* begins with the two-byte gzip magic header."""
    try:
        with open(path, "rb") as raw:
            return raw.read(2) == GZIP_MAGIC
    except OSError:
        return False


def is_parquet_path(path: str | PathLike[str]) -> bool:
    """Return True if *path* has a Parquet filename extension."""
    name = Path(path).name.lower()
    return name.endswith((".parquet", ".pq"))


def is_parquet_file(path: str | PathLike[str]) -> bool:
    """Return True if *path* begins with the four-byte Apache Parquet magic header."""
    try:
        with open(path, "rb") as raw:
            return raw.read(4) == PARQUET_MAGIC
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
    """Detect the tab or comma delimiter of a tabular export.

    ``.tsv`` names (in any case) are tab-delimited by definition, so the file
    is not opened. ``.tsv.gz`` files are tab-delimited unless their header
    shows commas and no tabs, because older Vaxrank versions wrote CSV text
    under that name; a missing one counts as tab-delimited. Other names
    (``.csv``, Salmon ``quant.sf``, RSEM ``.results``, ``.tab``, ``.txt``,
    etc.) are decided by their header line.

    Parameters
    ----------
    path : str or path-like
        File whose delimiter is wanted. A trailing ``.gz`` is ignored.
    header : str, optional
        Header line, when the caller has already read it. Otherwise the first
        line not starting with ``#`` is read from *path*, except for ``.csv``
        names, which are then taken to be comma-delimited.

    Returns
    -------
    str
        ``"\\t"`` or ``","``.
    """
    name = Path(path).name.lower()
    if name.endswith(".tsv"):
        return "\t"
    if name.endswith(".gz"):
        name = name[:-3]
    is_csv = name.endswith(".csv")
    if header is None:
        if is_csv:
            return ","
        try:
            with open_text_auto(path) as stream:
                header = next((line for line in stream if not line.startswith("#")), "")
        except FileNotFoundError:
            if name.endswith(".tsv"):
                return "\t"
            raise
    if "\t" in header and not (is_csv and "," in header):
        return "\t"
    if "," not in header and name.endswith((".tsv", ".sf", ".tab", ".results")):
        return "\t"
    return ","
