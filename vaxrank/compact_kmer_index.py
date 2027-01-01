# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Compact, zero-GC-overhead exact k-mer membership index (#697).

Storing all 8-11-mers of a full human reference proteome (~45M distinct strings)
as a Python ``set[str]`` consumes ~7 GiB of RAM, spends >30 minutes in
``pickle.dump``, and stalls CPython's cyclic GC in ``set_traverse`` for >20
minutes.

:class:`CompactKmerIndex` keeps the complete annotated protein inventory in one
contiguous ``bytes`` buffer (separated by ``b"\\x00"``, ~46 MB for human) and
delegates exact substring lookup and source positions to Topiary's
ProteinSequenceIndex. The set view adds peptide length bounds and cache I/O.
On disk, files use a self-identifying gzip-compressed binary format
(``VXKMER01``) with an embedded SHA-256 checksum and atomic ``os.replace``
publication.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Set
import gzip
import hashlib
import json
import mmap
import os
from pathlib import Path
import shutil
import struct
import tempfile

import numpy as np
from topiary import ProteinSequenceIndex

from .file_digest import file_sha256

COMPACT_INDEX_MAGIC = b"VXKMER01"
# The v1 source snapshot spans all lengths. Query policies supply narrower bounds.
SOURCE_MAX_LENGTH = 1 << 30
MMAP_INDEX_FORMAT = "vaxrank.compact_kmer_mmap.v1"
_HEADER_STRUCT = struct.Struct("<8sIIQ32s")  # magic, min_len, max_len, haystack_len, sha256


def _fsync_file(path: Path) -> None:
    with open(path, "rb") as handle:
        os.fsync(handle.fileno())


def _open_readonly_mmap(path: Path) -> bytes | mmap.mmap:
    size = path.stat().st_size
    if size == 0:
        return b""
    fd = os.open(path, os.O_RDONLY)
    try:
        return mmap.mmap(fd, 0, access=mmap.ACCESS_READ)
    finally:
        # POSIX keeps the mapping alive after closing the descriptor.
        os.close(fd)


class CompactKmerIndex(Set):
    """Exact read-only ``collections.abc.Set`` of all k-mers in ``[min_len, max_len]``."""

    __slots__ = ("sequences", "min_len", "max_len", "_cached_len")

    def __init__(
        self,
        haystack: bytes | mmap.mmap | ProteinSequenceIndex,
        min_len: int,
        max_len: int,
        *,
        offsets: np.ndarray | None = None,
        positions: np.ndarray | None = None,
        entry_starts: np.ndarray | None = None,
    ):
        if min_len < 0 or max_len < 0:
            raise ValueError(f"k-mer lengths must be non-negative: {min_len}..{max_len}")
        if (offsets is None) != (positions is None):
            raise ValueError("Prefix offsets and positions must be supplied together")
        if isinstance(haystack, ProteinSequenceIndex):
            if entry_starts is not None or offsets is not None:
                raise ValueError("A protein index already supplies the position arrays")
            self.sequences = haystack
        else:
            self.sequences = ProteinSequenceIndex(
                haystack, entry_starts=entry_starts,
                prefix_table=(offsets, positions) if offsets is not None and positions is not None else None,
            )
        self.min_len = int(min_len)
        self.max_len = int(max_len)
        self._cached_len: int | None = None

    @classmethod
    def from_source_sequences(cls, proteins: Iterable[str]) -> "CompactKmerIndex":
        """Keep source ordinals and repeats aligned with the original records.

        Parameters
        ----------
        proteins : iterable of str
            Protein sequences in the same order as their source metadata.

        Returns
        -------
        CompactKmerIndex
            A source index with no query-specific length restrictions.
        """
        return cls(ProteinSequenceIndex.from_sequences(proteins), 1, SOURCE_MAX_LENGTH)

    @classmethod
    def from_proteins(
        cls,
        proteins: Iterable[str],
        min_len: int,
        max_len: int,
    ) -> "CompactKmerIndex":
        """Build a canonical index from unique protein sequences."""
        if min_len > max_len or max_len <= 0:
            return cls(b"", min_len, max_len)
        effective_min = max(1, min_len)
        retained = sorted({
            seq for seq in proteins
            if seq and len(seq) >= effective_min
        })
        return cls(ProteinSequenceIndex.from_sequences(retained), min_len, max_len)

    @property
    def haystack_bytes(self) -> int:
        return len(self.sequences.buffer)

    def num_entries(self) -> int:
        """Number of records in source order, including repeated sequences."""
        return len(self.sequences)

    def entry_sequence_bytes(self, entry_idx: int) -> bytes:
        """Return the UTF-8 protein bytes at a source index."""
        return self.sequences.entry_sequence(entry_idx).encode()

    def entry_sequence(self, entry_idx: int) -> str:
        """Return a protein from the source snapshot by record number."""
        return self.sequences.entry_sequence(entry_idx)

    def matching_entry_indices(self, item: str) -> set[int]:
        """Return exact source matches independently of set length bounds."""
        return self.sequences.matching_entry_indices(item)

    @classmethod
    def _from_iterable(cls, values):
        """Set operations can yield arbitrary subsets, including non-indexed lengths."""
        return frozenset(values)

    def __bool__(self) -> bool:
        """Fast truthiness check without materializing all k-mers via ``__len__``."""
        if not self.sequences.buffer or self.min_len > self.max_len or self.max_len <= 0:
            return False
        effective_min = max(1, self.min_len)
        starts = self.sequences.entry_starts
        n_entries = len(starts)
        if n_entries == 0:
            return False
        if n_entries == 1:
            return len(self.sequences.buffer) - int(starts[0]) >= effective_min
        ends = np.empty(n_entries, dtype=np.uint64)
        ends[:-1] = starts[1:].astype(np.uint64) - 1
        ends[-1] = len(self.sequences.buffer)
        lengths = ends - starts.astype(np.uint64)
        return bool(np.any(lengths >= effective_min))

    def __contains__(self, item: object) -> bool:
        return (isinstance(item, str) and self.min_len <= len(item) <= self.max_len
                and item in self.sequences)

    def __iter__(self) -> Iterator[str]:
        if not self.sequences.buffer or self.min_len > self.max_len or self.max_len <= 0:
            return
        seen: set[str] = set()
        effective_min = max(1, self.min_len)
        for entry_idx in range(len(self.sequences)):
            seq = self.sequences.entry_sequence(entry_idx)
            seq_len = len(seq)
            for k in range(effective_min, min(self.max_len, seq_len) + 1):
                for j in range(seq_len - k + 1):
                    kmer = seq[j : j + k]
                    if kmer not in seen:
                        seen.add(kmer)
                        yield kmer

    def __len__(self) -> int:
        if self._cached_len is not None:
            return self._cached_len
        if not self.sequences.buffer or self.min_len > self.max_len or self.max_len <= 0:
            self._cached_len = 0
            return 0
        count = sum(1 for _ in self)
        self._cached_len = count
        return count

    def __eq__(self, other: object) -> bool:
        if isinstance(other, CompactKmerIndex):
            if (
                self.min_len == other.min_len
                and self.max_len == other.max_len
                and len(self.sequences.buffer) == len(other.sequences.buffer)
                and memoryview(self.sequences.buffer) == memoryview(other.sequences.buffer)
            ):
                return True
        return super().__eq__(other)

    def __getstate__(self):
        return (bytes(self.sequences.buffer), self.min_len, self.max_len)

    def __setstate__(self, state):
        self.__init__(*state)

    def save_atomic(self, path: str | os.PathLike[str], *, compresslevel: int = 1) -> None:
        """Write index atomically with an embedded SHA-256 digest (#697)."""
        target = os.fspath(path)
        parent = os.path.dirname(os.path.abspath(target))
        os.makedirs(parent, exist_ok=True)
        digest = hashlib.sha256(self.sequences.buffer).digest()
        header = _HEADER_STRUCT.pack(
            COMPACT_INDEX_MAGIC,
            self.min_len,
            self.max_len,
            len(self.sequences.buffer),
            digest,
        )
        tmp_path = None
        try:
            with tempfile.NamedTemporaryFile(
                dir=parent,
                prefix=".tmp-kmer-",
                suffix=".part",
                delete=False,
            ) as tmp_file:
                tmp_path = tmp_file.name
                with gzip.GzipFile(fileobj=tmp_file, mode="wb", compresslevel=compresslevel) as gz:
                    gz.write(header)
                    gz.write(self.sequences.buffer)
                tmp_file.flush()
                os.fsync(tmp_file.fileno())
            os.replace(tmp_path, target)
            tmp_path = None
        finally:
            if tmp_path is not None:
                try:
                    os.unlink(tmp_path)
                except OSError:
                    pass

    def save_mmap_dir(
        self,
        directory: str | os.PathLike[str],
        *,
        force: bool = False,
    ) -> Path:
        """Persist haystack and precomputed 4-mer arrays atomically for zero-copy mmap load."""
        target = Path(directory)
        parent = target.parent
        parent.mkdir(parents=True, exist_ok=True)

        def same_snapshot() -> bool:
            if not target.exists():
                return False
            try:
                saved = self.load_mmap_dir(
                    target,
                    expected_min_len=self.min_len,
                    expected_max_len=self.max_len,
                    verify_checksum=True,
                )
            except (OSError, ValueError):
                return False
            # Set equality would lose both record order and duplicate origins.
            return memoryview(saved.sequences.buffer) == memoryview(self.sequences.buffer)

        if not force and same_snapshot():
            return target

        entry_starts = self.sequences.entry_starts
        table = self.sequences.prefix_table

        tmp_dir = Path(tempfile.mkdtemp(prefix=".tmp-kmer-mmap-", dir=str(parent)))
        try:
            hay_path = tmp_dir / "haystack.bin"
            with open(hay_path, "wb") as handle:
                if self.sequences.buffer:
                    handle.write(self.sequences.buffer)
                handle.flush()
                os.fsync(handle.fileno())

            manifest: dict[str, object] = {
                "format": MMAP_INDEX_FORMAT,
                "min_len": self.min_len,
                "max_len": self.max_len,
                "haystack_len": self.haystack_bytes,
                "haystack_sha256": hashlib.sha256(self.sequences.buffer).hexdigest(),
                "has_4mer_index": table is not None,
            }
            arrays = {"entry_starts": entry_starts}
            if table is not None:
                arrays["offsets"], arrays["positions"] = table
            for name, array in arrays.items():
                path = tmp_dir / f"{name}.npy"
                np.save(path, array, allow_pickle=False)
                _fsync_file(path)
                manifest[f"{name}_len"] = len(array)
                manifest[f"{name}_dtype"] = str(array.dtype)
                manifest[f"{name}_file_bytes"] = path.stat().st_size

            manifest_path = tmp_dir / "manifest.json"
            manifest_bytes = json.dumps(manifest, sort_keys=True, indent=2).encode("utf-8")
            with open(manifest_path, "wb") as handle:
                handle.write(manifest_bytes)
                handle.flush()
                os.fsync(handle.fileno())

            if target.exists():
                if not force and same_snapshot():
                    shutil.rmtree(tmp_dir, ignore_errors=True)
                    return target
                backup = Path(tempfile.mkdtemp(prefix=".old-kmer-mmap-", dir=str(parent)))
                backup.rmdir()
                try:
                    os.rename(target, backup)
                    os.rename(tmp_dir, target)
                except OSError:
                    if not target.exists() and backup.exists():
                        try:
                            os.rename(backup, target)
                        except OSError:
                            pass
                    raise
                else:
                    shutil.rmtree(backup, ignore_errors=True)
            else:
                try:
                    os.rename(tmp_dir, target)
                except OSError:
                    if same_snapshot():
                        shutil.rmtree(tmp_dir, ignore_errors=True)
                        return target
                    raise
            return target
        except BaseException:
            shutil.rmtree(tmp_dir, ignore_errors=True)
            raise

    @classmethod
    def load_mmap_dir(
        cls,
        directory: str | os.PathLike[str],
        *,
        expected_min_len: int | None = None,
        expected_max_len: int | None = None,
        verify_checksum: bool = False,
    ) -> "CompactKmerIndex":
        """Open a persisted mmap directory with zero-copy NumPy and haystack views."""
        root = Path(directory)
        manifest_path = root / "manifest.json"
        if not manifest_path.is_file():
            raise ValueError(f"Missing mmap index manifest: {manifest_path}")
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise ValueError(f"Corrupt mmap index manifest {manifest_path}: {error}") from error
        if not isinstance(manifest, dict) or manifest.get("format") != MMAP_INDEX_FORMAT:
            raise ValueError(f"Unrecognized mmap index format in {manifest_path}")

        min_len = int(manifest["min_len"])
        max_len = int(manifest["max_len"])
        if expected_min_len is not None and min_len != expected_min_len:
            raise ValueError(
                f"Compact k-mer index min_len mismatch: expected {expected_min_len}, got {min_len}"
            )
        if expected_max_len is not None and max_len != expected_max_len:
            raise ValueError(
                f"Compact k-mer index max_len mismatch: expected {expected_max_len}, got {max_len}"
            )

        hay_path = root / "haystack.bin"
        expected_hay_len = int(manifest["haystack_len"])
        if not hay_path.is_file() or hay_path.stat().st_size != expected_hay_len:
            raise ValueError(f"Truncated or missing mmap haystack: {hay_path}")
        if verify_checksum:
            actual = file_sha256(str(hay_path))
            if actual != manifest.get("haystack_sha256"):
                raise ValueError(f"Corrupt mmap haystack SHA-256 mismatch: {hay_path}")

        names = ["entry_starts"]
        if manifest.get("has_4mer_index"):
            names.extend(("offsets", "positions"))
        arrays = {}
        for name in names:
            path = root / f"{name}.npy"
            if not path.is_file() or path.stat().st_size != manifest.get(f"{name}_file_bytes"):
                raise ValueError(f"Truncated or missing {name} array: {path}")
            array = np.load(path, mmap_mode="r", allow_pickle=False)
            if array.ndim != 1 or len(array) != manifest.get(f"{name}_len"):
                raise ValueError(f"Corrupt {name} array shape in {path}")
            arrays[name] = array
        return cls(_open_readonly_mmap(hay_path), min_len, max_len, **arrays)

    @classmethod
    def from_bytes_payload(
        cls,
        payload: bytes,
        *,
        expected_min_len: int | None = None,
        expected_max_len: int | None = None,
    ) -> "CompactKmerIndex":
        """Parse and checksum-verify a ``VXKMER01`` binary payload."""
        if len(payload) < _HEADER_STRUCT.size:
            raise ValueError("Truncated compact k-mer index header")
        magic, min_len, max_len, haystack_len, expected_digest = _HEADER_STRUCT.unpack_from(payload, 0)
        if magic != COMPACT_INDEX_MAGIC:
            raise ValueError(f"Unrecognized compact k-mer index magic: {magic!r}")
        haystack = payload[_HEADER_STRUCT.size :]
        if len(haystack) != haystack_len:
            raise ValueError(
                f"Incomplete compact k-mer index payload: expected {haystack_len} bytes, got {len(haystack)}"
            )
        actual_digest = hashlib.sha256(haystack).digest()
        if actual_digest != expected_digest:
            raise ValueError("Corrupt compact k-mer index: SHA-256 digest mismatch")
        if expected_min_len is not None and min_len != expected_min_len:
            raise ValueError(
                f"Compact k-mer index min_len mismatch: expected {expected_min_len}, got {min_len}"
            )
        if expected_max_len is not None and max_len != expected_max_len:
            raise ValueError(
                f"Compact k-mer index max_len mismatch: expected {expected_max_len}, got {max_len}"
            )
        return cls(haystack, min_len, max_len)
