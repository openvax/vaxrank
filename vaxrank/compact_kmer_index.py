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
lazily builds a vectorized 4-mer bucket index (two flat NumPy integer arrays,
zero Python objects per k-mer) for exact sub-millisecond membership checks.
On disk, files use a self-identifying gzip-compressed binary format
(``VXKMER01``) with an embedded SHA-256 checksum and atomic ``os.replace``
publication.
"""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Iterable, Iterator, Set
import gzip
import hashlib
import os
import struct
import tempfile
import threading

import numpy as np

COMPACT_INDEX_MAGIC = b"VXKMER01"
_HEADER_STRUCT = struct.Struct("<8sIIQ32s")  # magic, min_len, max_len, haystack_len, sha256
_INDEX_MIN_HAYSTACK_BYTES = 65_536
_N_BUCKETS = 1 << 20  # 4 ASCII uppercase letters x 5 bits each

# Precomputed ASCII uppercase lookup table: A..Z -> 0..25, everything else -> 26.
_ASCII_LUT = np.full(256, 26, dtype=np.uint32)
for _i in range(26):
    _ASCII_LUT[ord("A") + _i] = _i


class CompactKmerIndex(Set):
    """Exact read-only ``collections.abc.Set`` of all k-mers in ``[min_len, max_len]``."""

    __slots__ = (
        "_haystack",
        "min_len",
        "max_len",
        "_offsets",
        "_positions",
        "_entry_starts",
        "_index_lock",
        "_cached_len",
    )

    def __init__(self, haystack: bytes, min_len: int, max_len: int):
        if min_len < 0 or max_len < 0:
            raise ValueError(f"k-mer lengths must be non-negative: {min_len}..{max_len}")
        self._haystack = haystack
        self.min_len = int(min_len)
        self.max_len = int(max_len)
        self._offsets: np.ndarray | None = None
        self._positions: np.ndarray | None = None
        self._entry_starts: np.ndarray | None = None
        self._index_lock = threading.Lock()
        self._cached_len: int | None = None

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
        for seq in retained:
            if "\x00" in seq:
                raise ValueError("Protein sequence contains NUL byte")
        haystack = b"\x00".join(seq.encode("utf-8") for seq in retained)
        return cls(haystack, min_len, max_len)

    @property
    def haystack_bytes(self) -> int:
        return len(self._haystack)

    def _ensure_4mer_index(self) -> tuple[np.ndarray, np.ndarray]:
        if self._offsets is not None and self._positions is not None:
            return self._offsets, self._positions
        with self._index_lock:
            if self._offsets is not None and self._positions is not None:
                return self._offsets, self._positions
            arr = np.frombuffer(self._haystack, dtype=np.uint8)
            if len(arr) < 4:
                offsets = np.zeros(_N_BUCKETS + 1, dtype=np.uint32)
                positions = np.empty(0, dtype=np.uint32)
            else:
                mapped = _ASCII_LUT[arr]
                valid = (
                    (mapped[:-3] < 26)
                    & (mapped[1:-2] < 26)
                    & (mapped[2:-1] < 26)
                    & (mapped[3:] < 26)
                )
                pos_dtype = np.uint64 if len(arr) >= (1 << 32) else np.uint32
                pos = np.flatnonzero(valid).astype(pos_dtype, copy=False)
                if len(pos) == 0:
                    offsets = np.zeros(_N_BUCKETS + 1, dtype=pos_dtype)
                    positions = pos
                else:
                    codes = (
                        (mapped[pos] << 15)
                        | (mapped[pos + 1] << 10)
                        | (mapped[pos + 2] << 5)
                        | mapped[pos + 3]
                    )
                    counts = np.bincount(codes, minlength=_N_BUCKETS)
                    offsets = np.empty(_N_BUCKETS + 1, dtype=pos_dtype)
                    offsets[0] = 0
                    np.cumsum(counts, out=offsets[1:])
                    if pos_dtype == np.uint32:
                        packed = (codes.astype(np.uint64) << 32) | pos
                        packed.sort(kind="quicksort")
                        positions = packed.astype(np.uint32)
                    else:
                        order = np.argsort(codes, kind="quicksort")
                        positions = pos[order]
            self._offsets = offsets
            self._positions = positions
            return offsets, positions

    def _ensure_entry_starts(self) -> np.ndarray:
        if self._entry_starts is not None:
            return self._entry_starts
        with self._index_lock:
            if self._entry_starts is not None:
                return self._entry_starts
            if not self._haystack:
                starts = np.empty(0, dtype=np.uint32)
            else:
                arr = np.frombuffer(self._haystack, dtype=np.uint8)
                pos_dtype = np.uint64 if len(arr) >= (1 << 32) else np.uint32
                nuls = np.flatnonzero(arr == 0).astype(pos_dtype, copy=False)
                starts = np.empty(len(nuls) + 1, dtype=pos_dtype)
                starts[0] = 0
                if len(nuls):
                    starts[1:] = nuls + 1
            self._entry_starts = starts
            return starts

    def matching_entry_indices(self, item: str) -> set[int]:
        """Return 0-based sequence entry indices in ``_haystack`` containing ``item``."""
        if not isinstance(item, str) or not item or "\x00" in item:
            return set()
        haystack = self._haystack
        if not haystack:
            return set()
        needle = item.encode("utf-8")
        plen = len(needle)
        matched_positions: list[int] = []
        use_4mer = False
        if len(haystack) >= _INDEX_MIN_HAYSTACK_BYTES and plen >= 4 and plen == len(item):
            c0 = int(_ASCII_LUT[needle[0]])
            c1 = int(_ASCII_LUT[needle[1]])
            c2 = int(_ASCII_LUT[needle[2]])
            c3 = int(_ASCII_LUT[needle[3]])
            if c0 < 26 and c1 < 26 and c2 < 26 and c3 < 26:
                use_4mer = True
                offsets, positions = self._ensure_4mer_index()
                bucket = (c0 << 15) | (c1 << 10) | (c2 << 5) | c3
                lo = int(offsets[bucket])
                hi = int(offsets[bucket + 1])
                if lo == hi:
                    return set()
                for idx in positions[lo:hi].tolist():
                    if haystack[idx : idx + plen] == needle:
                        matched_positions.append(idx)
        if not use_4mer:
            start = 0
            while True:
                idx = haystack.find(needle, start)
                if idx == -1:
                    break
                matched_positions.append(idx)
                start = idx + 1
        if not matched_positions:
            return set()
        entry_starts = self._ensure_entry_starts()
        if len(matched_positions) == 1:
            return {int(bisect_right(entry_starts, matched_positions[0]) - 1)}
        indices = np.searchsorted(entry_starts, matched_positions, side="right") - 1
        return {int(i) for i in indices.tolist()}

    @classmethod
    def _from_iterable(cls, values):
        """Set operations can yield arbitrary subsets, including non-indexed lengths."""
        return frozenset(values)

    def __contains__(self, item: object) -> bool:
        if not isinstance(item, str):
            return False
        plen = len(item)
        if plen < self.min_len or plen > self.max_len or plen == 0 or "\x00" in item:
            return False
        haystack = self._haystack
        if not haystack:
            return False
        needle = item.encode("utf-8")
        if len(haystack) < _INDEX_MIN_HAYSTACK_BYTES or plen < 4 or len(needle) != plen:
            return needle in haystack
        b0, b1, b2, b3 = needle[0], needle[1], needle[2], needle[3]
        c0 = int(_ASCII_LUT[b0])
        c1 = int(_ASCII_LUT[b1])
        c2 = int(_ASCII_LUT[b2])
        c3 = int(_ASCII_LUT[b3])
        if c0 >= 26 or c1 >= 26 or c2 >= 26 or c3 >= 26:
            return needle in haystack
        offsets, positions = self._ensure_4mer_index()
        bucket = (c0 << 15) | (c1 << 10) | (c2 << 5) | c3
        lo = int(offsets[bucket])
        hi = int(offsets[bucket + 1])
        if lo == hi:
            return False
        for idx in positions[lo:hi].tolist():
            if haystack[idx : idx + plen] == needle:
                return True
        return False

    def __iter__(self) -> Iterator[str]:
        if not self._haystack or self.min_len > self.max_len or self.max_len <= 0:
            return
        seen: set[str] = set()
        effective_min = max(1, self.min_len)
        for raw_seq in self._haystack.split(b"\x00"):
            seq = raw_seq.decode("utf-8")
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
        if not self._haystack or self.min_len > self.max_len or self.max_len <= 0:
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
                and self._haystack == other._haystack
            ):
                return True
        return super().__eq__(other)

    def __getstate__(self):
        return (self._haystack, self.min_len, self.max_len)

    def __setstate__(self, state):
        haystack, min_len, max_len = state
        self._haystack = haystack
        self.min_len = int(min_len)
        self.max_len = int(max_len)
        self._offsets = None
        self._positions = None
        self._entry_starts = None
        self._index_lock = threading.Lock()
        self._cached_len = None

    def save_atomic(self, path: str | os.PathLike[str], *, compresslevel: int = 1) -> None:
        """Write index atomically with an embedded SHA-256 digest (#697)."""
        target = os.fspath(path)
        parent = os.path.dirname(os.path.abspath(target))
        os.makedirs(parent, exist_ok=True)
        digest = hashlib.sha256(self._haystack).digest()
        header = _HEADER_STRUCT.pack(
            COMPACT_INDEX_MAGIC,
            self.min_len,
            self.max_len,
            len(self._haystack),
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
                    gz.write(self._haystack)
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
