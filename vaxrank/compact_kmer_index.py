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
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import mmap
import os
from pathlib import Path
import shutil
import struct
import tempfile
import threading

import numpy as np

COMPACT_INDEX_MAGIC = b"VXKMER01"
MMAP_INDEX_FORMAT = "vaxrank.compact_kmer_mmap.v1"
_HEADER_STRUCT = struct.Struct("<8sIIQ32s")  # magic, min_len, max_len, haystack_len, sha256
_INDEX_MIN_HAYSTACK_BYTES = 65_536
_PARALLEL_INDEX_MIN_BYTES = 1_000_000
_TAIL_FILTER_MIN_BUCKET = 32
_N_BUCKETS = 1 << 20  # 4 ASCII uppercase letters x 5 bits each
_SUB_BUCKETS = 1 << 15  # 3 trailing letters per first-letter shard

# Precomputed ASCII uppercase lookup table: A..Z -> 0..25, everything else -> 26.
_ASCII_LUT = np.full(256, 26, dtype=np.uint8)
for _i in range(26):
    _ASCII_LUT[ord("A") + _i] = _i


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


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


class CompactKmerIndex(Set):
    """Exact read-only ``collections.abc.Set`` of all k-mers in ``[min_len, max_len]``."""

    __slots__ = (
        "_haystack",
        "_haystack_u8",
        "min_len",
        "max_len",
        "_offsets",
        "_positions",
        "_entry_starts",
        "_index_lock",
        "_cached_len",
    )

    def __init__(
        self,
        haystack: bytes | mmap.mmap,
        min_len: int,
        max_len: int,
        *,
        offsets: np.ndarray | None = None,
        positions: np.ndarray | None = None,
        entry_starts: np.ndarray | None = None,
    ):
        if min_len < 0 or max_len < 0:
            raise ValueError(f"k-mer lengths must be non-negative: {min_len}..{max_len}")
        self._haystack: bytes | mmap.mmap = haystack
        self._haystack_u8: np.ndarray | None = None
        self.min_len = int(min_len)
        self.max_len = int(max_len)
        self._offsets: np.ndarray | None = offsets
        self._positions: np.ndarray | None = positions
        self._entry_starts: np.ndarray | None = entry_starts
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

    def _haystack_view(self) -> np.ndarray:
        view = self._haystack_u8
        if view is None:
            view = np.frombuffer(self._haystack, dtype=np.uint8)
            self._haystack_u8 = view
        return view

    def _build_4mer_index_serial(
        self,
        arr: np.ndarray,
        pos_dtype: type[np.uint32] | type[np.uint64],
    ) -> tuple[np.ndarray, np.ndarray]:
        mapped = _ASCII_LUT[arr]
        ok = mapped < 26
        valid = ok[:-3].copy()
        valid &= ok[1:-2]
        valid &= ok[2:-1]
        valid &= ok[3:]
        del ok
        pos = np.flatnonzero(valid).astype(pos_dtype, copy=False)
        del valid
        if len(pos) == 0:
            return np.zeros(_N_BUCKETS + 1, dtype=pos_dtype), pos
        codes = (
            (mapped[pos].astype(np.uint32) << 15)
            | (mapped[pos + 1].astype(np.uint32) << 10)
            | (mapped[pos + 2].astype(np.uint32) << 5)
            | mapped[pos + 3].astype(np.uint32)
        )
        counts = np.bincount(codes, minlength=_N_BUCKETS)
        offsets = np.empty(_N_BUCKETS + 1, dtype=pos_dtype)
        offsets[0] = 0
        np.cumsum(counts, out=offsets[1:])
        if pos_dtype is np.uint32:
            packed = (codes.astype(np.uint64) << 32) | pos
            packed.sort(kind="quicksort")
            positions = packed.astype(np.uint32)
        else:
            order = np.argsort(codes, kind="quicksort")
            positions = pos[order]
        return offsets, positions

    def _build_4mer_index_parallel(
        self,
        arr: np.ndarray,
        pos_dtype: type[np.uint32] | type[np.uint64],
    ) -> tuple[np.ndarray, np.ndarray]:
        # Partition by first amino acid (26 independent shards of ~1-2M entries)
        # so each uint64 sort stays in L3 cache and releases the GIL across cores.
        mapped = _ASCII_LUT[arr]
        ok = mapped < 26
        valid = ok[:-3].copy()
        valid &= ok[1:-2]
        valid &= ok[2:-1]
        valid &= ok[3:]
        del ok
        c0 = np.where(valid, mapped[:-3], np.uint8(26))
        del valid
        c0_counts = np.bincount(c0, minlength=27)[:26]
        total_valid = int(c0_counts.sum())
        if total_valid == 0:
            return (
                np.zeros(_N_BUCKETS + 1, dtype=pos_dtype),
                np.empty(0, dtype=pos_dtype),
            )
        c0_offsets = np.empty(27, dtype=np.uint64)
        c0_offsets[0] = 0
        np.cumsum(c0_counts, out=c0_offsets[1:])
        positions = np.empty(total_valid, dtype=pos_dtype)
        bucket_counts = np.zeros(_N_BUCKETS, dtype=np.uint64)

        def _sort_letter_shard(letter: int) -> None:
            if int(c0_counts[letter]) == 0:
                return
            p = np.flatnonzero(c0 == letter).astype(pos_dtype, copy=False)
            sub_codes = (
                (mapped[p + 1].astype(np.uint32) << 10)
                | (mapped[p + 2].astype(np.uint32) << 5)
                | mapped[p + 3].astype(np.uint32)
            )
            bucket_counts[letter << 15 : (letter + 1) << 15] = np.bincount(
                sub_codes, minlength=_SUB_BUCKETS
            )
            lo = int(c0_offsets[letter])
            hi = int(c0_offsets[letter + 1])
            if pos_dtype is np.uint32:
                packed = (sub_codes.astype(np.uint64) << 32) | p
                del sub_codes, p
                packed.sort(kind="quicksort")
                positions[lo:hi] = packed.astype(np.uint32)
            else:
                order = np.argsort(sub_codes, kind="quicksort")
                positions[lo:hi] = p[order]

        n_workers = min(8, os.cpu_count() or 1)
        if n_workers <= 1:
            for letter in range(26):
                _sort_letter_shard(letter)
        else:
            with ThreadPoolExecutor(max_workers=n_workers) as pool:
                list(pool.map(_sort_letter_shard, range(26)))

        offsets = np.empty(_N_BUCKETS + 1, dtype=pos_dtype)
        offsets[0] = 0
        np.cumsum(bucket_counts, out=offsets[1:])
        return offsets, positions

    def _ensure_4mer_index(self) -> tuple[np.ndarray, np.ndarray]:
        if self._offsets is not None and self._positions is not None:
            return self._offsets, self._positions
        with self._index_lock:
            if self._offsets is not None and self._positions is not None:
                return self._offsets, self._positions
            arr = self._haystack_view()
            if len(arr) < 4:
                offsets = np.zeros(_N_BUCKETS + 1, dtype=np.uint32)
                positions = np.empty(0, dtype=np.uint32)
            else:
                pos_dtype = np.uint64 if len(arr) >= (1 << 32) else np.uint32
                if len(arr) >= _PARALLEL_INDEX_MIN_BYTES:
                    offsets, positions = self._build_4mer_index_parallel(arr, pos_dtype)
                else:
                    offsets, positions = self._build_4mer_index_serial(arr, pos_dtype)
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
                arr = self._haystack_view()
                pos_dtype = np.uint64 if len(arr) >= (1 << 32) else np.uint32
                nuls = np.flatnonzero(arr == 0).astype(pos_dtype, copy=False)
                starts = np.empty(len(nuls) + 1, dtype=pos_dtype)
                starts[0] = 0
                if len(nuls):
                    starts[1:] = nuls + 1
            self._entry_starts = starts
            return starts

    def num_entries(self) -> int:
        """Return the number of NUL-delimited protein entries in the haystack."""
        return int(len(self._ensure_entry_starts()))

    def entry_sequence_bytes(self, entry_idx: int) -> bytes:
        """Return raw UTF-8 bytes for 0-based protein entry ``entry_idx``."""
        starts = self._ensure_entry_starts()
        n_entries = len(starts)
        if entry_idx < 0:
            entry_idx += n_entries
        if entry_idx < 0 or entry_idx >= n_entries:
            raise IndexError(entry_idx)
        start = int(starts[entry_idx])
        end = int(starts[entry_idx + 1]) - 1 if entry_idx + 1 < n_entries else len(self._haystack)
        return self._haystack[start:end]

    def entry_sequence(self, entry_idx: int) -> str:
        """Return the decoded protein sequence for 0-based entry ``entry_idx``."""
        return self.entry_sequence_bytes(entry_idx).decode("utf-8")

    def _filter_bucket_candidates(
        self,
        positions: np.ndarray,
        lo: int,
        hi: int,
        needle: bytes,
    ) -> list[int]:
        if hi - lo <= _TAIL_FILTER_MIN_BUCKET:
            return positions[lo:hi].tolist()
        plen = len(needle)
        hay_u8 = self._haystack_view()
        max_start = len(hay_u8) - plen
        if max_start < 0:
            return []
        cand = positions[lo:hi]
        cand = cand[cand <= max_start]
        if len(cand) == 0:
            return []
        idx_type = cand.dtype.type
        cand = cand[hay_u8[cand + idx_type(plen - 1)] == needle[plen - 1]]
        if len(cand) > 8 and plen > 5:
            cand = cand[hay_u8[cand + idx_type(plen - 2)] == needle[plen - 2]]
        if len(cand) > 8 and plen > 6:
            cand = cand[hay_u8[cand + idx_type(plen - 3)] == needle[plen - 3]]
        if len(cand) > 8 and plen > 7:
            cand = cand[hay_u8[cand + idx_type(4)] == needle[4]]
        return cand.tolist()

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
                for idx in self._filter_bucket_candidates(positions, lo, hi, needle):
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

    def __bool__(self) -> bool:
        """Fast truthiness check without materializing all k-mers via ``__len__``."""
        if not self._haystack or self.min_len > self.max_len or self.max_len <= 0:
            return False
        effective_min = max(1, self.min_len)
        starts = self._ensure_entry_starts()
        n_entries = len(starts)
        if n_entries == 0:
            return False
        if n_entries == 1:
            return len(self._haystack) - int(starts[0]) >= effective_min
        ends = np.empty(n_entries, dtype=np.uint64)
        ends[:-1] = starts[1:].astype(np.uint64) - 1
        ends[-1] = len(self._haystack)
        lengths = ends - starts.astype(np.uint64)
        return bool(np.any(lengths >= effective_min))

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
            return haystack.find(needle) != -1
        b0, b1, b2, b3 = needle[0], needle[1], needle[2], needle[3]
        c0 = int(_ASCII_LUT[b0])
        c1 = int(_ASCII_LUT[b1])
        c2 = int(_ASCII_LUT[b2])
        c3 = int(_ASCII_LUT[b3])
        if c0 >= 26 or c1 >= 26 or c2 >= 26 or c3 >= 26:
            return haystack.find(needle) != -1
        offsets, positions = self._ensure_4mer_index()
        bucket = (c0 << 15) | (c1 << 10) | (c2 << 5) | c3
        lo = int(offsets[bucket])
        hi = int(offsets[bucket + 1])
        if lo == hi:
            return False
        for idx in self._filter_bucket_candidates(positions, lo, hi, needle):
            if haystack[idx : idx + plen] == needle:
                return True
        return False

    def __iter__(self) -> Iterator[str]:
        if not self._haystack or self.min_len > self.max_len or self.max_len <= 0:
            return
        seen: set[str] = set()
        effective_min = max(1, self.min_len)
        starts = self._ensure_entry_starts()
        n_entries = len(starts)
        haystack = self._haystack
        total_len = len(haystack)
        for entry_idx in range(n_entries):
            start = int(starts[entry_idx])
            end = int(starts[entry_idx + 1]) - 1 if entry_idx + 1 < n_entries else total_len
            seq = haystack[start:end].decode("utf-8")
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
                and len(self._haystack) == len(other._haystack)
                and memoryview(self._haystack) == memoryview(other._haystack)
            ):
                return True
        return super().__eq__(other)

    def __getstate__(self):
        haystack = (
            self._haystack
            if isinstance(self._haystack, bytes)
            else bytes(self._haystack)
        )
        return (haystack, self.min_len, self.max_len)

    def __setstate__(self, state):
        haystack, min_len, max_len = state
        self._haystack = haystack
        self._haystack_u8 = None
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
        if target.exists() and not force:
            try:
                self.load_mmap_dir(
                    target,
                    expected_min_len=self.min_len,
                    expected_max_len=self.max_len,
                )
                return target
            except (OSError, ValueError):
                pass

        entry_starts = self._ensure_entry_starts()
        has_4mer = len(self._haystack) >= _INDEX_MIN_HAYSTACK_BYTES
        offsets: np.ndarray | None = None
        positions: np.ndarray | None = None
        if has_4mer:
            offsets, positions = self._ensure_4mer_index()

        tmp_dir = Path(tempfile.mkdtemp(prefix=".tmp-kmer-mmap-", dir=str(parent)))
        try:
            hay_path = tmp_dir / "haystack.bin"
            with open(hay_path, "wb") as handle:
                if self._haystack:
                    handle.write(self._haystack)
                handle.flush()
                os.fsync(handle.fileno())

            entry_starts_path = tmp_dir / "entry_starts.npy"
            np.save(entry_starts_path, entry_starts, allow_pickle=False)
            _fsync_file(entry_starts_path)

            manifest: dict[str, object] = {
                "format": MMAP_INDEX_FORMAT,
                "min_len": self.min_len,
                "max_len": self.max_len,
                "haystack_len": len(self._haystack),
                "haystack_sha256": hashlib.sha256(self._haystack).hexdigest(),
                "has_4mer_index": has_4mer,
                "entry_starts_len": int(len(entry_starts)),
                "entry_starts_dtype": str(entry_starts.dtype),
                "entry_starts_file_bytes": entry_starts_path.stat().st_size,
            }
            if has_4mer and offsets is not None and positions is not None:
                offsets_path = tmp_dir / "offsets.npy"
                positions_path = tmp_dir / "positions.npy"
                np.save(offsets_path, offsets, allow_pickle=False)
                np.save(positions_path, positions, allow_pickle=False)
                _fsync_file(offsets_path)
                _fsync_file(positions_path)
                manifest.update({
                    "offsets_len": int(len(offsets)),
                    "offsets_dtype": str(offsets.dtype),
                    "offsets_file_bytes": offsets_path.stat().st_size,
                    "positions_len": int(len(positions)),
                    "positions_dtype": str(positions.dtype),
                    "positions_file_bytes": positions_path.stat().st_size,
                })

            manifest_path = tmp_dir / "manifest.json"
            manifest_bytes = json.dumps(manifest, sort_keys=True, indent=2).encode("utf-8")
            with open(manifest_path, "wb") as handle:
                handle.write(manifest_bytes)
                handle.flush()
                os.fsync(handle.fileno())

            if target.exists():
                if not force:
                    try:
                        self.load_mmap_dir(
                            target,
                            expected_min_len=self.min_len,
                            expected_max_len=self.max_len,
                        )
                        shutil.rmtree(tmp_dir, ignore_errors=True)
                        return target
                    except (OSError, ValueError):
                        pass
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
                    if target.exists():
                        self.load_mmap_dir(
                            target,
                            expected_min_len=self.min_len,
                            expected_max_len=self.max_len,
                        )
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
            actual = _sha256_file(hay_path)
            if actual != manifest.get("haystack_sha256"):
                raise ValueError(f"Corrupt mmap haystack SHA-256 mismatch: {hay_path}")

        starts_path = root / "entry_starts.npy"
        if not starts_path.is_file() or starts_path.stat().st_size != int(
            manifest["entry_starts_file_bytes"]
        ):
            raise ValueError(f"Truncated or missing entry_starts array: {starts_path}")
        entry_starts = np.load(starts_path, mmap_mode="r", allow_pickle=False)
        if entry_starts.ndim != 1 or len(entry_starts) != int(manifest["entry_starts_len"]):
            raise ValueError(f"Corrupt entry_starts shape in {starts_path}")

        offsets: np.ndarray | None = None
        positions: np.ndarray | None = None
        if manifest.get("has_4mer_index"):
            offsets_path = root / "offsets.npy"
            positions_path = root / "positions.npy"
            if not offsets_path.is_file() or offsets_path.stat().st_size != int(
                manifest["offsets_file_bytes"]
            ):
                raise ValueError(f"Truncated or missing offsets array: {offsets_path}")
            if not positions_path.is_file() or positions_path.stat().st_size != int(
                manifest["positions_file_bytes"]
            ):
                raise ValueError(f"Truncated or missing positions array: {positions_path}")
            offsets = np.load(offsets_path, mmap_mode="r", allow_pickle=False)
            positions = np.load(positions_path, mmap_mode="r", allow_pickle=False)
            if (
                offsets.ndim != 1
                or len(offsets) != int(manifest["offsets_len"])
                or len(offsets) != _N_BUCKETS + 1
            ):
                raise ValueError(f"Corrupt offsets array shape in {offsets_path}")
            if positions.ndim != 1 or len(positions) != int(manifest["positions_len"]):
                raise ValueError(f"Corrupt positions array shape in {positions_path}")
            if int(offsets[0]) != 0 or int(offsets[-1]) != len(positions):
                raise ValueError(f"Inconsistent 4-mer offsets bounds in {offsets_path}")

        haystack = _open_readonly_mmap(hay_path)
        return cls(
            haystack,
            min_len,
            max_len,
            offsets=offsets,
            positions=positions,
            entry_starts=entry_starts,
        )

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
