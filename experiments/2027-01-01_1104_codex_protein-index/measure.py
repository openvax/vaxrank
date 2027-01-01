"""Run once in a fresh process. Compare the same source IDs across implementations."""
import gzip
import hashlib
import itertools
import random
import resource
import sys
import tempfile
import time
from pathlib import Path

from vaxrank.compact_kmer_index import CompactKmerIndex
from vaxrank.version import __version__


def records(path):
    with gzip.open(path, "rb") as f:
        seq = []
        for line in f:
            if line.startswith(b">"):
                if seq:
                    yield b"".join(seq)
                seq = []
            else:
                seq.append(line.strip())
        if seq:
            yield b"".join(seq)


def measure(path, limit):
    raw = b"\x00".join(itertools.islice(records(path), limit))
    proteins = raw.split(b"\x00")
    n = len(proteins)
    rng = random.Random(1427)
    queries = []
    for width in [3, 4, 8, 9, 11, 15, 25, 35]:
        for _ in range(2 if width == 3 else 256):
            seq = rng.choice(proteins)
            while len(seq) < width:
                seq = rng.choice(proteins)
            pos = rng.randrange(len(seq) - width + 1)
            hit = seq[pos:pos + width].decode()
            queries.extend([hit, hit[:-1] + "X"])
    expected = None
    if limit:
        expected = [{i for i, seq in enumerate(proteins) if q.encode() in seq} for q in queries]
    del proteins
    with tempfile.TemporaryDirectory() as root:
        target = Path(root) / "mapped"
        start = time.perf_counter()
        index = CompactKmerIndex(raw, 1, 1 << 30)
        index.matching_entry_indices(queries[4])
        index.num_entries()
        built = time.perf_counter()
        index.save_mmap_dir(target)
        saved = time.perf_counter()
        restored = CompactKmerIndex.load_mmap_dir(target)
        opened = time.perf_counter()
        assert all((q in restored) == (q in index) for q in queries)
        start_warm = time.perf_counter()
        result = [restored.matching_entry_indices(q) for q in queries]
        lookup = time.perf_counter() - start_warm
        if expected is not None:
            assert expected == result
        digest = hashlib.sha256(repr([sorted(row) for row in result]).encode()).hexdigest()
        n_bytes = sum(p.stat().st_size for p in target.iterdir())
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        peak_mib = peak / (2**20 if sys.platform == "darwin" else 1024)
        print(__version__, n, len(raw), len(queries), round(built - start, 5),
              round(saved - built, 5), round(opened - saved, 5), round(lookup, 5),
              round(peak_mib, 2), n_bytes, digest, sep="\t", flush=True)
        assert peak_mib < 3072


if __name__ == "__main__":
    measure(Path(sys.argv[1]), int(sys.argv[2]) or None)
