"""Compare canonical cohort loading and uncompressed archive size in fresh processes."""

import hashlib
import json
from pathlib import Path
import resource
import sys
import time

from vaxrank import clonality
from vaxrank.version import __version__


def measure(path, n):
    if not path.exists():
        with path.open("w") as f:
            f.write("antigen_id\tsample_id\tcontig\tcluster_id\tdna_ccf\tci_lower\tci_upper\tdepth\talt_reads\n")
            for i in range(n):
                ccf = (i % 101) / 100
                f.write(f"1:{i+1}:A:T\t001\t1\t{i%23:02d}\t{ccf}\t{max(0, ccf-.08):.2f}\t"
                        f"{min(1, ccf+.08):.2f}\t100\t{round(50*ccf)}\n")
    ranked = [(f"1:{1+i*n//181}:A:T", []) for i in range(181)]
    policy = clonality.ClonalityPolicy(mode="gate")
    start = time.perf_counter()
    if __version__ == "4.11.0":
        full = clonality.detect_and_load_clonality_file(path, policy=policy)
        bundle = clonality.ClonalityBundle(policy, clonality.merge_clonality_records([full], policy))
    else:
        bundle = clonality.load_candidate_clonality([path], ranked, policy=policy)
    loaded = time.perf_counter()
    data = bundle.to_dict()
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    saved = time.perf_counter()
    kept, audit = clonality.apply_clonality_to_ranked(ranked, bundle)
    counts = bundle.summary()
    if "cluster_counts" not in counts:
        from collections import Counter
        counts["cluster_counts"] = dict(Counter(r.genomic.cluster_id for r in bundle.records.values()))
    assert counts["n_antigens"] == n and len(audit["annotated"]) == len(ranked)
    digest = hashlib.sha256(json.dumps([counts, kept, audit], sort_keys=True).encode()).hexdigest()
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)
    assert peak < 2048
    print(__version__, n, len(bundle.records), len(payload.encode()), round(loaded-start, 5),
          round(saved-loaded, 5), round(peak, 2), digest, sep="\t")


if __name__ == "__main__":
    measure(Path("cohort.tsv"), int(sys.argv[1]))
