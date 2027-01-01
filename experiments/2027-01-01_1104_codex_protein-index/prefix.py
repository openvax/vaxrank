"""Measure first prefix construction in a new process on the same ordered records."""
import hashlib
from itertools import islice
from pathlib import Path
import sys
import time

import numpy as np
from topiary.self_kernels import protein_prefix_index

from measure import records

path, count, backend = sys.argv[1:]
buffer = b"\x00".join(islice(records(Path(path)), int(count)))
data = np.frombuffer(buffer, dtype=np.uint8)
start = time.perf_counter()
offsets, positions = protein_prefix_index(data, backend=backend)
duration = time.perf_counter() - start
digest = hashlib.sha256(offsets)
digest.update(positions)
print(count, len(buffer), backend, round(duration, 5), digest.hexdigest(), sep="\t")
