"""Measure one selection run, excluding imports, preparation and hashing."""
import hashlib
import json
from pathlib import Path
import runpy
import sys
import time

from vaxrank.version import __version__

fixture = runpy.run_path(str(Path(__file__).resolve().parents[2] / 'tests/test_perf_1420.py'))
length, step = map(int, sys.argv[1:])
variant, fragment, epitopes = fixture['_make_fragment_and_epitopes'](
    length, range(20, length - 8, step), seed=7)
config = fixture['VaccineConfig'](
    window_selection={}, min_peptide_length=15, max_peptide_length=35,
    preferred_peptide_length=25, max_windows_per_antigen_source=3,
)
inputs = [fragment.amino_acids, [(e.offset, e.sequence, e.per_allele_scores) for e in epitopes]]
start = time.perf_counter()
selected = fixture['vaccine_peptides_from_epitopes'](
    variant=variant, long_protein_fragment=fragment, epitopes=epitopes, vaccine_config=config)
elapsed = time.perf_counter() - start
assert selected
decisions = selected[0].window_selection_audit['alternatives']
evidence = [
    (p.amino_acids, p.combined_score, p.window_selection_audit['source_window'],
     p.window_selection_audit['decision']) for p in selected
]
# Ordering keys for candidates never compared can be absent in 4.10.
rows = [{k: v for k, v in row.items() if k != 'ordering_key'} for row in decisions]


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


print(__version__, length, step, len(epitopes), len(rows), digest(inputs),
      digest([evidence, rows]), round(elapsed, 5), sep='\t')
