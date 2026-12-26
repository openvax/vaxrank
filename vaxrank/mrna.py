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

"""Assemble mRNA vaccine constructs from ranked vaccine peptides.

A construct is laid out as:

    5' UTR ─ [signal peptide]? ─ antigen1 ─ linker ─ ... ─ antigenN
           ─ [linker ─ MITD]? ─ stop ─ 3' UTR

The CDS must begin with an ATG. Canonical signal peptides (HLA-A,
tPA, IgK) all start with methionine, so when a signal peptide is
selected the start codon is the M at its N-terminus. When the user
opts out of a signal peptide and the first antigen does not start
with M, the assembler prepends one to keep the CDS translatable.

Each amino-acid block is back-translated and codon-optimized for the
target species via DnaChisel (see ``codon_optimize``). Packing limits the
complete pre-poly(A) RNA to ``max_length_nt`` and the number of antigen
windows to ``antigens_per_construct``. Additional molecules are emitted up
to ``max_constructs``; a window that cannot fit alone is excluded and reported.
"""

import csv
import json
import logging
import os
from dataclasses import dataclass, field, replace
from typing import Optional

from dnachisel.biotools import reverse_translate

from .assembly_antigens import antigens_for_assembly, pack_antigens, product_gene_names, record_assembly_decisions
from .mrna_library import (
    MITDS,
    SIGNAL_PEPTIDES,
    UTRS_3P,
    UTRS_5P,
)
from .vaccine_library import (
    get_linker,
)
from .construct_sequence import validate_construct_placements
from .native_serialization import to_native_json

logger = logging.getLogger(__name__)


STOP_CODON = "TAA"


# Friendly → DnaChisel canonical mapping for codon-table species. Keys are
# lowercased-stripped aliases; values are the species keys DnaChisel passes
# to python_codon_tables.
_SPECIES_ALIASES = {
    # Human
    "human": "h_sapiens",
    "homo sapiens": "h_sapiens",
    "h. sapiens": "h_sapiens",
    "h.sapiens": "h_sapiens",
    "h_sapiens": "h_sapiens",
    "9606": "h_sapiens",
    # Mouse
    "mouse": "m_musculus",
    "murine": "m_musculus",
    "mus musculus": "m_musculus",
    "m. musculus": "m_musculus",
    "m.musculus": "m_musculus",
    "m_musculus": "m_musculus",
    "10090": "m_musculus",
    # Fly
    "fly": "d_melanogaster",
    "drosophila": "d_melanogaster",
    "drosophila melanogaster": "d_melanogaster",
    "d. melanogaster": "d_melanogaster",
    "d_melanogaster": "d_melanogaster",
    # Yeast
    "yeast": "s_cerevisiae",
    "s. cerevisiae": "s_cerevisiae",
    "saccharomyces cerevisiae": "s_cerevisiae",
    "s_cerevisiae": "s_cerevisiae",
    # Worm
    "worm": "c_elegans",
    "c. elegans": "c_elegans",
    "caenorhabditis elegans": "c_elegans",
    "c_elegans": "c_elegans",
    # E. coli
    "e. coli": "e_coli",
    "e.coli": "e_coli",
    "escherichia coli": "e_coli",
    "e_coli": "e_coli",
    # Chicken
    "chicken": "g_gallus",
    "g. gallus": "g_gallus",
    "gallus gallus": "g_gallus",
    "g_gallus": "g_gallus",
    # B. subtilis
    "b. subtilis": "b_subtilis",
    "bacillus subtilis": "b_subtilis",
    "b_subtilis": "b_subtilis",
}


def normalize_codon_species(name):
    """Map a user-supplied species name to DnaChisel's canonical form.

    Accepts common names (human, mouse), genus-species ("homo sapiens",
    "mus musculus"), abbreviations ("h. sapiens", "m. musculus"), the
    underscore-prefixed DnaChisel form ("h_sapiens"), and a few NCBI
    taxids. Unknown names pass through unchanged (DnaChisel will raise
    if it can't resolve them).
    """
    if not name:
        return name
    key = name.strip().lower()
    return _SPECIES_ALIASES.get(key, name)


def resolve_codon_species(species=None, host_taxon_id=None):
    """Use an explicit expression target or the resolved host's codon table."""
    if species:
        return normalize_codon_species(species)
    if host_taxon_id is None:
        raise ValueError('mRNA codon optimization requires a resolved host species '
                         'or explicit --mrna-codon-species / codon_species')
    from python_codon_tables import available_codon_tables_names
    for name in available_codon_tables_names:
        key, taxon = name.rsplit('_', 1)
        if taxon == str(host_taxon_id):
            return key
    raise ValueError(f'No bundled codon table for host taxon {host_taxon_id}; '
                     'set --mrna-codon-species / codon_species explicitly')


@dataclass
class RNAConstructConfig:
    """User-configurable mRNA construct parameters.

    The default layout is:

    - HLA-B signal peptide + HLA-B MITD (consistent self-pairing)
    - 5 antigens per construct, 25-aa windows
    - (G4S)2 inter-antigen linker
    - HBB 5' UTR + tandem 2× HBB 3' UTR (FI element / "2hBg")
    - Up to two RNA constructs per vaccine

    Antigen-window length and complete RNA length are separate quantities.
    Each RNA encodes its selected antigen windows plus coding elements;
    the configured window size is not a limit on the whole translated product.

    ``max_length_nt`` caps the complete construct before poly(A), including
    UTRs, start/stop codons, signal/trafficking sequences and linkers.
    Individually oversized antigens are excluded without truncating targets.
    """
    signal_peptide: Optional[str] = "HLA_B"
    linker: str = "(G4S)2"
    include_mitd: bool = True
    mitd: str = "HLA_B"
    utr_5p: str = "HBB"
    utr_3p: str = "HBB_FI"  # tandem 2× HBB
    codon_species: Optional[str] = None
    codon_method: str = "use_best_codon"
    cds_optimization: dict | None = None
    # Antigen-design axes — shared semantics with PeptideConstructConfig.
    # ``antigen_content`` ∈ {'mutation_spanning', 'minimal_epitope'};
    # the latter packs top MHC ligands as antigens instead of
    # mutation-centered windows. ``epitopes_per_antigen`` only matters
    # for ``minimal_epitope`` content (legacy 1-per-VP semantics by
    # default; >1 packs multiple top ligands from the same variant).
    antigen_content: str = "mutation_spanning"
    epitopes_per_antigen: int = 1
    min_antigen_length_aa: int = 15
    max_antigen_length_aa: int = 25
    antigens_per_construct: int = 5
    # At most ten antigen windows across two RNA molecules by default.
    max_constructs: int = 2
    candidates_per_slot: int = 1
    antigen_allocation: dict | None = None
    max_length_nt: int = 4000
    avoid_patterns: tuple = ()
    # Per-junction linker optimization (issue #247). On by default.
    # When enabled, the ``linker`` field above is the *fallback* if no
    # candidate outperforms it; otherwise each junction picks its
    # own linker from ``junction_swap_candidates`` to minimize
    # predicted MHC presentation of chimeric k-mers spanning the
    # junction. If the caller doesn't pass an mhc_predictor + alleles
    # to ``assemble_mrna_constructs``, the optimizer is skipped with
    # a warning and the shared linker is used at every junction.
    optimize_linkers: bool = True
    junction_swap_candidates: tuple = ()  # empty → use library default
    junction_kmer_lengths: tuple = (8, 9, 10, 11)
    junction_rank_kind: str = 'auto'
    junction_rank_strong: float = 0.5
    junction_rank_mild: float = 2.0
    junction_optimization: dict | None = None
    # Poly(A) length counts adenosines. Optional segmentation inserts the
    # configured linker between the first segment and the remaining adenosines.
    poly_a_length: int = 120
    poly_a_segmented: bool = False
    poly_a_first_segment: int = 30
    poly_a_segment_linker: str = "GCATATGACT"

    def __post_init__(self):
        if self.cds_optimization is not None:
            from .mrna_cds import MRNACDSOptimizationPolicy
            MRNACDSOptimizationPolicy.resolve(self.cds_optimization)
        if self.junction_optimization is not None:
            from .junction_swap import MRNAJunctionOptimizationPolicy
            MRNAJunctionOptimizationPolicy.resolve(self.junction_optimization)


@dataclass
class RNAConstruct:
    """A single assembled mRNA construct.

    ``sequence`` is the full nt sequence including polyA tail (kept as
    the canonical "the construct" string for back-compat callers).
    The structured per-element manifest is exposed via ``elements``,
    ``antigens``, and the explicit ``cds_nt`` / ``no_polya_nt`` /
    ``full_nt`` views.
    """
    name: str
    antigen_names: list
    sequence: str
    components: dict = field(default_factory=dict)
    cds_aa: str = ""
    cds_nt: str = ""        # protein-coding DNA *including* stop codon
    no_polya_nt: str = ""   # 5' UTR + cds_nt + 3' UTR
    full_nt: str = ""       # no_polya_nt + polyA tail
    poly_a_nt: str = ""
    elements: dict = field(default_factory=dict)
    antigens: list = field(default_factory=list)
    construct_placements: tuple = field(default_factory=tuple)

    @property
    def antigen_sources(self):
        """Separate source mappings for each emitted antigen segment."""
        return {a['name']: a['sources'] for a in self.antigens if a.get('sources')}

    def __post_init__(self):
        self.construct_placements = tuple(self.construct_placements)
        validate_construct_placements(self.construct_placements, self.cds_aa, "mrna")


def resolve_named_mrna_element(table, name, kind):
    """Resolve ``name`` against ``table`` with case + separator
    tolerance. Common biological identifiers (HLA-B, tPA, IgK) are
    written with mixed case and dashes in the literature; the table
    keys use a consistent ``HLA_B`` / ``tPA`` form, but lookups
    accept any sensible spelling."""
    if name in table:
        return table[name]
    needle = str(name).replace('-', '').replace('_', '').lower()
    for k, v in table.items():
        normalized_key = str(k).replace('-', '').replace('_', '').lower()
        if normalized_key == needle:
            return v
    raise ValueError(
        "Unknown %s '%s'. Available: %s" % (
            kind, name, ', '.join(sorted(table))))


def codon_optimize(amino_acids, species=None, method="use_best_codon",
                   avoid_patterns=(), frozen_segments=(),
                   cds_optimization=None, stop_codon=""):
    """Back-translate and codon-optimize an amino-acid sequence to DNA.

    Parameters
    ----------
    amino_acids : str
    species : str
        DnaChisel species key (e.g. 'h_sapiens'); see python_codon_tables.
    method : str
        DnaChisel CodonOptimize method ('use_best_codon', 'match_codon_usage',
        or 'harmonize_rca').
    avoid_patterns : iterable of str
        Patterns / restriction sites to avoid (passed to DnaChisel
        AvoidPattern constraints).
    frozen_segments : iterable of (start_aa, end_aa, blessed_dna)
        Amino-acid positions [start_aa, end_aa) whose DNA should match
        ``blessed_dna`` exactly and not be touched by codon optimization.
        Used to preserve published codon usage for 2A self-cleaving
        peptides (see vaccine_library.LINKER_P2A et al.).
    cds_optimization : dict or MRNACDSOptimizationPolicy or None
        Optional synthesis-safe CDS policy (GC window, homopolymer cap,
        T7 terminator / restriction-site avoidance, uridine depletion, or
        LinearDesign backend).
    stop_codon : str, optional
        Trailing stop codon (e.g. ``"TAA"``) included as a locked suffix
        during constraint resolution so terminal CDS + stop boundaries cannot
        violate homopolymer, T7 terminator, or restriction-site rules.

    Returns
    -------
    str
        Optimized DNA sequence (same protein when translated).
    """
    if not amino_acids:
        return ""
    species = resolve_codon_species(species)
    from .mrna_cds import optimize_cds_dna
    return optimize_cds_dna(
        amino_acids,
        species=species,
        method=method,
        avoid_patterns=tuple(avoid_patterns),
        frozen_segments=tuple(frozen_segments),
        policy=cds_optimization,
        reverse_translate_fn=reverse_translate,
        stop_codon=stop_codon,
    )


def summarize_mrna_ranking_decisions(
        ranked_variants_with_vaccine_peptides, options):
    """Produce a "which antigens land in the mRNA vaccine?" summary
    derived from the ranked-variants list and the
    :class:`RNAConstructConfig` caps. Used by report writers (#270)
    to surface the mRNA ranking-decision section of the ASCII / HTML
    / PDF report next to the existing per-variant tables.

    The mRNA assembler iterates the ranked variants in score order
    and packs antigens into constructs until
    ``antigens_per_construct × max_constructs`` is reached — so the
    first ``cap`` variants in ``ranked_variants_with_vaccine_peptides``
    are the ones that land in the vaccine, and the rest fall past the
    cap. (Edge case: a single antigen too long to fit is still
    emitted, which can shift the cut by one — the writer logs the
    edge-case warning separately.)

    Parameters
    ----------
    ranked_variants_with_vaccine_peptides : list[tuple]
        ``[(source, [VaccinePeptide])]`` — vaxrank's canonical
        ranked-output shape.
    options : RNAConstructConfig
        Construct-assembly knobs; the cap comes from
        ``options.antigens_per_construct * options.max_constructs``.

    Returns
    -------
    dict
        Shape:

        ``{
            'antigens_per_construct': int,
            'max_constructs': int,
            'cap': int,        # antigens_per_construct × max_constructs
            'total_ranked': int,
            'selected': [{'rank': 1, 'description': 'GENE_X_...',
                          'gene_name': 'GENE',
                          'combined_score': float, ...}, ...],
            'dropped': [...],   # past-cap, same shape
          }``

        ``selected`` and ``dropped`` are sorted by rank (ascending
        index in the ranked list).
    """
    cap = options.antigens_per_construct * options.max_constructs
    from .coverage import summarize_construction_decisions
    construction_summary = summarize_construction_decisions(
        ranked_variants_with_vaccine_peptides,
        cap=cap,
        target_alleles=[],
    )

    return {
        'antigens_per_construct': options.antigens_per_construct,
        'max_constructs': options.max_constructs,
        'cap': cap,
        'total_ranked': len(ranked_variants_with_vaccine_peptides),
        'selected': [
            {
                key: row[key]
                for key in ("rank", "gene_name", "description", "combined_score")
            }
            for row in construction_summary['selected']
        ],
        'dropped': [
            {
                key: row[key]
                for key in ("rank", "gene_name", "description", "combined_score")
            }
            for row in construction_summary['dropped']
        ],
    }


def build_protein_with_segments(antigen_aas, antigen_names, signal_peptide_aa,
                                signal_peptide_name, linker, mitd_aa,
                                mitd_name, per_junction_linkers=None,
                                pre_mitd_linker=None):
    """Concatenate signal peptide + antigens + linker/MITD into one protein.

    Returns ``(protein_str, frozen_segments, aa_segments)`` where:
      - ``frozen_segments`` is a list of ``(start_aa, end_aa, blessed_dna)``
        for linkers that should be codon-frozen during mRNA optimization
        (``Linker.freeze_in_mrna`` and ``Linker.dna`` set).
      - ``aa_segments`` is a list of ``dict``s, one per CDS element, with
        keys ``kind`` ('signal_peptide' / 'antigen' / 'linker' / 'mitd' /
        'start_codon'), ``name``, ``start_aa``, ``end_aa``, ``aa``. The
        caller slices the back-translated DNA at ``[start*3:end*3]`` to
        recover per-element nt.

    Ensures the result begins with M so the back-translated CDS has a
    start codon. When a signal peptide is supplied, its N-terminal M
    serves as the start; otherwise an M is prepended in front of the
    first antigen if it doesn't already start with one.

    When ``per_junction_linkers`` is provided (length must equal
    ``len(antigen_aas) - 1``), each inter-antigen junction uses its
    own Linker instead of the shared ``linker``. ``pre_mitd_linker``
    similarly overrides the shared linker for the last-antigen ↔ MITD
    junction. Both come from the per-junction linker optimizer (#247).
    """
    if per_junction_linkers is not None and antigen_aas:
        expected = max(0, len(antigen_aas) - 1)
        if len(per_junction_linkers) != expected:
            raise ValueError(
                "per_junction_linkers length %d != antigens-1 (%d)" % (
                    len(per_junction_linkers), expected))
    if antigen_names is None:
        antigen_names = ["antigen_%d" % i for i in range(len(antigen_aas))]

    parts = []
    frozen = []
    segments = []
    aa_offset = 0

    def _emit(kind, name, aa, junction_index=None):
        nonlocal aa_offset
        seg = {
            'kind': kind,
            'name': name,
            'aa': aa,
            'start_aa': aa_offset,
            'end_aa': aa_offset + len(aa),
        }
        if junction_index is not None:
            seg['junction_index'] = junction_index
        segments.append(seg)
        parts.append(aa)
        aa_offset += len(aa)

    if signal_peptide_aa:
        _emit('signal_peptide', signal_peptide_name, signal_peptide_aa)
    if not signal_peptide_aa and antigen_aas and not antigen_aas[0].startswith("M"):
        _emit('start_codon', 'start_codon', "M")
    for i, aa in enumerate(antigen_aas):
        if i > 0:
            if per_junction_linkers is not None:
                this_linker = per_junction_linkers[i - 1]
            else:
                this_linker = linker
            this_aa = this_linker.amino_acids
            if this_linker.freeze_in_mrna and this_linker.dna:
                frozen.append(
                    (aa_offset, aa_offset + len(this_aa), this_linker.dna))
            _emit('linker', this_linker.name, this_aa, junction_index=i - 1)
        _emit('antigen', antigen_names[i], aa)
    if mitd_aa:
        # Pre-MITD linker: use override if supplied (per-junction
        # optimizer path), else fall back to the shared `linker`.
        mitd_link = pre_mitd_linker if pre_mitd_linker is not None else linker
        linker_aa = mitd_link.amino_acids
        if mitd_link.freeze_in_mrna and mitd_link.dna:
            frozen.append(
                (aa_offset, aa_offset + len(linker_aa), mitd_link.dna))
        # Tag the pre-MITD linker with junction_index = "mitd" sentinel so
        # the manifest can distinguish it from inter-antigen junctions.
        _emit('linker', mitd_link.name, linker_aa, junction_index='mitd')
        _emit('mitd', mitd_name, mitd_aa)
    return "".join(parts), frozen, segments


def build_poly_a(options):
    """Build the polyA tail nt string from RNAConstructConfig.

    Non-segmented: ``A`` * poly_a_length (matches Sahin 2017 BNT122).
    Segmented: ``A`` * first_segment + segment_linker + ``A`` * rest,
    where rest = max(0, poly_a_length - poly_a_first_segment). The
    segment linker's bases are NOT counted toward poly_a_length —
    the configured length is the total adenosine count, mirroring
    Xia 2021's description of BNT162b2 (A30 + GCAUAUGACU + A70 =
    100 A's split by 10-nt linker). When ``poly_a_length == 0``,
    returns ``""`` (never emits an orphan segment linker). Any RNA ``U``
    characters in the linker are normalized to DNA ``T``.
    """
    if options.poly_a_length < 0:
        raise ValueError(
            "poly_a_length must be >= 0 (got %d)" % options.poly_a_length)
    if options.poly_a_length == 0:
        return ""
    if not options.poly_a_segmented:
        return "A" * options.poly_a_length
    first = max(0, min(options.poly_a_first_segment, options.poly_a_length))
    rest = options.poly_a_length - first
    linker_dna = str(options.poly_a_segment_linker or "").upper().replace("U", "T")
    return "A" * first + linker_dna + "A" * rest


def packing_linker_amino_acids(options, linker):
    """Linker AA string the packer should bill against, sized to the
    longest possible per-junction substitution.

    When ``optimize_linkers`` is on, the per-junction optimizer can
    swap in any candidate from ``junction_swap_candidates`` (or the
    library default ``JUNCTION_SWAP_CANDIDATES`` when the option tuple
    is empty). Use the longest of {shared linker, candidates} so the
    bin-packer is conservative against later substitution.
    """
    shared = linker.amino_acids
    if not options.optimize_linkers:
        return shared
    from .junction_swap import JUNCTION_SWAP_CANDIDATES
    cand_names = (
        tuple(options.junction_swap_candidates) or JUNCTION_SWAP_CANDIDATES
    )
    longest = shared
    for n in cand_names:
        cand = get_linker(n).amino_acids
        if len(cand) > len(longest):
            longest = cand
    return longest


def assemble_mrna_constructs(ranked_vaccine_peptides, options=None,
                             mhc_predictor=None, mhc_alleles=None,
                             reference_proteome=None, *,
                             target_alleles=None, source_evidence=None, selection_audit=None,
                             host_taxon_id=None, cleavage_scorer=None):
    """Assemble mRNA constructs from ranked vaccine peptides.

    Parameters
    ----------
    ranked_vaccine_peptides : list[(source, list[VaccinePeptide])]
    options : RNAConstructConfig or None
    mhc_predictor : optional, mhctools.BasePredictor
        Required when ``options.optimize_linkers`` is True.
        Used by the per-junction linker optimizer to score chimeric k-mers.
    mhc_alleles : optional, list[str]
        Patient HLA allele names. Required when
        ``optimize_linkers`` is True.
    reference_proteome : optional
        Container that answers ``kmer in reference_proteome``. Junction
        k-mers found in the reference proteome are filtered out before
        scoring (already-tolerated, not new presentation).
    target_alleles : optional, list[str]
        Patient MHC alleles for coverage-aware antigen selection.
        When non-empty, the selector reorders the ranked list to
        maximize coverage before bin-packing into constructs — see
        :func:`vaxrank.coverage.select_antigens_for_coverage`. When
        empty / None, today's pure-score order is preserved.
        Typically the same list as ``mhc_alleles`` (the linker
        optimizer's input); kept separate so the two can diverge if
        a future caller wants to optimize against a population
        cohort while ranking against the patient.
    source_evidence : optional, dict
        Retained source evidence keyed by producer evidence ID, as in
        ``EpitopeDataset.selection['source_evidence']``. Supplies recorded
        source-event identities for product provenance; never changes scores.
    selection_audit : optional, dict
        Filled with exact-sequence deduplication and packing outcomes, including
        eligible antigens excluded by the construct capacity limit.
    host_taxon_id : optional, int
        Host for automatic codon usage. Variant reference metadata is also
        consulted; antigen source species and MHC alleles are independent.

    Returns
    -------
    list[RNAConstruct]
    """
    options = options or RNAConstructConfig()
    ranked_vaccine_peptides = list(ranked_vaccine_peptides)
    selection_audit = selection_audit if selection_audit is not None else {}
    from .assembly_antigens import rank_assembly_windows
    ranked_vaccine_peptides = rank_assembly_windows(ranked_vaccine_peptides)
    if target_alleles:
        from .coverage import select_antigens_for_coverage
        cap = options.antigens_per_construct * options.max_constructs
        head = select_antigens_for_coverage(
            ranked_vaccine_peptides, target_alleles, cap)
        head_keys = {id(item) for item in head}
        tail = [item for item in ranked_vaccine_peptides
                if id(item) not in head_keys]
        ranked_vaccine_peptides = head + tail
    signal_peptide_aa = (
        resolve_named_mrna_element(
            SIGNAL_PEPTIDES, options.signal_peptide, 'signal peptide')
        if options.signal_peptide else ""
    )
    # Natural secretory signal peptides start with the initial M (it's the
    # start codon's product). All bundled SIGNAL_PEPTIDES satisfy this; guard
    # against future additions that don't, since otherwise the CDS would lack
    # an ATG and the ribosome wouldn't initiate.
    if signal_peptide_aa and not signal_peptide_aa.startswith("M"):
        raise ValueError(
            "Signal peptide '%s' does not start with M; the resulting CDS "
            "would have no start codon." % options.signal_peptide)
    linker = get_linker(options.linker)
    mitd_aa = (
        resolve_named_mrna_element(MITDS, options.mitd, 'MITD')
        if options.include_mitd else "")
    utr_5p_dna = resolve_named_mrna_element(
        UTRS_5P, options.utr_5p, "5' UTR").upper().replace("U", "T")
    utr_3p_dna = resolve_named_mrna_element(
        UTRS_3P, options.utr_3p, "3' UTR").upper().replace("U", "T")

    from .junction_swap import MRNAJunctionOptimizationPolicy
    junction_opt_policy = MRNAJunctionOptimizationPolicy.resolve(
        options.junction_optimization)

    selected_antigens = antigens_for_assembly(
        ranked_vaccine_peptides, options, 'mrna', source_evidence=source_evidence)
    packing_linker = packing_linker_amino_acids(options, linker)
    def assembled_length(group):
        if signal_peptide_aa:
            start_aa = 0
        elif junction_opt_policy.optimize_order:
            # Conservative +1 AA (+3 nt) reservation when antigen reordering
            # could place a non-Met-initiated antigen first.
            start_aa = int(not all(a.amino_acids.startswith('M') for a in group))
        else:
            start_aa = int(not group[0].amino_acids.startswith('M'))
        protein_length = (len(signal_peptide_aa) + start_aa + sum(len(a.amino_acids) for a in group)
                          + max(0, len(group) - 1) * len(packing_linker)
                          + (len(packing_linker) + len(mitd_aa) if mitd_aa else 0))
        return len(utr_5p_dna) + protein_length * 3 + len(STOP_CODON) + len(utr_3p_dna)
    packed, exclusions = pack_antigens(
        selected_antigens, options, assembled_length, options.max_length_nt, 'nt', selection_audit)
    source_mappings = {a.name: a.sources for a in selected_antigens}
    gene_names = {a.name: a.gene_names for a in selected_antigens}
    protein_groups = {a.name: a.source_protein_groups for a in selected_antigens}
    if not packed:
        record_assembly_decisions(selection_audit, selected_antigens, [], target_alleles, exclusions)
        return []

    from .input_scope import InputScope, resolve_host_scope
    host = InputScope(host_taxon_id=host_taxon_id)
    for source, _ in ranked_vaccine_peptides:
        host = resolve_host_scope(host, getattr(source, 'genome', None), location='mRNA assembly')
    options = replace(options, codon_species=resolve_codon_species(
        options.codon_species, host.host_taxon_id))

    if (junction_opt_policy.optimize_order or junction_opt_policy.cleavage_scoring != 'none') and (
        not options.optimize_linkers or mhc_predictor is None or not mhc_alleles
    ):
        logger.warning(
            "Joint mRNA junction optimization / cleavage scoring was requested "
            "(optimize_order=%s, cleavage_scoring=%s), but optimize_linkers=%s "
            "or no junction MHC predictor/alleles are available; falling back "
            "to fixed input antigen order and shared linker.",
            junction_opt_policy.optimize_order,
            junction_opt_policy.cleavage_scoring,
            options.optimize_linkers,
        )

    constructs = []
    for i, antigen_group in enumerate(packed):
        names = [a.name for a in antigen_group]
        antigen_aas = [a.amino_acids for a in antigen_group]

        per_junction_linkers = None
        pre_mitd_linker = None  # overrides shared linker for the MITD junction
        junction_swap_meta = {
            'enabled': False,
            'note': 'no junctions' if options.optimize_linkers else 'junction prediction disabled',
            'prediction': None,
        }
        n_junctions = max(0, len(antigen_aas) - 1)
        has_any_boundary = (
            n_junctions > 0
            or bool(mitd_aa)
            or (junction_opt_policy.optimize_order
                and bool(signal_peptide_aa)
                and junction_opt_policy.include_signal_peptide_boundary)
        )
        if options.optimize_linkers and has_any_boundary:
            if mhc_predictor is None or not mhc_alleles:
                logger.warning(
                    "optimize_linkers=True but no mhc_predictor / "
                    "mhc_alleles supplied; falling back to the shared "
                    "linker at every junction. Pass mhc_predictor + "
                    "mhc_alleles to assemble_mrna_constructs (or run "
                    "via the CLI which auto-wires them) to enable the "
                    "optimizer.")
                junction_swap_meta = {
                    'enabled': False,
                    'note': "no predictor / alleles available",
                    'prediction': None,
                }
            else:
                from .junction_swap import (
                    JUNCTION_SWAP_CANDIDATES,
                    optimize_antigen_order_and_linkers,
                    optimize_linkers,
                )
                cand_names = (
                    tuple(options.junction_swap_candidates)
                    or JUNCTION_SWAP_CANDIDATES
                )
                if junction_opt_policy.optimize_order:
                    original_names = list(names)
                    swap = optimize_antigen_order_and_linkers(
                        antigen_aas=antigen_aas,
                        alleles=mhc_alleles,
                        predictor=mhc_predictor,
                        candidate_names=cand_names,
                        k_lengths=tuple(options.junction_kmer_lengths),
                        reference_proteome=reference_proteome,
                        rank_strong=options.junction_rank_strong,
                        rank_mild=options.junction_rank_mild,
                        rank_kind=options.junction_rank_kind,
                        signal_peptide_aa=signal_peptide_aa or None,
                        mitd_aa=mitd_aa or None,
                        default_linker_name=options.linker,
                        policy=junction_opt_policy,
                        cleavage_scorer=cleavage_scorer,
                    )
                    from .junction_swap import IMPROVEMENT_TOLERANCE

                    default_strong = swap.default_strong_burden
                    default_mild = swap.default_burden
                    default_name = linker.name
                    use_mitd_boundary = bool(
                        mitd_aa and junction_opt_policy.include_mitd_boundary)
                    n_total_junctions = n_junctions + (1 if use_mitd_boundary else 0)
                    improved = (
                        swap.default_total_cost is not None
                        and swap.total_cost is not None
                        and swap.total_cost < swap.default_total_cost - IMPROVEMENT_TOLERANCE
                    ) if (swap.default_total_cost is not None and swap.total_cost is not None) else (
                        (swap.strong_burden, swap.burden) < (default_strong, default_mild)
                    )
                    if improved:
                        names = [names[idx] for idx in swap.antigen_order]
                        antigen_aas = [antigen_aas[idx] for idx in swap.antigen_order]
                        chosen_list = swap.chosen_linker_per_junction
                        if use_mitd_boundary and len(chosen_list) == n_junctions + 1:
                            per_junction_linkers = chosen_list[:n_junctions]
                            pre_mitd_linker = chosen_list[-1]
                        else:
                            per_junction_linkers = chosen_list
                        junction_swap_meta = {
                            'enabled': True,
                            'solver': swap.solver,
                            'reordered': swap.reordered,
                            'original_antigen_order': original_names,
                            'optimized_antigen_order': list(names),
                            'chosen': swap.linker_names(),
                            'burden_strong': swap.strong_burden,
                            'burden_mild': swap.burden,
                            'fixed_order_burden_strong': swap.fixed_order_strong_burden,
                            'fixed_order_burden_mild': swap.fixed_order_burden,
                            'default_burden_strong': default_strong,
                            'default_burden_mild': default_mild,
                            'signal_peptide_burden_strong': swap.signal_peptide_strong_burden,
                            'signal_peptide_burden_mild': swap.signal_peptide_burden,
                            'cleavage_status': swap.cleavage_status,
                            'cleavage_penalty': swap.cleavage_penalty,
                            'default_cleavage_penalty': swap.default_cleavage_penalty,
                            'total_cost': swap.total_cost,
                            'default_total_cost': swap.default_total_cost,
                            'junction_optimization': junction_opt_policy.to_dict(),
                        }
                        logger.info(
                            "Construct %d: joint order+linker optimizer (%s) "
                            "reduced strong burden %d -> %d, mild burden %d -> %d "
                            "(reordered=%s)",
                            i + 1, swap.solver, default_strong, swap.strong_burden,
                            default_mild, swap.burden, swap.reordered)
                    else:
                        junction_swap_meta = {
                            'enabled': True,
                            'solver': swap.solver,
                            'reordered': False,
                            'original_antigen_order': original_names,
                            'optimized_antigen_order': original_names,
                            'chosen': [default_name] * n_total_junctions,
                            'burden_strong': default_strong,
                            'burden_mild': default_mild,
                            'fixed_order_burden_strong': swap.fixed_order_strong_burden,
                            'fixed_order_burden_mild': swap.fixed_order_burden,
                            'default_burden_strong': default_strong,
                            'default_burden_mild': default_mild,
                            'signal_peptide_burden_strong': swap.default_signal_peptide_strong_burden,
                            'signal_peptide_burden_mild': swap.default_signal_peptide_burden,
                            'cleavage_status': swap.cleavage_status,
                            'cleavage_penalty': swap.default_cleavage_penalty,
                            'default_cleavage_penalty': swap.default_cleavage_penalty,
                            'total_cost': swap.default_total_cost,
                            'default_total_cost': swap.default_total_cost,
                            'junction_optimization': junction_opt_policy.to_dict(),
                            'note': "default linker and original order beat or tied all alternatives",
                        }
                    pred_meta = dict(swap.prediction_metadata)
                    if not improved and swap.reordered:
                        # Do not attach reordered junction_decisions/requests to an
                        # unreordered construct (#1280).
                        pred_meta['discarded_reordered_candidate'] = True
                        pred_meta['junction_decisions'] = []
                        pred_meta['requests'] = []
                    else:
                        pred_meta['junction_decisions'] = [
                            dict(d) for d in swap.prediction_metadata.get('junction_decisions', ())
                        ]
                        for decision in pred_meta['junction_decisions']:
                            index = decision['junction_index']
                            if isinstance(index, int) and index < len(junction_swap_meta['chosen']):
                                decision['emitted_linker'] = junction_swap_meta['chosen'][index]
                            if use_mitd_boundary and index == n_junctions:
                                decision['junction_index'] = 'mitd'
                    junction_swap_meta['prediction'] = pred_meta
                else:
                    from .junction_swap import IMPROVEMENT_TOLERANCE

                    use_fixed_policy = bool(
                        options.junction_optimization is not None
                        or cleavage_scorer is not None
                    )
                    use_mitd_boundary = bool(
                        mitd_aa and junction_opt_policy.include_mitd_boundary
                    )
                    swap = optimize_linkers(
                        antigen_aas=antigen_aas,
                        alleles=mhc_alleles,
                        predictor=mhc_predictor,
                        candidate_names=cand_names,
                        k_lengths=tuple(options.junction_kmer_lengths),
                        reference_proteome=reference_proteome,
                        rank_strong=options.junction_rank_strong,
                        rank_mild=options.junction_rank_mild,
                        rank_kind=options.junction_rank_kind,
                        signal_peptide_aa=(
                            (signal_peptide_aa or None) if use_fixed_policy else None
                        ),
                        mitd_aa=(mitd_aa if use_mitd_boundary else None),
                        default_linker_name=options.linker,
                        policy=(junction_opt_policy if use_fixed_policy else None),
                        cleavage_scorer=cleavage_scorer,
                    )
                    default_strong = swap.default_strong_burden
                    default_mild = swap.default_burden
                    default_name = linker.name
                    n_total_junctions = n_junctions + (1 if use_mitd_boundary else 0)
                    improved = (
                        swap.default_total_cost is not None
                        and swap.total_cost is not None
                        and swap.total_cost < swap.default_total_cost - IMPROVEMENT_TOLERANCE
                    ) if (swap.default_total_cost is not None and swap.total_cost is not None) else (
                        (swap.strong_burden, swap.burden) < (default_strong, default_mild)
                    )
                    if improved:
                        chosen_list = swap.chosen_linker_per_junction
                        if use_mitd_boundary and len(chosen_list) == n_junctions + 1:
                            per_junction_linkers = chosen_list[:n_junctions]
                            pre_mitd_linker = chosen_list[-1]
                        else:
                            per_junction_linkers = chosen_list
                        junction_swap_meta = {
                            'enabled': True,
                            'chosen': swap.linker_names(),
                            'burden_strong': swap.strong_burden,
                            'burden_mild': swap.burden,
                            'default_burden_strong': default_strong,
                            'default_burden_mild': default_mild,
                            'cleavage_status': swap.cleavage_status,
                            'cleavage_penalty': swap.cleavage_penalty,
                            'default_cleavage_penalty': swap.default_cleavage_penalty,
                            'total_cost': swap.total_cost,
                            'default_total_cost': swap.default_total_cost,
                            'junction_optimization': junction_opt_policy.to_dict(),
                        }
                        logger.info(
                            "Construct %d: per-junction linker optimizer "
                            "reduced strong burden %d → %d, mild burden %d → %d",
                            i + 1, default_strong, swap.strong_burden,
                            default_mild, swap.burden)
                    else:
                        junction_swap_meta = {
                            'enabled': True,
                            'chosen': [default_name] * n_total_junctions,
                            'burden_strong': default_strong,
                            'burden_mild': default_mild,
                            'cleavage_status': swap.cleavage_status,
                            'cleavage_penalty': swap.default_cleavage_penalty,
                            'default_cleavage_penalty': swap.default_cleavage_penalty,
                            'total_cost': swap.default_total_cost,
                            'default_total_cost': swap.default_total_cost,
                            'junction_optimization': junction_opt_policy.to_dict(),
                            'note': "default linker beat or tied all candidates",
                        }
                    pred_meta = dict(swap.prediction_metadata)
                    pred_meta['junction_decisions'] = [
                        dict(d) for d in swap.prediction_metadata.get('junction_decisions', ())
                    ]
                    for decision in pred_meta['junction_decisions']:
                        index = decision['junction_index']
                        if isinstance(index, int) and index < len(junction_swap_meta['chosen']):
                            decision['emitted_linker'] = junction_swap_meta['chosen'][index]
                        if use_mitd_boundary and index == n_junctions:
                            decision['junction_index'] = 'mitd'
                    junction_swap_meta['prediction'] = pred_meta

        protein, frozen_segments, aa_segments = build_protein_with_segments(
            antigen_aas, names, signal_peptide_aa, options.signal_peptide,
            linker, mitd_aa,
            options.mitd if options.include_mitd else None,
            per_junction_linkers=per_junction_linkers,
            pre_mitd_linker=pre_mitd_linker)
        from .mrna_cds import MRNACDSOptimizationPolicy, compute_mrna_sequence_qc
        cds_policy = MRNACDSOptimizationPolicy.resolve(options.cds_optimization)
        coding_dna = codon_optimize(
            protein,
            species=options.codon_species,
            method=options.codon_method,
            avoid_patterns=options.avoid_patterns,
            frozen_segments=frozen_segments,
            cds_optimization=options.cds_optimization,
            stop_codon=(
                STOP_CODON
                if (cds_policy.has_active_constraints() or options.avoid_patterns)
                else ""
            ),
        )
        # Three sequence views: cds_nt = back-translated protein + STOP;
        # no_polya_nt = 5' UTR + cds_nt + 3' UTR; full_nt = no_polya_nt
        # + polyA tail. ``sequence`` keeps full_nt for back-compat with
        # callers that read it as the canonical "the construct" string.
        cds_nt = coding_dna + STOP_CODON
        sequence_qc = compute_mrna_sequence_qc(
            cds_nt,
            species=options.codon_species,
            policy=cds_policy,
        )
        no_polya_nt = utr_5p_dna + cds_nt + utr_3p_dna
        poly_a_nt = build_poly_a(options)
        full_nt = no_polya_nt + poly_a_nt

        # Per-element manifest with both AA and nt forms. Antigens are
        # listed separately (one entry per packed antigen). Linkers per
        # junction are also listed separately so the manifest preserves
        # per-junction-swap information.
        antigens_meta = []
        linker_segments = []
        for seg in aa_segments:
            nt_slice = coding_dna[seg['start_aa'] * 3:seg['end_aa'] * 3]
            seg_record = {
                'name': seg['name'],
                'aa': seg['aa'],
                'nt': nt_slice,
                'length_aa': len(seg['aa']),
                'length_nt': len(nt_slice),
                'start_aa': seg['start_aa'],
                'end_aa': seg['end_aa'],
            }
            if seg['kind'] == 'antigen':
                seg_record['sources'] = source_mappings[seg['name']]
                seg_record['gene_names'] = gene_names[seg['name']]
                seg_record['source_protein_groups'] = protein_groups[seg['name']]
                antigens_meta.append(seg_record)
            elif seg['kind'] == 'linker':
                ls = dict(seg_record)
                ls['junction_index'] = seg.get('junction_index')
                linker_segments.append(ls)

        # Helper: build the per-element record for a given segment kind.
        def _seg_record(kind, declared_name):
            seg = next((s for s in aa_segments if s['kind'] == kind), None)
            if seg is None:
                return None
            nt = coding_dna[seg['start_aa'] * 3:seg['end_aa'] * 3]
            return {
                'name': declared_name,
                'aa': seg['aa'],
                'nt': nt,
                'length_aa': len(seg['aa']),
                'length_nt': len(nt),
            }

        elements = {}
        elements['utr_5p'] = {
            'name': options.utr_5p, 'nt': utr_5p_dna,
            'length_nt': len(utr_5p_dna),
        }
        elements['signal_peptide'] = (
            _seg_record('signal_peptide', options.signal_peptide)
            if signal_peptide_aa else None
        )
        elements['start_codon'] = _seg_record('start_codon', 'start_codon')
        elements['linkers_per_junction'] = linker_segments
        elements['mitd'] = (
            _seg_record('mitd', options.mitd) if mitd_aa else None
        )
        elements['stop_codon'] = STOP_CODON
        elements['utr_3p'] = {
            'name': options.utr_3p, 'nt': utr_3p_dna,
            'length_nt': len(utr_3p_dna),
        }
        elements['poly_a'] = {
            'length_nt': len(poly_a_nt),
            'adenosine_count': options.poly_a_length,
            'segmented': options.poly_a_segmented,
            'segment_linker': (
                str(options.poly_a_segment_linker or "").upper().replace("U", "T")
                if options.poly_a_segmented and options.poly_a_length > 0 else None),
            'first_segment_nt': (
                max(0, min(options.poly_a_first_segment, options.poly_a_length))
                if options.poly_a_segmented and options.poly_a_length > 0 else None),
            'nt': poly_a_nt,
        }
        elements['codon_species'] = options.codon_species
        elements['codon_method'] = options.codon_method
        elements['sequence_qc'] = sequence_qc
        if cds_policy.has_active_constraints() or cds_policy.compute_mfe:
            elements['cds_optimization'] = cds_policy.to_dict()
        elements['junction_swap'] = junction_swap_meta

        # Back-compat ``components`` dict: same fields the 2.12.x
        # manifest carried, so existing readers don't break. The
        # richer per-element view lives on RNAConstruct.elements.
        components = {
            'utr_5p': options.utr_5p,
            'signal_peptide': options.signal_peptide,
            'linker': options.linker,
            'mitd': options.mitd if options.include_mitd else None,
            'utr_3p': options.utr_3p,
            'codon_species': options.codon_species,
            'codon_method': options.codon_method,
            'protein': protein,
            'sequence_qc': sequence_qc,
        }
        if cds_policy.has_active_constraints() or cds_policy.compute_mfe:
            components['cds_optimization'] = cds_policy.to_dict()
        components['junction_swap'] = junction_swap_meta

        constructs.append(RNAConstruct(
            # Modality-stamped namespace (was bare ``seq_NNN``):
            # users mix peptide + mRNA outputs in the same downstream
            # pipeline and a bare ``seq_001`` collides with peptide
            # construct names. Mirrors the peptide writer's
            # ``peptide_NNN`` scheme.
            name="mrna_%03d" % (i + 1),
            antigen_names=names,
            sequence=full_nt,
            components=components,
            cds_aa=protein,
            cds_nt=cds_nt,
            no_polya_nt=no_polya_nt,
            full_nt=full_nt,
            poly_a_nt=poly_a_nt,
            elements=elements,
            antigens=antigens_meta,
        ))
    record_assembly_decisions(selection_audit, selected_antigens, constructs, target_alleles, exclusions)
    return constructs


def _wrap_fasta(seq, line_width=80):
    return "\n".join(seq[i:i + line_width] for i in range(0, len(seq), line_width))


_FASTA_LIKE_SUFFIXES = (".fasta", ".fa", ".fna", ".ffn", ".fas")


def _validate_output_dir(output_dir):
    """Reject paths that look like the pre-2.14 single-FASTA target.

    The old API took a FASTA file path here; the new API takes a
    directory. Silently creating ``out.fasta/`` when the user meant a
    file is a sharp footgun, so block it loudly.
    """
    output_dir = os.fspath(output_dir)
    if os.path.isfile(output_dir):
        raise ValueError(
            "--output-dir for --vaccine-type=mrna is a *directory* (writes cds.fasta / "
            "no_polyA.fasta / full.fasta into it); got an existing file "
            "%r. Pass a directory path instead." % output_dir)
    if any(output_dir.lower().endswith(s) for s in _FASTA_LIKE_SUFFIXES):
        raise ValueError(
            "--output-dir for --vaccine-type=mrna is a *directory* (writes cds.fasta / "
            "no_polyA.fasta / full.fasta into it); got %r which looks "
            "like a FASTA file path. Pass a directory path instead "
            "(e.g. drop the .fasta suffix)." % output_dir)


def translate_complete_cds(cds_nt: str) -> str:
    """Strictly validate and translate a complete standard-table CDS via Biotite (#691).

    Biotite's ``NucleotideSequence.translate(complete=True)`` translates every
    codon verbatim without enforcing start/stop boundaries or rejecting internal
    stops. Enforce all complete-CDS invariants explicitly:

    - Non-empty unambiguous DNA sequence (A/C/G/T, case-insensitive)
    - Length divisible by 3 and at least 6 nt (start + stop codon)
    - Initiating codon in NCBI Standard Genetic Code Table 1 start codons
      (``ATG``, ``CTG``, ``TTG``), translated as initiating methionine ``M``
    - Terminal codon is a stop codon (``TAA``, ``TAG``, ``TGA``)
    - Zero internal stop codons
    """
    from biotite.sequence import CodonTable, NucleotideSequence

    if not isinstance(cds_nt, str) or not cds_nt:
        raise ValueError("Construct provenance requires a complete valid CDS: empty CDS")
    normalized = cds_nt.upper()
    if len(normalized) < 6 or len(normalized) % 3 != 0:
        raise ValueError(
            f"Construct provenance requires a complete valid CDS: invalid length {len(normalized)}"
        )
    if any(base not in "ACGT" for base in normalized):
        raise ValueError(
            "Construct provenance requires a complete valid CDS: non-ACGT bases present"
        )
    table = CodonTable.load(1)
    start_codon = normalized[:3]
    if start_codon not in table.start_codons():
        raise ValueError(
            f"Construct provenance requires a complete valid CDS: disallowed start codon {start_codon!r}"
        )
    translated = str(NucleotideSequence(normalized).translate(complete=True, codon_table=table))
    if not translated or translated[-1] != "*":
        raise ValueError(
            "Construct provenance requires a complete valid CDS: missing terminal stop codon"
        )
    body = translated[:-1]
    if "*" in body:
        raise ValueError(
            "Construct provenance requires a complete valid CDS: internal stop codon"
        )
    # Alternative start codons (CTG/TTG) initiate as methionine in Table 1 CDS translation.
    return "M" + body[1:]


def validate_translated_construct(construct):
    """Check complete CDS translation, placements and all emitted nt views."""
    validate_construct_placements(construct.construct_placements, construct.cds_aa, "mrna")
    translated = translate_complete_cds(construct.cds_nt)
    if translated != construct.cds_aa:
        raise ValueError("Encoded construct provenance disagrees with actual CDS translation")
    utr_5p = construct.elements.get('utr_5p', {}).get('nt', '')
    utr_3p = construct.elements.get('utr_3p', {}).get('nt', '')
    if (construct.no_polya_nt != utr_5p + construct.cds_nt + utr_3p
            or construct.full_nt != construct.no_polya_nt + construct.poly_a_nt
            or construct.sequence != construct.full_nt):
        raise ValueError("Construct provenance disagrees with emitted full mRNA sequence")


def write_mrna_outputs(constructs, output_dir, manifest_path=None,
                       csv_path=None, csv_include_full_rows=True):
    """Write three FASTAs (cds / full / no_polyA) + optional manifest + CSV.

    Output layout (issue #252):
      <output_dir>/cds.fasta        — coding DNA (start codon → stop codon)
      <output_dir>/no_polyA.fasta   — 5' UTR + CDS + 3' UTR
      <output_dir>/full.fasta       — no_polyA + polyA tail

    All three contain one record per construct, matched by ``name``.
    When ``poly_a_length=0``, full.fasta and no_polyA.fasta are
    identical by construction; an info-level log line notes this.

    ``manifest_path`` (optional): JSON manifest with the structured
    per-element view (``elements``, ``antigens``, all sequence variants).
    ``csv_path`` (optional): long-format CSV — one row per (construct,
    element) — exposing AA + nt for every layer for spreadsheet
    inspection.
    ``csv_include_full_rows``: emit summary rows for cds / no_polyA /
    full (each carrying the full-length nt). Default True. Set False
    when the per-element rows are all you want — keeps cells narrow
    enough for spreadsheet column views.

    Manifest schema notes
    ---------------------
    Some ``elements`` keys are **None when the corresponding component
    is disabled**: ``signal_peptide`` is None when no signal peptide is
    selected, ``mitd`` is None when ``include_mitd=False``. Downstream
    readers must null-check both. ``elements['linkers_per_junction']``
    is always a list (possibly empty for a single-antigen construct).
    """
    constructs = tuple(constructs)
    if any(c.construct_placements for c in constructs) and not manifest_path:
        raise ValueError("Provenance-bearing mRNA output requires a manifest_path sidecar")
    for c in constructs:
        validate_translated_construct(c)
    _validate_output_dir(output_dir)
    os.makedirs(output_dir, exist_ok=True)

    fasta_specs = [
        ('cds.fasta', 'cds_nt'),
        ('no_polyA.fasta', 'no_polya_nt'),
        ('full.fasta', 'full_nt'),
    ]
    for filename, attr in fasta_specs:
        path = os.path.join(output_dir, filename)
        with open(path, 'w') as f:
            for c in constructs:
                seq = getattr(c, attr)
                # Use ';' as the antigen separator: GenBank
                # convention for compound description fields, and
                # avoids the trap where downstream tools split the
                # FASTA description on ',' (treating each antigen
                # name as a separate token).
                genes = product_gene_names(c)
                f.write(">%s antigens=%s length=%d genes=%s\n" % (
                    c.name, ';'.join(c.antigen_names), len(seq),
                    ';'.join(genes)))
                f.write(_wrap_fasta(seq))
                f.write("\n")

    if constructs and constructs[0].full_nt == constructs[0].no_polya_nt:
        logger.info(
            "poly_a_length=0: full.fasta and no_polyA.fasta are identical "
            "(no polyA tail appended).")

    if manifest_path:
        manifest = [
            {
                'modality': 'mrna',
                'name': c.name,
                'length': len(c.full_nt),  # canonical "the construct" length
                'length_unit': 'nt',
                'antigen_names': c.antigen_names,
                'lengths': {
                    'cds_aa': len(c.cds_aa),
                    'cds_nt': len(c.cds_nt),
                    'no_polya_nt': len(c.no_polya_nt),
                    'full_nt': len(c.full_nt),
                    'poly_a_nt': len(c.poly_a_nt),
                },
                'cds': {'aa': c.cds_aa, 'nt': c.cds_nt},
                'no_polya_nt': c.no_polya_nt,
                'full_nt': c.full_nt,
                'antigens': c.antigens,
                'elements': c.elements,
                'components': c.components,  # legacy 2.12 schema for back-compat
                'manufacturability': {},
                **({'construct_provenance': json.loads(to_native_json(c.construct_placements))}
                   if c.construct_placements else {}),
            }
            for c in constructs
        ]
        with open(manifest_path, 'w') as f:
            json.dump(manifest, f, indent=2)

    if csv_path:
        # Long format: one row per (construct, element). The `index`
        # column is integer-only (junction position for linkers,
        # antigen position for antigens, blank otherwise). Free-form
        # qualifiers (e.g. 'mitd', 'pre_mitd', 'segmented') go in the
        # `index_label` / `note` columns so spreadsheet sorts on
        # `index` stay numeric.
        with open(csv_path, 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow([
                'construct', 'element_kind', 'index', 'index_label', 'name',
                'aa', 'nt', 'length_aa', 'length_nt', 'note',
            ])
            for c in constructs:
                el = c.elements
                # 5' UTR
                u5 = el.get('utr_5p') or {}
                w.writerow([c.name, 'utr_5p', '', '', u5.get('name', ''),
                            '', u5.get('nt', ''), '', u5.get('length_nt', ''),
                            ''])
                # signal peptide
                sp = el.get('signal_peptide')
                if sp:
                    w.writerow([c.name, 'signal_peptide', '', '', sp['name'],
                                sp['aa'], sp['nt'],
                                sp['length_aa'], sp['length_nt'], ''])
                # synthesized start codon (when no signal peptide & antigen lacks leading M)
                sc = el.get('start_codon')
                if sc:
                    w.writerow([c.name, 'start_codon', '', '', sc['name'],
                                sc['aa'], sc['nt'],
                                sc['length_aa'], sc['length_nt'], ''])
                # antigens
                for j, a in enumerate(c.antigens):
                    w.writerow([c.name, 'antigen', j, '', a['name'],
                                a['aa'], a['nt'],
                                a['length_aa'], a['length_nt'], ''])
                # linkers per junction; the pre-MITD linker uses an
                # empty integer index + 'mitd' label so spreadsheet
                # sorts on 'index' stay numeric.
                for ls in el.get('linkers_per_junction', []):
                    ji = ls.get('junction_index')
                    if ji == 'mitd':
                        idx_int = ''
                        idx_label = 'mitd'
                        note = 'pre_mitd'
                    else:
                        idx_int = ji if isinstance(ji, int) else ''
                        idx_label = ''
                        note = ''
                    w.writerow([c.name, 'linker', idx_int, idx_label,
                                ls['name'], ls['aa'], ls['nt'],
                                ls['length_aa'], ls['length_nt'], note])
                # MITD
                m = el.get('mitd')
                if m:
                    w.writerow([c.name, 'mitd', '', '', m['name'],
                                m['aa'], m['nt'],
                                m['length_aa'], m['length_nt'], ''])
                # stop codon
                w.writerow([c.name, 'stop_codon', '', '', '', '',
                            el.get('stop_codon', ''), '', 3, ''])
                # 3' UTR
                u3 = el.get('utr_3p') or {}
                w.writerow([c.name, 'utr_3p', '', '', u3.get('name', ''),
                            '', u3.get('nt', ''), '', u3.get('length_nt', ''),
                            ''])
                # polyA
                pa = el.get('poly_a') or {}
                pa_note = ('segmented' if pa.get('segmented') else 'unsegmented')
                w.writerow([c.name, 'poly_a', '', '', '', '',
                            pa.get('nt', ''), '', pa.get('length_nt', ''),
                            pa_note])
                # full assembled views — opt-out via csv_include_full_rows.
                if csv_include_full_rows:
                    w.writerow([c.name, 'cds', '', '', '', c.cds_aa, c.cds_nt,
                                len(c.cds_aa), len(c.cds_nt), ''])
                    w.writerow([c.name, 'no_polyA', '', '', '', '',
                                c.no_polya_nt,
                                '', len(c.no_polya_nt), ''])
                    w.writerow([c.name, 'full', '', '', '', '', c.full_nt,
                                '', len(c.full_nt), ''])
