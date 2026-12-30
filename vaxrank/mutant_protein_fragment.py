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


import logging
import hashlib
from dataclasses import dataclass, field, replace
from typing import Any, Optional

from serializable import DataclassSerializable
from varcode import (
    ProteinCompleteness,
    candidate_provenance,
    classification_priority,
    iter_candidate_paths,
)
from varcode.effects import top_priority_effect
from topiary import FRAGMENTS

from .identifiers import clean_gene_name
from .rna_support import RNAFeatureEvidence, slice_rna_support, validate_rna_support
from .varcode_effects import (
    OUTCOME_SELECTION_HIGHEST_PRIORITY,
    OUTCOME_SELECTION_MOST_LIKELY,
    OUTCOME_SELECTION_MULTI_OUTCOME,
    select_varcode_effect_outcome,
)

logger = logging.getLogger(__name__)


def reading_frame_key(fragment) -> tuple[str, str, int] | None:
    """Return the exon-local genomic CDS reading frame ``(contig, strand, frame)`` for *fragment*.

    Transcripts overlapping a variant in the same coding reading frame (for
    example alternative splice isoforms of ``ADAR``) share one key, whereas
    overlapping alternate reading frames (such as ``CDKN2A`` ``p14ARF`` vs
    ``p16INK4a``, or sense/antisense coding genes) produce distinct keys.
    Returns ``None`` when transcript CDS geometry is unavailable.

    Parameters
    ----------
    fragment : MutantProteinFragment or None
        Protein fragment carrying ``variant`` and transcript annotations.

    Returns
    -------
    tuple[str, str, int] or None
        ``(contig, strand, genomic_frame)`` where ``genomic_frame`` is invariant
        across an exon on that strand, or ``None`` if unavailable.
    """
    if fragment is None:
        return None
    variant = getattr(fragment, "variant", None)
    start = getattr(variant, "start", None)
    if not isinstance(start, int):
        return None
    end = getattr(variant, "end", None)
    probe_positions = (
        (start,) if not isinstance(end, int) or end == start else (start, end)
    )

    candidate_txs = []
    effect = getattr(fragment, "annotated_effect", None)
    eff_tx = getattr(effect, "transcript", None)
    if eff_tx is not None:
        candidate_txs.append(eff_tx)
    for tx in getattr(fragment, "supporting_reference_transcripts", ()) or ():
        if tx is not None and tx is not eff_tx:
            candidate_txs.append(tx)
    dna_sel = getattr(fragment, "dna_effect_selection", None)
    if isinstance(dna_sel, dict):
        sel_tid = dna_sel.get("transcript_id")
        if isinstance(sel_tid, str) and sel_tid:
            candidate_txs.append(sel_tid)

    genome = getattr(variant, "genome", None)
    for tx in candidate_txs:
        if isinstance(tx, str):
            tid = tx
            if genome is not None and callable(getattr(genome, "transcript_by_id", None)):
                try:
                    tx = genome.transcript_by_id(tid)
                except Exception:
                    continue
            else:
                continue
        elif not callable(getattr(tx, "spliced_offset", None)):
            tid = getattr(tx, "id", None) or getattr(tx, "transcript_id", None)
            if (
                tid
                and genome is not None
                and callable(getattr(genome, "transcript_by_id", None))
            ):
                try:
                    tx = genome.transcript_by_id(tid)
                except Exception:
                    continue
            else:
                continue
        strand = getattr(tx, "strand", None)
        contig = getattr(tx, "contig", None)
        if strand not in ("+", "-") or contig is None:
            continue
        try:
            start_codon_off = tx.first_start_codon_spliced_offset
        except Exception:
            continue
        if not isinstance(start_codon_off, int):
            continue
        for pos in probe_positions:
            try:
                spliced_off = tx.spliced_offset(pos)
            except Exception:
                continue
            if not isinstance(spliced_off, int):
                continue
            cds_off = spliced_off - start_codon_off
            if cds_off < 0:
                continue
            frame = (pos - cds_off) % 3 if strand == "+" else (pos + cds_off) % 3
            return (str(contig), str(strand), int(frame))
    return None


def reading_frame_label(fragment) -> str:
    """Return a short, machine-safe isoform/transcript label for a reading frame.

    Prefers the Ensembl transcript name (for example ``CDKN2A-201`` vs
    ``CDKN2A-214``), falling back to transcript ID, protein ID, genomic frame
    index, or a short amino-acid sequence digest.

    Parameters
    ----------
    fragment : MutantProteinFragment or None
        Protein fragment whose primary reading-frame transcript supplies the label.

    Returns
    -------
    str
        Space- and delimiter-free label identifying this reading frame.
    """
    effect = getattr(fragment, "annotated_effect", None)
    eff_tx = getattr(effect, "transcript", None)
    txs = [eff_tx] if eff_tx is not None else []
    txs.extend(
        tx
        for tx in (getattr(fragment, "supporting_reference_transcripts", ()) or ())
        if tx is not None and tx is not eff_tx
    )
    dna_sel = getattr(fragment, "dna_effect_selection", None)
    if not txs and isinstance(dna_sel, dict):
        sel_tid = dna_sel.get("transcript_id")
        genome = getattr(getattr(fragment, "variant", None), "genome", None)
        if isinstance(sel_tid, str) and sel_tid:
            if genome is not None and callable(getattr(genome, "transcript_by_id", None)):
                try:
                    txs.append(genome.transcript_by_id(sel_tid))
                except Exception:
                    pass
    for attr in ("name", "transcript_name", "id", "transcript_id", "protein_id"):
        for tx in txs:
            raw = getattr(tx, attr, None)
            if isinstance(raw, str) and raw.strip():
                cleaned = "".join(
                    ch if (ch.isalnum() or ch in "-._") else "_"
                    for ch in raw.strip()
                ).strip("_")
                if cleaned:
                    return cleaned
    frame = reading_frame_key(fragment)
    if frame is not None:
        return f"frame{frame[2]}"
    seq = getattr(fragment, "amino_acids", "") or ""
    return hashlib.sha256(str(seq).encode("ascii", errors="ignore")).hexdigest()[:8]


def resolve_effect_for_protein_sequence(isovar_result, protein_sequence, *, germline=None):
    """Return a reading-frame-matched Varcode effect for ``protein_sequence``.

    Matches ``topiary.io_isovar._resolve_effect_for_protein``: keeps
    ``isovar_result.predicted_effect`` when its transcript is in
    ``protein_sequence.transcripts`` or its mutant protein sequence contains
    ``protein_sequence.amino_acids``; otherwise evaluates
    ``variant.effect_on_transcript(tx)`` across ``protein_sequence.transcripts``
    (forwarding ``germline`` when supplied) and returns the top-priority effect
    (falling back to ``isovar_result.predicted_effect``).
    """
    effect = getattr(isovar_result, "predicted_effect", None)
    if protein_sequence is None:
        return effect
    protein_txs = tuple(getattr(protein_sequence, "transcripts", ()) or ())
    if not protein_txs:
        return effect
    protein_tx_ids = {getattr(tx, "id", None) for tx in protein_txs} - {None}
    effect_tx_id = getattr(getattr(effect, "transcript", None), "id", None)
    if effect_tx_id is not None and effect_tx_id in protein_tx_ids:
        return effect
    sequence = getattr(protein_sequence, "amino_acids", None) or ""
    mut_prot = getattr(effect, "mutant_protein_sequence", None)
    if (
        effect is not None
        and isinstance(mut_prot, str)
        and sequence
        and sequence in mut_prot
    ):
        return effect
    variant = getattr(isovar_result, "variant", None)
    effect_on_transcript = getattr(variant, "effect_on_transcript", None)
    if not callable(effect_on_transcript):
        return effect
    germline_context = resolve_germline_context(germline)
    tx_effects = []
    for tx in protein_txs:
        try:
            tx_effect = (
                effect_on_transcript(tx, germline=germline_context)
                if germline_context is not None
                else effect_on_transcript(tx)
            )
        except Exception:
            continue
        if tx_effect is not None:
            tx_effects.append(tx_effect)
    if not tx_effects:
        return effect
    try:
        from varcode import EffectCollection

        resolved = EffectCollection(tx_effects).top_priority_effect()
        if resolved is not None:
            return resolved
    except Exception:
        pass
    return tx_effects[0]


def candidate_splicing_status(selection) -> tuple[bool, bool]:
    """Return ``(has_splicing_uncertainty, is_speculative_alt_splice)`` for a DNA candidate."""
    path = selection.get("candidate_path") or ()
    has_splice_unc = any(
        "splicing" in (step.get("uncertainty") or ())
        for step in path
    )
    mechs = {
        m
        for step in path
        for m in (step.get("mechanisms") or ())
    }
    is_speculative_alt_splice = has_splice_unc and bool(mechs - {"normal"})
    return has_splice_unc, is_speculative_alt_splice


def find_mutation_region(reference_protein, mutant_protein, *, align_right=True):
    """Return the differing region between reference and mutant proteins.

    The returned offsets use zero-based, half-open coordinates in the mutant
    protein. Insertions span their inserted residues; deletions have an empty
    span at the deletion point.

    When ``align_right`` is False (for frameshifts, which never re-align to
    the reference C-terminus), the entire tail from the first altered residue
    through ``len(mutant_protein)`` is returned instead of trimming
    coincidental C-terminal amino-acid matches.
    """
    min_len = min(len(reference_protein), len(mutant_protein))

    # Find first difference
    start = min_len
    for i in range(min_len):
        if reference_protein[i] != mutant_protein[i]:
            start = i
            break

    if not align_right:
        return start, len(mutant_protein)

    # Find where sequences re-align from the right
    ref_i = len(reference_protein)
    mut_i = len(mutant_protein)
    while ref_i > start and mut_i > start:
        if reference_protein[ref_i - 1] == mutant_protein[mut_i - 1]:
            ref_i -= 1
            mut_i -= 1
        else:
            break

    # Proteins differ only in length (e.g. stop-loss extension)
    if start == min_len and len(reference_protein) != len(mutant_protein):
        return min_len, len(mutant_protein)

    return start, mut_i


def resolve_germline_context(germline):
    """Normalize an optional GermlineContext or variant iterable to GermlineContext.

    Preserves ``VariantCollection`` metadata (such as VCF ``GT`` genotypes)
    when constructing a ``GermlineContext`` so homozygous germline calls stay
    distinguished from unphased heterozygous ones.
    """
    if germline is None:
        return None
    from varcode import GermlineContext, VariantCollection

    if isinstance(germline, GermlineContext):
        return germline if len(germline.variants) > 0 else None
    if isinstance(germline, VariantCollection):
        return GermlineContext.from_variants(germline) if len(germline) > 0 else None
    variants = list(germline)
    if not variants:
        return None
    return GermlineContext.from_variants(variants)


def effect_needs_germline_reannotation(variant, effect, germline_context):
    """Whether a supplied DNA effect lacks germline context despite nearby germline variants."""
    if germline_context is None:
        return False
    if effect is None:
        return True
    if any(getattr(c, "phase", None) for _, path in iter_candidate_paths(effect) for c in path):
        return False
    transcripts = getattr(variant, "transcripts", None) or ()
    return any(
        germline_context.variants_in_window(t.contig, t.start, t.end)
        for t in transcripts
    )


def _effect_candidate_state(outcomes):
    """Cheap structural snapshot of candidate lists on a Varcode effect."""
    if outcomes is None:
        return None
    d = getattr(outcomes, "__dict__", None)
    if not isinstance(d, dict):
        return None
    return (
        d.get("candidates"),
        d.get("extra_candidates"),
        d.get("_extra_candidates"),
        d.get("primary_effects"),
        d.get("_primary_effects"),
    )


def _dna_selection_cache_token(selection):
    """Compact cache key capturing identity and key provenance fields of *selection*."""
    if not isinstance(selection, dict):
        return selection
    return (
        id(selection),
        selection.get("effect_type"),
        selection.get("transcript_id"),
        selection.get("partner_transcript_id"),
        selection.get("five_prime_transcript_id"),
        selection.get("three_prime_transcript_id"),
        selection.get("protein_sha256"),
        selection.get("reference_protein_sha256"),
        selection.get("mutation_start"),
        selection.get("mutation_end"),
    )


def _variant_effects_token(variant):
    """Detect monkeypatching of ``variant.effects`` without invoking it."""
    if variant is None:
        return None
    vdict = getattr(variant, "__dict__", None)
    return (
        id(variant),
        id(getattr(type(variant), "effects", None)),
        id(vdict.get("effects")) if isinstance(vdict, dict) else None,
    )


_DNA_SELECTION_IDENTITY_KEYS = (
    "effect_type",
    "transcript_id",
    "partner_transcript_id",
    "five_prime_transcript_id",
    "three_prime_transcript_id",
)


def _dna_protein_candidates(variant, effects=None, germline=None, *, target_selection=None):
    """Resolve usable proteins before applying consequence priority.

    A set-level change flag says nothing about its primary protein. Structural
    and splice outcomes must supply their own translation; applying the point
    variant to one transcript would substitute a different biological outcome.

    When ``target_selection`` is supplied, skip candidates whose fixed
    effect-type and transcript identifiers cannot match before computing
    protein translations, SHA-256 digests, and candidate provenance graphs.
    """
    from varcode.effects import StructuralVariantEffect
    from varcode.mutant_transcript import apply_variant_to_transcript

    if target_selection is not None:
        if not isinstance(target_selection, dict) or any(
            k not in target_selection for k in _DNA_SELECTION_IDENTITY_KEYS
        ):
            return

    germline_context = resolve_germline_context(germline)
    if effects is None:
        effect_source = (
            variant.effects(germline=germline_context)
            if germline_context is not None
            else variant.effects()
        )
    else:
        effect_source = effects

    for outcomes in effect_source:
        for effect, path in iter_candidate_paths(outcomes):
            if effect is None:
                continue
            transcript = effect.transcript
            if transcript is None:
                continue
            if target_selection is not None and (
                type(effect).__name__ != target_selection["effect_type"]
                or transcript.id != target_selection["transcript_id"]
                or getattr(getattr(effect, "partner_transcript", None), "id", None)
                != target_selection["partner_transcript_id"]
                or getattr(getattr(effect, "five_prime_transcript", None), "id", None)
                != target_selection["five_prime_transcript_id"]
                or getattr(getattr(effect, "three_prime_transcript", None), "id", None)
                != target_selection["three_prime_transcript_id"]
            ):
                continue
            # A composed comparison can use a patient-specific baseline. An
            # unavailable baseline must not be replaced by the annotation.
            reference = effect.original_protein_sequence
            if not reference:
                continue
            if effect.local_modifies_protein_sequence is not True:
                continue
            model = getattr(effect, "mutant_transcript", None)
            if (
                model is not None
                and model.protein_completeness != ProteinCompleteness.START_TO_STOP
            ):
                continue
            structural = isinstance(effect, StructuralVariantEffect)
            protein = getattr(effect, "mutant_protein_sequence", None)
            if protein is None and model is not None:
                protein = model.mutant_protein_sequence
            has_enumerated_outcome = any(
                c.has_enumerated_outcomes
                or bool(getattr(c, "mechanisms", None))
                or bool(getattr(c, "uncertainty", None))
                for c in path
            )
            if (
                protein is None
                and not structural
                and not has_enumerated_outcome
            ):
                model = apply_variant_to_transcript(variant, transcript)
                if model is not None:
                    if model.protein_completeness != ProteinCompleteness.START_TO_STOP:
                        continue
                    protein = model.mutant_protein_sequence
            if not protein or protein == reference:
                continue
            interval = effect.altered_protein_interval
            if interval is not None:
                start, end = interval
            elif structural:
                # Unmapped structural / fusion interval must remain
                # distinguishable from a known zero-width junction.
                continue
            else:
                is_frameshift = "frameshift" in type(effect).__name__.lower()
                start, end = find_mutation_region(
                    reference, protein, align_right=not is_frameshift
                )
            # A terminal truncation supplies no altered residues or internal
            # junction in the remaining protein. Internal deletions and
            # zero-width in-frame fusion junctions stay usable.
            if start >= len(protein):
                continue
            provenance = dict(
                effect_type=type(effect).__name__,
                transcript_id=transcript.id,
                partner_transcript_id=getattr(getattr(effect, "partner_transcript", None), "id", None),
                five_prime_transcript_id=getattr(getattr(effect, "five_prime_transcript", None), "id", None),
                three_prime_transcript_id=getattr(getattr(effect, "three_prime_transcript", None), "id", None),
                protein_sha256=hashlib.sha256(protein.encode("ascii")).hexdigest(),
                reference_protein_sha256=hashlib.sha256(reference.encode("ascii")).hexdigest(),
                mutation_start=start,
                mutation_end=end,
                candidate_path=[candidate_provenance(c) for c in path],
            )
            yield outcomes, effect, protein, provenance


# Read-count vocabulary, all of it topiary's. Two orthogonal axes:
#
#   rna_evidence_method    how the number was obtained -- rna_reads,
#                        rna_depth_x_vaf, cds_overlap_reads, ...
#   rna_evidence_subject   what it counted -- reads or fragments
#
# vaxrank asked for an ``rna_fragments`` *method* and that was the wrong
# shape (openvax/topiary#239): a subject is not a derivation, and a term
# alongside the methods would have left n_alt_reads ambiguous on the
# isovar path while looking resolved. ``rna_reads`` deliberately fixes no
# subject -- it says a count came from an alignment, not whether the
# aligner counted reads or fragments -- so the producer states the
# subject separately.
#
# Read from topiary rather than restated, so a rename upstream fails at
# import instead of stamping a term nothing recognizes.
def _sequence_source(name):
    """Return a topiary sequence-source term, failing loudly if it is gone.

    Reading the name from topiary rather than restating it, so a rename
    upstream surfaces here as an import-time error instead of silently
    stamping fragments with a term nothing recognizes.
    """
    from topiary import SEQUENCE_SOURCES

    if name not in SEQUENCE_SOURCES:
        raise ValueError(
            "topiary.SEQUENCE_SOURCES no longer defines %r, which vaxrank "
            "stamps on the fragments it builds" % name)
    return name


SEQUENCE_SOURCE_ISOVAR_ASSEMBLY = _sequence_source("isovar_assembly")
SEQUENCE_SOURCE_VARCODE_TRANSLATION = _sequence_source("varcode_translation")


def _rna_evidence_method(name):
    """Return a topiary RNA-evidence method term, failing loudly if it is gone.

    The guard earned itself: ``rna_reads`` was renamed to ``rna_alignment``
    in topiary 5.45.0, and this raised at import across the whole test suite
    rather than stamping fragments with a term nothing recognizes.
    """
    from topiary import READ_COUNT_METHODS

    if name not in READ_COUNT_METHODS:
        raise ValueError(
            "topiary.READ_COUNT_METHODS no longer defines %r, which vaxrank "
            "stamps on the fragments it builds" % name)
    return name


# Counted from an alignment. Says how, not what — the subject is separate,
# because an aligner can count either reads or fragments.
RNA_EVIDENCE_METHOD_ALIGNMENT = _rna_evidence_method("rna_alignment")


_NON_ALIGNING_EFFECT_TOKENS = (
    "frameshift",
    "fusion",
    "translocation",
    "inversion",
    "duplication",
    "rearrangement",
    "structural",
    "splice",
    "exonskip",
    "exon_skip",
    "stoploss",
    "stop_loss",
    "startloss",
    "start_loss",
    "truncat",
    "insertion",
    "deletion",
)


def _variant_preserves_length(variant) -> bool:
    """True when a single variant is a same-length nucleotide substitution."""
    if variant is None:
        return False
    if "structural" in type(variant).__name__.lower():
        return False
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    return isinstance(ref, str) and isinstance(alt, str) and len(ref) == len(alt)


def _preserves_downstream_alignment(effect):
    """Does this effect leave reference coordinates after it unchanged?

    Only when it consumed as many reference residues as it produced without
    introducing structural rearrangements, fusions, splicing shifts, or
    compensating multi-indels. A length-preserving substitution (including
    multi-variant cis-phased substitutions where every constituent edit is
    length-preserving) does; an insertion, a deletion, a fusion/SV, a balanced
    multi-indel (+3 bp / -3 bp), and a frameshift all invalidate index-aligned
    reference slicing across downstream positions.
    """
    if effect is None:
        return False
    cls_name = type(effect).__name__.lower()
    if any(tok in cls_name for tok in _NON_ALIGNING_EFFECT_TOKENS):
        return False
    # Check constituent variant(s): reject SVs and balanced multi-indels.
    variants = getattr(effect, "variants", None)
    if variants:
        if not all(_variant_preserves_length(v) for v in variants):
            return False
    else:
        variant = getattr(effect, "variant", None)
        if variant is not None and not _variant_preserves_length(variant):
            return False
    # If transcript edits are exposed (e.g. MutantTranscript), every edit must
    # preserve length (no compensating insertion + deletion pair).
    transcript_edits = getattr(effect, "edits", None) or getattr(
        getattr(effect, "mutant_transcript", None), "edits", None
    )
    if transcript_edits:
        for edit in transcript_edits:
            ref_start = getattr(edit, "cdna_start", None)
            ref_end = getattr(edit, "cdna_end", None)
            alt_bases = getattr(edit, "alt_bases", None)
            if (
                isinstance(ref_start, int)
                and isinstance(ref_end, int)
                and isinstance(alt_bases, str)
                and (ref_end - ref_start) != len(alt_bases)
            ):
                return False
    aa_ref = getattr(effect, "aa_ref", None)
    aa_alt = getattr(effect, "aa_alt", None)
    if aa_ref is not None and aa_alt is not None:
        return len(aa_ref) == len(aa_alt) and "*" not in str(aa_alt)
    ref_seq = getattr(effect, "original_protein_sequence", None)
    mut_seq = getattr(effect, "mutant_protein_sequence", None)
    if isinstance(ref_seq, str) and isinstance(mut_seq, str) and ref_seq:
        return len(ref_seq) == len(mut_seq)
    return False


@dataclass
class MutantProteinFragment(DataclassSerializable):
    """
    Parameters
    ----------
    variant : varcode.Variant
        Somatic mutation.

    gene_name : str
        Gene from which we used a transcript to translate this mutation.

    amino_acids : str
        Translated protein sequence, aggregated from possibly multiple
        synonymous coding sequences.

    mutant_amino_acid_start_offset : int
        Starting offset of amino acids which differ due to the mutation

    mutant_amino_acid_end_offset : int
        End offset of amino acids which differ due to the mutation

    supporting_reference_transcripts : list of pyensembl.Transcript
        PyEnsembl Transcript objects for reference transcripts which
        were used to establish the reading frame of coding sequence(s)
        detected from RNA.

    n_overlapping_reads : int
        Number of reads overlapping the variant locus.

    n_alt_reads  : int
        Number of reads supporting the variant.

    n_ref_reads : int
        Number of reads supporting the reference allele.

    n_alt_reads_supporting_protein_sequence : int
        Number of RNA reads used to assemble the cDNA sequence(s)
        translated into this protein. Reads may cover only part of the
        sequence; this is not full-length peptide or independent molecule
        evidence. Distinct assembly fragments, scoped by SAM read group,
        are counted separately in
        n_alt_fragments_supporting_protein_sequence, not in n_alt_fragments
        (which counts all alternate-supporting fragments at the locus).
        Neither field is Isovar's opt-in fractional candidate-support score.
    """

    variant: Any
    gene_name: str
    amino_acids: str
    mutant_amino_acid_start_offset: int
    mutant_amino_acid_end_offset: int
    supporting_reference_transcripts: list
    n_overlapping_reads: int
    n_alt_reads: int
    n_ref_reads: int
    n_alt_reads_supporting_protein_sequence: int

    # True when ``variant.ref`` / ``variant.alt`` are placeholder
    # nucleotides synthesized by the loader because the upstream
    # source (e.g. a 2-part LENS ``chr:pos`` row) didn't supply real
    # alleles. Downstream code that interprets ref/alt as biology —
    # varcode effect annotation, isovar reannotation, anything that
    # touches the variant's transcript context — MUST detect this
    # flag and skip or refuse rather than silently produce nonsense.
    # Construct assembly only uses (chr, pos) and the AA fragment, so
    # is unaffected. Defaults False since the VCF/BAM pipeline always
    # supplies real alleles.
    placeholder_alleles: bool = False

    # How the read counts above were obtained, in topiary's vocabulary:
    # "rna_reads" (counted from an alignment), "rna_depth_x_vaf" (depth
    # times VAF, rounded — an estimate), "cds_overlap_reads" (counted, but
    # of CDS overlap rather than variant support), "tpm_x_dna_vaf" (an
    # expression proxy). Blank when the source did not say.
    #
    # The number alone cannot distinguish a measurement from an estimate,
    # and the combined-score DSL weights them identically —
    # sqrt(n_alt_reads) does not know that 51 was arithmetic rather than
    # observation. Carrying the label is what lets a reader tell.
    rna_evidence_method: str = ""

    # What those counts counted: topiary's FRAGMENTS or READS, blank when
    # the source did not say. Separate from the method because how a number
    # was obtained and what it counted are independent — an alignment-derived
    # count may be either. Five fragments and five reads are different bars,
    # and converting between them needs library information no source
    # carries, so this is stated rather than normalized.
    rna_evidence_subject: str = ""

    # The same counts in fragments, where the source has them. isovar
    # reports every count in both units; vaxrank stored only the fragment
    # numbers, in the fields named for reads, and then described that as a
    # subject the caller had to ask about. The reads were never
    # unavailable — carrying both is what makes the subject a fact about
    # the source rather than a workaround for a lie (openvax/topiary#239).
    n_overlapping_fragments: Any = None
    n_alt_fragments: Any = None
    n_ref_fragments: Any = None
    n_alt_fragments_supporting_protein_sequence: Any = None

    # DNA evidence, mirroring the RNA fields above. A variant's DNA support
    # says how well the call itself is backed, which is a different question
    # from how well it is expressed — and until now vaxrank carried only a
    # DNA VAF, so a report could show a fraction with no idea what depth it
    # came from. 0.5 from two reads and 0.5 from two hundred are not the
    # same claim.
    #
    # ``None`` rather than 0 throughout: absent means the source did not
    # answer. LENS never does — its single fraction states no assay, so
    # deriving DNA counts from it would assert one (openvax/topiary#248).
    n_dna_overlapping: Any = None
    n_dna_alt: Any = None
    n_dna_ref: Any = None
    dna_vaf: Any = None
    dna_evidence_method: str = ""
    dna_evidence_subject: str = ""

    # How the protein sequence was obtained: "lens_pep_context",
    # "pvacseq_epitope", "varcode_translation", "isovar_assembly",
    # "caller_supplied". Distinct from the antigen's biological kind —
    # this is method, not biology. "Assembled from RNA" versus "translated
    # from reference" is the first question when auditing a ranking, and
    # was previously answerable only for a whole file.
    sequence_source: str = ""

    # Runtime producer version, independent of historical fixture metadata.
    # Blank for older archives and sources whose version was not supplied.
    sequence_source_version: str = ""

    # Annotation provenance resolved while the source reference is available.
    # None is unknown (legacy archives); () means no protein IDs were reported.
    supporting_reference_protein_ids: Optional[tuple] = None

    # Identity and provenance of the DNA outcome used to build this fragment.
    # Store data instead of Varcode's cyclic SV effect graph (varcode#438).
    # Defaults preserve compatibility with earlier serialized fragments.
    dna_effect_selection: Optional[dict] = None
    # Preserve a caller's patient-specific annotation. Reannotating the bare
    # variant would lose its germline, phase and supplied-RNA comparisons.
    # Varcode's native serializer retains the candidate graph, including cycles.
    annotated_effect: Any = None
    # Explicit coordinates are needed for windows entirely inside a changed
    # region, where clipping the local mutation offset loses the window start.
    protein_start_offset: Optional[int] = None
    rna_support: tuple[RNAFeatureEvidence, ...] = ()
    # Whole-gene cohort proxy expression from OncoRef (DNA-only runs without
    # patient tumor RNA-seq). Kept strictly separate from patient RNA read
    # counts (n_alt_reads stays 0) so cohort priors are never confused with
    # patient-observed expression.
    proxy_expression_tpm: Optional[float] = None
    proxy_expression_q1_tpm: Optional[float] = None
    proxy_expression_q3_tpm: Optional[float] = None
    proxy_expression_cancer_code: str = ""
    proxy_expression_source: str = ""
    proxy_expression_gene_name: str = ""
    # Additional cis-phased somatic variants consolidated into this fragment
    # (e.g. split MNV VCF lines phased in RNA or DNA). Defaults to () for
    # compatibility with earlier serialized fragments.
    co_somatic_variants: tuple = ()
    # Non-serialized caches avoiding repeated varcode.effect_on_transcript
    # resolution and log storms across sliding peptide windows (#1215).
    _predicted_effect_cache: dict = field(
        default_factory=dict, init=False, repr=False, compare=False, hash=False
    )
    _global_start_pos_cache: dict = field(
        default_factory=dict, init=False, repr=False, compare=False, hash=False
    )

    def __post_init__(self):
        if isinstance(self.gene_name, str) and (
            ";" in self.gene_name or self.gene_name != self.gene_name.strip()
        ):
            self.gene_name = clean_gene_name(self.gene_name)
        self.rna_support = validate_rna_support(self.rna_support, len(self.amino_acids))

    @staticmethod
    def slp_window_around_mutation(
            protein_aa, mut_start, mut_end, target_length):
        """Center a ``target_length``-aa SLP window on the mutation span.

        Returns ``(windowed_aa, new_mut_start, new_mut_end)``. When
        ``protein_aa`` is already at-or-below ``target_length``,
        returns the inputs unchanged. Mutation spans wider than the
        target are anchored on the mutation start and the trailing
        flank is truncated.

        The pipeline path (Isovar / varcode) gets correctly-sized
        fragments by construction — they're built from a 25mer-wide
        RNA-derived translation. External-input paths inherit
        whatever protein-context length the upstream tool chose
        (LENS's ``pep_context`` is sometimes a 100+aa protein
        prefix), so they call this helper to land on a fragment of
        the same canonical size. Both paths produce a
        ``MutantProteinFragment`` of the same shape afterwards.
        """
        if not protein_aa or target_length <= 0:
            return protein_aa, mut_start, mut_end
        if len(protein_aa) <= target_length:
            return protein_aa, mut_start, mut_end
        mut_len = max(1, mut_end - mut_start)
        if mut_len >= target_length:
            win_start = max(0, mut_start)
            win_end = min(len(protein_aa), win_start + target_length)
        else:
            mut_mid = (mut_start + mut_end) // 2
            half = target_length // 2
            win_start = max(0, mut_mid - half)
            win_end = win_start + target_length
            if win_end > len(protein_aa):
                win_end = len(protein_aa)
                win_start = max(0, win_end - target_length)
        windowed = protein_aa[win_start:win_end]
        new_start = max(0, mut_start - win_start)
        new_end = min(len(windowed), mut_end - win_start)
        return windowed, new_start, new_end

    @classmethod
    def from_isovar_result(
        cls,
        isovar_result,
        *,
        annotated_effect=None,
        co_somatic_variants=None,
        protein_sequence=None,
        germline=None,
    ):
        """
        Create a MutantProteinFragment from an isovar.IsovarResult object

        Parameters
        ----------
        isovar_result : isovar.IsovarResult
        annotated_effect : varcode.MutationEffect, optional
            Phased/germline-refined effect override (defaults to a
            reading-frame-matched Varcode effect for ``protein_sequence``,
            falling back to ``isovar_result.predicted_effect``).
        co_somatic_variants : iterable of varcode.Variant, optional
            Additional cis-phased somatic variants consolidated into this
            fragment.
        protein_sequence : isovar.ProteinSequence, optional
            Specific assembled reading-frame protein sequence to wrap
            (defaults to ``isovar_result.top_protein_sequence``).
        germline : varcode.GermlineContext or iterable of varcode.Variant, optional
            Matched patient germline variants forwarded when resolving a
            reading-frame-matched effect for a non-top ``protein_sequence``.

        Returns
        -------
        MutantProteinFragment
        """
        from isovar import __version__ as isovar_version

        top_protein = isovar_result.top_protein_sequence
        if protein_sequence is None:
            protein_sequence = top_protein
        if protein_sequence is None:
            return None
        effect = (
            annotated_effect
            if annotated_effect is not None
            else resolve_effect_for_protein_sequence(
                isovar_result, protein_sequence, germline=germline
            )
        )
        if co_somatic_variants is None:
            raw_co = (
                list(
                    getattr(
                        isovar_result, "co_somatic_variants_in_top_protein_sequence", None
                    )
                    or ()
                )
                if protein_sequence is top_protein
                else []
            )
            eff_vars = getattr(effect, "variants", None) or ()
            if len(eff_vars) > 1:
                for v in eff_vars:
                    if v != isovar_result.variant and v not in raw_co:
                        raw_co.append(v)
            resolved_co = tuple(raw_co)
        else:
            resolved_co = tuple(v for v in co_somatic_variants if v != isovar_result.variant)

        # When a multi-variant phased HaplotypeEffect spans multiple codons,
        # ``effect.aa_mutation_start_offset`` marks the N-most variant while
        # ``protein_sequence.mutation_start_idx`` is anchored on
        # ``isovar_result.variant``. Compute an explicit ``protein_start_offset``
        # anchored on the focal variant so ``global_start_pos()`` stays exact.
        protein_start_offset = None
        eff_vars = getattr(effect, "variants", None) or ()
        if len(eff_vars) > 1:
            transcript = getattr(effect, "transcript", None)
            if transcript is not None:
                try:
                    focal_eff = isovar_result.variant.effect_on_transcript(transcript)
                    focal_start = getattr(focal_eff, "aa_mutation_start_offset", None)
                    if focal_start is not None:
                        protein_start_offset = focal_start - protein_sequence.mutation_start_idx
                except Exception:
                    protein_start_offset = None

        return cls(
            variant=isovar_result.variant,
            annotated_effect=effect,
            gene_name=clean_gene_name(protein_sequence.gene_name),
            amino_acids=protein_sequence.amino_acids,
            mutant_amino_acid_start_offset=protein_sequence.mutation_start_idx,
            mutant_amino_acid_end_offset=protein_sequence.mutation_end_idx,

            # isovar reports every count in both units, so carry both.
            # vaxrank used to store the fragment numbers in the read fields
            # and call the discrepancy a subject the caller had to ask
            # about — but the reads were there the whole time.
            n_overlapping_reads=isovar_result.num_total_reads,
            n_alt_reads=isovar_result.num_alt_reads,
            n_ref_reads=isovar_result.num_ref_reads,
            n_alt_reads_supporting_protein_sequence=protein_sequence.num_supporting_reads,
            n_overlapping_fragments=isovar_result.num_total_fragments,
            n_alt_fragments=isovar_result.num_alt_fragments,
            n_ref_fragments=isovar_result.num_ref_fragments,
            n_alt_fragments_supporting_protein_sequence=protein_sequence.num_supporting_fragments,
            # Counted from an alignment; the subject says which unit the
            # n_rna_* accessors report, which is fragments when both exist.
            rna_evidence_method=RNA_EVIDENCE_METHOD_ALIGNMENT,
            rna_evidence_subject=FRAGMENTS,
            sequence_source=SEQUENCE_SOURCE_ISOVAR_ASSEMBLY,
            sequence_source_version=isovar_version,
            supporting_reference_protein_ids=tuple(sorted({
                t.protein_id for t in protein_sequence.transcripts
                if getattr(t, "protein_id", None)})),
            supporting_reference_transcripts=protein_sequence.transcripts,
            protein_start_offset=protein_start_offset,
            co_somatic_variants=resolved_co)

    @classmethod
    def from_variant_dna_all(
        cls,
        variant,
        protein_sequence_length,
        *,
        effects=None,
        germline=None,
        co_somatic_variants=(),
    ):
        """Return distinct ``MutantProteinFragment`` windows across coding isoforms.

        Enumerate concrete outcomes, retain usable changed proteins, and order
        them by consequence priority, mutant protein length, and deterministic
        transcript/partner IDs. When at least one coding transcript yields an
        unambiguous internal-exon outcome (no ``"splicing"`` uncertainty),
        speculative alternate-splice hypotheses (exon-skip, intron-retention,
        cryptic splice) on minor splice-boundary isoforms are excluded so they
        cannot displace canonical coding isoforms in DNA-only mode (#1112).
        True splice-site variants where every transcript carries ``"splicing"``
        uncertainty retain all splice outcomes.

        Candidates producing identical ``(amino_acids, mutant_start, mutant_end)``
        windows collapse to their highest-ranked representative transcript.

        Parameters
        ----------
        variant : varcode.Variant
        protein_sequence_length : int
            Desired length of each protein fragment window around the mutation.
        effects : iterable of Varcode effects, optional
            Existing annotations, including patient baseline and phase evidence.
            When supplied, use these without reannotating the bare variant.
            An empty iterable produces no fragments.
        germline : varcode.GermlineContext or iterable of varcode.Variant, optional
            Matched patient germline variants forwarded to
            ``variant.effects(germline=...)`` when ``effects`` is not supplied.

        Returns
        -------
        list[MutantProteinFragment]
        """
        germline_context = resolve_germline_context(germline)
        candidates = list(
            _dna_protein_candidates(variant, effects, germline=germline_context)
        )
        if not candidates:
            logger.debug(
                "No usable protein-changing outcomes for %s, skipping DNA fallback",
                variant.short_description)
            return []

        has_unambiguous_coding = any(
            not candidate_splicing_status(row[3])[0] for row in candidates
        )
        if has_unambiguous_coding:
            candidates = [
                row for row in candidates
                if not candidate_splicing_status(row[3])[1]
            ]

        candidates.sort(
            key=lambda row: (
                -classification_priority(row[1]),
                -len(row[2]),
                row[3]["transcript_id"],
                row[3]["partner_transcript_id"] or "",
                row[3]["five_prime_transcript_id"] or "",
                row[3]["three_prime_transcript_id"] or "",
            )
        )

        fragments = []
        seen_windows: set[tuple[str, int, int]] = set()
        for outcomes, best_effect, mut_protein, selection in candidates:
            transcript = best_effect.transcript
            transcripts = [transcript]
            partner = getattr(best_effect, "partner_transcript", None)
            if partner is not None and partner.id != transcript.id:
                transcripts.append(partner)
            mut_start, mut_end = selection["mutation_start"], selection["mutation_end"]
            mut_len = mut_end - mut_start

            if mut_len <= 1:
                # Point mutation or zero-length deletion/junction: center a
                # protein_sequence_length window on the locus.
                mutation_midpoint = (mut_start + mut_end) // 2
                half_window = protein_sequence_length // 2
                window_start = max(0, mutation_midpoint - half_window)
                window_end = min(len(mut_protein), window_start + protein_sequence_length)
                window_start = max(0, window_end - protein_sequence_length)
            else:
                # Multi-residue alteration (MNV, insertion, frameshift, stop-loss,
                # cryptic exon, out-of-frame fusion): preserve the entire mutant
                # span plus flanking context on both sides so downstream window
                # selection scores junction and distal epitopes alike.
                flank = max(0, (protein_sequence_length - 1) // 2)
                window_start = max(0, mut_start - flank)
                window_end = min(len(mut_protein), mut_end + flank)
                if window_end - window_start < protein_sequence_length:
                    window_end = min(len(mut_protein), window_start + protein_sequence_length)
                    window_start = max(0, window_end - protein_sequence_length)

            amino_acids = mut_protein[window_start:window_end]
            local_mut_start = max(0, mut_start - window_start)
            local_mut_end = min(len(amino_acids), mut_end - window_start)
            window_key = (amino_acids, local_mut_start, local_mut_end)
            if window_key in seen_windows:
                continue
            seen_windows.add(window_key)

            resolved_co = [v for v in co_somatic_variants if v != variant]
            eff_vars = getattr(best_effect, "variants", None) or ()
            if len(eff_vars) > 1:
                for v in eff_vars:
                    if v != variant and v not in resolved_co:
                        resolved_co.append(v)

            fragment = cls(
                variant=variant,
                gene_name=transcript.gene.name,
                amino_acids=amino_acids,
                mutant_amino_acid_start_offset=local_mut_start,
                mutant_amino_acid_end_offset=local_mut_end,
                # No RNA was consulted, so there is nothing to label: zero
                # here means "no reads counted", and rna_evidence_method stays
                # blank rather than claiming a derivation produced the zeros.
                n_overlapping_reads=0,
                n_alt_reads=0,
                n_ref_reads=0,
                n_alt_reads_supporting_protein_sequence=0,
                sequence_source=SEQUENCE_SOURCE_VARCODE_TRANSLATION,
                supporting_reference_transcripts=transcripts,
                supporting_reference_protein_ids=tuple(sorted({
                    t.protein_id for t in transcripts if getattr(t, "protein_id", None)})),
                dna_effect_selection=selection,
                annotated_effect=(
                    outcomes if (effects is not None or germline_context is not None) else None
                ),
                protein_start_offset=window_start,
                co_somatic_variants=tuple(resolved_co),
            )
            # Pre-populate the effect cache from the candidate we just resolved
            # so repeated wildtype_peptide_at() / predicted_effect() calls are O(1)
            # while still invalidating if the underlying outcomes mutate in place.
            candidate_state = _effect_candidate_state(outcomes)
            sel_token = _dna_selection_cache_token(selection)
            var_token = _variant_effects_token(variant)
            tx_token = tuple(id(t) for t in transcripts)
            ann_token = id(fragment.annotated_effect)
            fragment._predicted_effect_cache[
                (OUTCOME_SELECTION_HIGHEST_PRIORITY, ann_token, sel_token, var_token, tx_token)
            ] = (best_effect, outcomes, candidate_state)
            fragment._predicted_effect_cache[
                (OUTCOME_SELECTION_MULTI_OUTCOME, ann_token, sel_token, var_token, tx_token)
            ] = (outcomes, outcomes, candidate_state)
            fragments.append(fragment)
        return fragments

    @classmethod
    def from_variant_dna(
        cls,
        variant,
        protein_sequence_length,
        *,
        effects=None,
        germline=None,
        co_somatic_variants=(),
    ):
        """
        Create the highest-priority MutantProteinFragment from DNA annotation alone (no RNA).

        Delegates to :meth:`from_variant_dna_all` and returns the first ranked
        fragment, or ``None`` when no usable protein-changing outcome exists.
        """
        fragments = cls.from_variant_dna_all(
            variant,
            protein_sequence_length,
            effects=effects,
            germline=germline,
            co_somatic_variants=co_somatic_variants,
        )
        return fragments[0] if fragments else None

    # ── RNA evidence, in whichever unit the source actually has ──────────
    #
    # Fragments where a source reports them, reads otherwise. Fragments win
    # because two mates of one fragment are one piece of evidence, so a
    # read count overstates paired-end support by roughly two — the wrong
    # thing to feed a diminishing-returns weight like sqrt().
    #
    # These replace a ``count_in(name, subject)`` accessor, which existed
    # only because fragments were stored under the reads name and something
    # had to explain that reads were unavailable. They were not
    # unavailable. Naming both is what isovar always did.

    def _rna(self, fragments_value, reads_value):
        return fragments_value if fragments_value is not None else reads_value

    @property
    def n_rna_alt(self):
        """Alt-supporting RNA evidence, fragments preferred."""
        return self._rna(self.n_alt_fragments, self.n_alt_reads)

    @property
    def n_rna_ref(self):
        """Reference-supporting RNA evidence, fragments preferred."""
        return self._rna(self.n_ref_fragments, self.n_ref_reads)

    @property
    def n_rna_overlapping(self):
        """RNA evidence covering the position, fragments preferred."""
        return self._rna(self.n_overlapping_fragments,
                         self.n_overlapping_reads)

    @property
    def n_rna_supporting_protein_sequence(self):
        """RNA evidence spanning the assembled sequence, fragments preferred."""
        return self._rna(self.n_alt_fragments_supporting_protein_sequence,
                         self.n_alt_reads_supporting_protein_sequence)

    def __len__(self):
        return len(self.amino_acids)

    @property
    def n_mutant_amino_acids(self):
        return (
            self.mutant_amino_acid_end_offset - self.mutant_amino_acid_start_offset)

    @property
    def mutation_distance_from_edge(self):
        distance_from_left = self.mutant_amino_acid_start_offset
        distance_from_right = len(self) - self.mutant_amino_acid_end_offset
        return min(distance_from_left, distance_from_right)

    @property
    def is_deletion(self):
        return self.n_mutant_amino_acids == 0 and self.variant.is_deletion

    @property
    def reference_count_was_measured(self) -> bool:
        """True when the reference count was counted, not derived.

        Asks ``topiary.provenance_for_method`` rather than naming the
        measured method here. Only a direct count qualifies today, so the
        two agree — but which methods count is topiary's rule, and a local
        copy of it would silently exclude any measured method added later.
        An unstated method is not measured: the varcode path consults no
        RNA, so its zeros are unknowns rather than observations.
        """
        from topiary import provenance_for_method

        if not self.rna_evidence_method:
            return False
        return provenance_for_method(self.rna_evidence_method) == "measured"

    @property
    def n_other_reads(self):
        """Reads supporting alleles which are neither ref nor alt.

        ``None`` when the reference count was derived rather than counted,
        because the subtraction then has no content. Where a source reports
        a depth and a fraction, topiary splits it as ``ref = depth - alt``,
        so:

            other = depth - (ref + alt) = depth - ((depth - alt) + alt) = 0

        A structural zero, printed as an observation about the locus. Worse
        when the source reports no fraction at all: alt and ref are both 0,
        and the subtraction returns the entire depth — a clean locus
        rendered as one where every read supports a third allele.

        topiary reached the same conclusion for its frames, where
        ``n_rna_other`` is absent unless the source counted the reference
        independently. The native isovar path does count it, and keeps
        this number.
        """
        if not self.reference_count_was_measured:
            return None
        return self.n_overlapping_reads - (self.n_ref_reads + self.n_alt_reads)

    @property
    def n_other_fragments(self):
        """Fragments supporting alleles which are neither ref nor alt.

        Mirrors :attr:`n_other_reads` when the source reports fragment
        counts. ``None`` means the source did not measure enough of the
        split to make the subtraction an observation.
        """
        if not self.reference_count_was_measured:
            return None
        counts = (
            self.n_overlapping_fragments,
            self.n_ref_fragments,
            self.n_alt_fragments,
        )
        if any(value is None for value in counts):
            return None
        return counts[0] - (counts[1] + counts[2])

    @property
    def rna_vaf(self):
        """
        RNA variant allele frequency.

        Computed as ``n_alt_reads / (n_alt_reads + n_ref_reads)`` —
        ``n_other_reads`` (reads matching neither ref nor alt) is
        excluded from the denominator so the value reports an
        alt-vs-ref ratio rather than alt-out-of-total-overlapping.
        Matches the convention used by
        ``vaxrank_results.variant_properties`` for JSON/CSV output.
        Differs from ``isovar.IsovarResult.fraction_alt_fragments``,
        which divides by the total fragment count including "other".

        Returns None when no ref+alt reads were observed.
        """
        denom = self.n_alt_reads + self.n_ref_reads
        if denom == 0:
            return None
        return self.n_alt_reads / denom

    def interval_overlaps_mutation(self, start_offset, end_offset):
        """
        Does the given start_offset:end_offset interval overlap the mutated
        region of this MutantProteinFragment? Interval offsets are expected
        to be base-0 half-open (start is inclusive, end is exclusive).
        """
        return (
            start_offset < self.mutant_amino_acid_end_offset and
            end_offset > self.mutant_amino_acid_start_offset)

    def generate_subsequences(self, subsequence_length):
        """
        Yields (int, MutantProteinFragment) pairs, where the integer
        indicates the offset into the amino acid sequences.
        """
        n_total_amino_acids = len(self.amino_acids)
        if n_total_amino_acids <= subsequence_length:
            yield (0, self)
        else:
            for subsequence_start_offset in range(
                    0,
                    n_total_amino_acids - subsequence_length + 1):
                subsequence_end_offset = subsequence_start_offset + subsequence_length
                amino_acids = self.amino_acids[
                    subsequence_start_offset:subsequence_end_offset]
                mutant_amino_acid_start_offset = min(
                    len(amino_acids),
                    max(
                        0,
                        self.mutant_amino_acid_start_offset - subsequence_start_offset))
                mutant_amino_acid_end_offset = min(
                    len(amino_acids),
                    max(
                        0,
                        self.mutant_amino_acid_end_offset - subsequence_start_offset))
                subsequence_mutant_protein_fragment = replace(
                    self,
                    amino_acids=amino_acids,
                    rna_support=slice_rna_support(self.rna_support, subsequence_start_offset, subsequence_end_offset),
                    protein_start_offset=(None if self.protein_start_offset is None
                                          else self.protein_start_offset + subsequence_start_offset),
                    mutant_amino_acid_start_offset=mutant_amino_acid_start_offset,
                    mutant_amino_acid_end_offset=mutant_amino_acid_end_offset)
                subsequence_mutant_protein_fragment._predicted_effect_cache = (
                    self._predicted_effect_cache
                )
                subsequence_mutant_protein_fragment._global_start_pos_cache = (
                    self._global_start_pos_cache
                )
                yield subsequence_start_offset, subsequence_mutant_protein_fragment

    def sorted_subsequences(
            self,
            subsequence_length,
            limit=None,
            sort_key=lambda x: (
                -x[1].mutation_distance_from_edge,
                -x[1].n_mutant_amino_acids)):
        """
        Returns subsequences, paired with their offset from the start of the
        protein fragment. The default sort criterion is maximizing the
        mutation distance from the edge of the sequence and secondarily
        maximizing the number of mutant amino acids.
        """
        subsequences = list(self.generate_subsequences(subsequence_length))
        subsequences.sort(key=sort_key)
        if limit:
            subsequences = subsequences[:limit]
        return subsequences

    def predicted_effect(
            self,
            outcome_selection=OUTCOME_SELECTION_HIGHEST_PRIORITY):
        """Top-priority varcode effect across the supporting transcripts.

        DNA fallback fragments instead return their recorded usable outcome.
        Sequence digests and candidate provenance must still match; otherwise
        return None. Explicit most-likely and multi-outcome modes expose that
        outcome's original set for comparison and reporting.

        Varcode represents splice-disrupting variants as multi-outcome
        sets. By default vaxrank collapses those sets to the highest-priority
        concrete outcome so peptide mechanics keep working with a single
        protein effect. Use ``outcome_selection="most_likely"`` for producer
        order, or ``outcome_selection="multi_outcome"`` for report metadata.

        Returns ``None`` when no Transcript objects are available —
        common on external-input paths (LENS / pVACseq) where a
        transcript ID didn't resolve in the configured pyensembl
        release, or for ERV / non-genic antigens that carry no
        transcript context at all. Also returns ``None`` when varcode
        rejects every transcript (e.g. ``ReferenceMismatchError`` —
        the variant was called against a different genome build than
        the configured pyensembl release; common when the user hasn't
        set ``--ensembl-release`` to match LENS / pVACseq's
        reference). Callers (template-report renderers) tolerate
        ``None`` rather than crash.

        Only catches the specific exceptions varcode raises for
        ref/alt mismatches (``ReferenceMismatchError``) and missing /
        invalid transcript data (``ValueError``, ``KeyError``); other
        exceptions propagate so genuine bugs aren't swallowed.
        """
        if outcome_selection not in {
                OUTCOME_SELECTION_HIGHEST_PRIORITY,
                OUTCOME_SELECTION_MOST_LIKELY,
                OUTCOME_SELECTION_MULTI_OUTCOME}:
            select_varcode_effect_outcome(None, outcome_selection)
        transcripts = self.supporting_reference_transcripts or ()
        if self.dna_effect_selection is None:
            cache_key = (
                outcome_selection,
                id(self.annotated_effect),
                tuple(id(t) for t in transcripts),
            )
            if cache_key in self._predicted_effect_cache:
                return self._predicted_effect_cache[cache_key]
        else:
            cache_key = (
                outcome_selection,
                id(self.annotated_effect),
                _dna_selection_cache_token(self.dna_effect_selection),
                _variant_effects_token(self.variant),
                tuple(id(t) for t in transcripts),
            )
            cached = self._predicted_effect_cache.get(cache_key)
            if cached is not None:
                cached_result, cached_outcomes, cached_state = cached
                if (
                    cached_outcomes is None
                    or _effect_candidate_state(cached_outcomes) == cached_state
                ):
                    return cached_result

        result = None
        matched_outcomes = None
        if self.dna_effect_selection is not None:
            supplied = ([self.annotated_effect] if self.annotated_effect is not None else None)
            for outcomes, effect, _protein, provenance in _dna_protein_candidates(
                self.variant,
                supplied,
                target_selection=self.dna_effect_selection,
            ):
                if provenance == self.dna_effect_selection:
                    matched_outcomes = outcomes
                    if outcome_selection == OUTCOME_SELECTION_MULTI_OUTCOME:
                        result = outcomes
                    elif outcome_selection == OUTCOME_SELECTION_MOST_LIKELY:
                        result = select_varcode_effect_outcome(outcomes, outcome_selection)
                    else:
                        result = effect
                    break
            # If annotation or candidate provenance changed, keep result=None
            # rather than silently attaching another outcome.
        elif self.annotated_effect is not None:
            result = select_varcode_effect_outcome(self.annotated_effect, outcome_selection)
        elif self.supporting_reference_transcripts:
            # Imported here to keep the module-load cost down and avoid a
            # circular-ish import (varcode is heavy).
            from varcode.errors import ReferenceMismatchError
            effect_pairs = []
            selection = (
                OUTCOME_SELECTION_HIGHEST_PRIORITY
                if outcome_selection == OUTCOME_SELECTION_MULTI_OUTCOME
                else outcome_selection)
            for t in self.supporting_reference_transcripts:
                try:
                    effect = self.variant.effect_on_transcript(t)
                    selected = select_varcode_effect_outcome(
                        effect,
                        outcome_selection=selection)
                    if selected is not None:
                        effect_pairs.append((effect, selected))
                except (ReferenceMismatchError, ValueError, KeyError) as e:
                    logger.debug(
                        "varcode.effect_on_transcript failed for %s on %s: "
                        "%s — skipping that transcript.",
                        self.variant, t, e)
            if effect_pairs:
                best = top_priority_effect([selected for _, selected in effect_pairs])
                if outcome_selection == OUTCOME_SELECTION_MULTI_OUTCOME:
                    # Rank the same concrete effects as the default peptide path,
                    # then return the selected transcript's full outcome set. Passing
                    # a splice set directly to top_priority_effect can collapse it to
                    # its normal-splicing coding alternate and discard report data.
                    result = next(original for original, selected in effect_pairs if selected is best)
                else:
                    result = best
        if self.dna_effect_selection is None:
            self._predicted_effect_cache[cache_key] = result
        else:
            self._predicted_effect_cache[cache_key] = (
                result,
                matched_outcomes,
                _effect_candidate_state(matched_outcomes),
            )
        return result

    def global_start_pos(self):
        if self.protein_start_offset is not None:
            return self.protein_start_offset
        transcripts = self.supporting_reference_transcripts or ()
        if self.dna_effect_selection is None:
            missing_key = (
                id(self.annotated_effect),
                tuple(id(t) for t in transcripts),
                None,
            )
            if missing_key in self._global_start_pos_cache:
                return self._global_start_pos_cache[missing_key]
            cache_key = (
                id(self.annotated_effect),
                tuple(id(t) for t in transcripts),
                self.mutant_amino_acid_start_offset,
            )
            if cache_key in self._global_start_pos_cache:
                return self._global_start_pos_cache[cache_key]
        else:
            sel_token = _dna_selection_cache_token(self.dna_effect_selection)
            var_token = _variant_effects_token(self.variant)
            tx_token = tuple(id(t) for t in transcripts)
            missing_key = (id(self.annotated_effect), sel_token, var_token, tx_token, None)
            cached_missing = self._global_start_pos_cache.get(missing_key)
            if cached_missing is not None:
                cached_pos, cached_outcomes, cached_state = cached_missing
                if (
                    cached_outcomes is None
                    or _effect_candidate_state(cached_outcomes) == cached_state
                ):
                    return cached_pos
            cache_key = (
                id(self.annotated_effect),
                sel_token,
                var_token,
                tx_token,
                self.mutant_amino_acid_start_offset,
            )
            cached_entry = self._global_start_pos_cache.get(cache_key)
            if cached_entry is not None:
                cached_pos, cached_outcomes, cached_state = cached_entry
                if (
                    cached_outcomes is None
                    or _effect_candidate_state(cached_outcomes) == cached_state
                ):
                    return cached_pos
        # position of mutation start relative to the full amino acid sequence
        effect = self.predicted_effect()
        dna_outcomes = None
        if self.dna_effect_selection is not None:
            eff_key = (
                OUTCOME_SELECTION_HIGHEST_PRIORITY,
                id(self.annotated_effect),
                _dna_selection_cache_token(self.dna_effect_selection),
                _variant_effects_token(self.variant),
                tuple(id(t) for t in transcripts),
            )
            eff_entry = self._predicted_effect_cache.get(eff_key)
            if eff_entry is not None:
                dna_outcomes = eff_entry[1]
        if effect is None:
            # predicted_effect() returns None whenever no Transcript objects
            # resolved. Callers do arithmetic on this result, so return the
            # same sentinel as a missing offset rather than raising an
            # AttributeError from deep inside the expression.
            logger.error(
                'No predicted effect available for variant %s', self.variant)
            if self.dna_effect_selection is None:
                self._global_start_pos_cache[missing_key] = -1
            else:
                self._global_start_pos_cache[missing_key] = (
                    -1,
                    dna_outcomes,
                    _effect_candidate_state(dna_outcomes),
                )
            return -1
        global_mutation_start_pos = effect.aa_mutation_start_offset
        if global_mutation_start_pos is None:
            if getattr(self.variant, "sv_type", None) is not None:
                logger.debug(
                    'No single amino acid mutation start offset for structural variant %s',
                    self.variant)
            else:
                logger.error(
                    'Could not find mutation start pos for variant %s',
                    self.variant)
            if self.dna_effect_selection is None:
                self._global_start_pos_cache[missing_key] = -1
            else:
                self._global_start_pos_cache[missing_key] = (
                    -1,
                    dna_outcomes,
                    _effect_candidate_state(dna_outcomes),
                )
            return -1

        # get the global position of the mutant protein fragment: shift left by the amount of
        # the relative mutant start position
        pos = global_mutation_start_pos - self.mutant_amino_acid_start_offset
        if self.dna_effect_selection is None:
            self._global_start_pos_cache[cache_key] = pos
        else:
            self._global_start_pos_cache[cache_key] = (
                pos,
                dna_outcomes,
                _effect_candidate_state(dna_outcomes),
            )
        return pos

    def _upstream_mismatches_explained_by_cis_edits(
        self, effect, reference, start, offset, upstream
    ) -> bool:
        """Verify coordinate alignment when an upstream cis edit differs from reference.

        An upstream cis-germline or cis-somatic substitution legitimately differs
        from ``effect.original_protein_sequence`` without invalidating the
        computed ``start`` offset. Accept only when:
        1. ``effect.mutant_protein_sequence`` itself explains the upstream slice
           at the exact same length-preserving coordinates, OR
        2. The effect is length-preserving and the surrounding fragment flanks
           strongly align to ``reference[start : start + len(self.amino_acids)]``
           (>=80% identity across >=5 unmutated flanking positions), distinguishing
           isolated upstream cis substitutions from shifted/mismapped frames.
        """
        if not _preserves_downstream_alignment(effect):
            return False
        mutant_protein = getattr(effect, "mutant_protein_sequence", None)
        if (
            isinstance(mutant_protein, str)
            and len(mutant_protein) == len(reference)
            and start + offset + upstream <= len(mutant_protein)
            and self.amino_acids[offset:offset + upstream]
            == mutant_protein[start + offset:start + offset + upstream]
        ):
            return True
        ref_slice = reference[start:start + len(self.amino_acids)]
        if len(ref_slice) != len(self.amino_acids):
            return False
        mut_start = self.mutant_amino_acid_start_offset
        mut_end = self.mutant_amino_acid_end_offset
        flank_total = 0
        flank_matches = 0
        for idx, (aa_mut, aa_ref) in enumerate(zip(self.amino_acids, ref_slice)):
            if mut_start <= idx < mut_end:
                continue
            flank_total += 1
            if aa_mut == aa_ref:
                flank_matches += 1
        return flank_total >= 5 and (flank_matches / flank_total) >= 0.8

    def wildtype_peptide_at(self, offset, length):
        """Reference peptide covering the same protein positions, or None.

        A position-aligned wild-type comparator only exists where the
        mutant sequence is still index-aligned with the reference protein.
        That holds for a length-preserving substitution, but not for an
        insertion or deletion: an indel shifts every downstream reference
        position, so no equal-length reference window covers the same
        residues. Slicing the reference at the mutant's own offsets
        returns a real but unrelated peptide in that case, which is
        indistinguishable from a genuine comparator once cached.

        Alignment is decided by the annotated effect, not by comparing
        residues. A mutant window may legitimately differ from the
        reference at more than the annotated position: co-occurring
        cis-germline or cis-somatic variants in the same RNA or phased DNA
        context can appear upstream or downstream of the focal mutation.
        Those windows are still correctly aligned, and their reference
        counterpart is the comparator a reviewer wants.

        Upstream mismatches are verified against the phased mutant protein
        or full-fragment flanking alignment so shifted/unaligned starts
        still return None.
        """
        effect = self.predicted_effect()
        reference = getattr(effect, "original_protein_sequence", None)
        start = self.global_start_pos()
        if not reference or start < 0 or offset < 0 or length <= 0:
            return None
        window = self.amino_acids[offset:offset + length]
        wildtype = reference[start + offset:start + offset + length]
        if len(window) != length or len(wildtype) != length:
            return None
        mutation_start = self.mutant_amino_acid_start_offset
        if (offset + length > mutation_start
                and not _preserves_downstream_alignment(effect)):
            return None
        upstream = min(length, max(0, mutation_start - offset))
        if window[:upstream] != wildtype[:upstream]:
            if not self._upstream_mismatches_explained_by_cis_edits(
                effect, reference, start, offset, upstream
            ):
                return None
        return wildtype
