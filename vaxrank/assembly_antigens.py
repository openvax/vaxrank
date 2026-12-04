"""Select distinct emitted sequences while retaining their separate sources."""

from dataclasses import dataclass, field
import hashlib
import json
import logging
from typing import Any

from varcode import Variant, StructuralVariant

from .vaccine_library import iter_named_antigens, select_antigen_window, top_target_epitopes
from .coding_context import coding_contexts, isovar_candidates

logger = logging.getLogger(__name__)


def _source_gene_label(source):
    if source.get('gene_name'):
        return source['gene_name']
    gene_ids = source.get('gene_ids') or ()
    return gene_ids[0] if len(gene_ids) == 1 else ';'.join(gene_ids)


def source_protein_record(antigen):
    """Return supplied source-protein completeness and digest without guessing."""
    completeness = getattr(antigen, 'source_protein_completeness', 'unassessed')
    if completeness == 'complete':
        return dict(
            completeness='complete',
            sha256=antigen.source_protein_sha256,
            length_aa=antigen.source_protein_length,
        )
    if completeness == 'partial':
        return dict(completeness='partial')
    candidates = isovar_candidates(antigen)
    if len(candidates) == 1 and candidates[0].get('protein_sequence'):
        candidate = candidates[0]
        partial = candidate.get('partial_coding_candidate', {
            'complete_coding_candidate': False,
            'partial_coding_candidate': True,
        }.get(candidate.get('sequence_extent')))
        if partial is False:
            sequence = candidate['protein_sequence']
            return dict(
                completeness='complete',
                sha256=hashlib.sha256(sequence.encode('ascii')).hexdigest(),
                length_aa=len(sequence),
            )
        if partial is True:
            return dict(completeness='partial')
    return dict(completeness='unassessed')


def group_source_proteins(sources):
    """Group origins by complete supplied protein sequence when known.

    Distinct complete proteins stay separate beneath a shared vaccine window.
    Partial or unassessed origins are never merged into one protein group.
    """
    groups: list[dict[str, Any]] = []
    complete_by_sha: dict[str, dict[str, Any]] = {}
    for index, source in enumerate(sources):
        protein = source.get('source_protein') or {'completeness': 'unassessed'}
        completeness = protein.get('completeness', 'unassessed')
        digest = protein.get('sha256') if completeness == 'complete' else None
        group: dict[str, Any]
        if digest:
            existing_group = complete_by_sha.get(digest)
            if existing_group is None:
                group = dict(
                    completeness='complete',
                    protein_sha256=digest,
                    length_aa=protein.get('length_aa'),
                    gene_names=[],
                    transcript_ids=[],
                    protein_ids=[],
                    source_identifiers=[],
                    member_indices=[],
                    contains_representative=False,
                )
                complete_by_sha[digest] = group
                groups.append(group)
            else:
                group = existing_group
        else:
            group = dict(
                completeness=completeness if completeness in ('partial', 'unassessed') else 'unassessed',
                protein_sha256=None,
                length_aa=None,
                gene_names=[],
                transcript_ids=[],
                protein_ids=[],
                source_identifiers=[],
                member_indices=[],
                contains_representative=False,
            )
            groups.append(group)
        gene_label = _source_gene_label(source)
        if gene_label and gene_label not in group['gene_names']:
            group['gene_names'].append(gene_label)
        for transcript_id in source.get('transcript_ids', ()):
            if transcript_id and transcript_id not in group['transcript_ids']:
                group['transcript_ids'].append(transcript_id)
        for protein_id in source.get('protein_ids', ()):
            if protein_id and protein_id not in group['protein_ids']:
                group['protein_ids'].append(protein_id)
        identifier = source.get('source_identifier')
        if identifier and identifier not in group['source_identifiers']:
            group['source_identifiers'].append(identifier)
        group['member_indices'].append(index)
        if source.get('is_representative', index == 0):
            group['contains_representative'] = True
    return groups


@dataclass
class AssemblyAntigen:
    """One sequence to pack, with all contributing candidate mappings.

    Sources remain separate observations: their scores and RNA support are not
    added. The label names every recorded origin; the first enabled occurrence
    supplies the allocation category; ranking and RNA evidence stay source-specific.
    """
    name: str
    amino_acids: str
    sources: list = field(default_factory=list)

    @property
    def gene_names(self):
        return list(dict.fromkeys(
            label for s in self.sources if (label := _source_gene_label(s))
        ))

    @property
    def source_protein_groups(self):
        return group_source_proteins(self.sources)


def _source_record(source, name, antigen, peptide, source_evidence):
    metadata = dict(antigen.source_metadata)
    evidence_id = metadata.get('isovar_evidence_id')
    result = source_evidence.get(evidence_id, {}).get('isovar_result', {})
    if not result and metadata.get('isovar_fusion_result'):
        result = json.loads(metadata['isovar_fusion_result'])
    event = None
    if antigen.origin is not None and antigen.origin.variants:
        from dataclasses import asdict
        variants = [asdict(variant) for variant in antigen.origin.variants]
        event = variants[0] if len(variants) == 1 else {'variants': variants}
    elif isinstance(source, Variant):
        event = dict(reference_assembly=source.genome.reference_name,
                     contig=source.contig, start=source.start, ref=source.ref, alt=source.alt)
        if isinstance(source, StructuralVariant):
            event.update(sv_type=source.sv_type, end=source.end,
                         mate_contig=source.mate_contig, mate_start=source.mate_start,
                         mate_orientation=source.mate_orientation)
    elif result.get('variant'):
        event = result['variant']
    elif result.get('event_id'):
        event = dict(event_id=result['event_id'], reference_assembly=result.get('reference_name'))
    genes = set(json.loads(metadata.get('gene_ids', '[]')))
    if antigen.gene_id:
        genes.add(antigen.gene_id)
    fragment = peptide.mutant_protein_fragment
    genes.update(t.gene_id for t in getattr(fragment, 'supporting_reference_transcripts', ())
                 if getattr(t, 'gene_id', None))
    record = dict(
        candidate_name=name, candidate_sequence=peptide.amino_acids,
        source_identifier=antigen.source_identifier, kind=antigen.kind,
        gene_name=antigen.gene_name, gene_ids=sorted(genes),
        transcript_ids=list(antigen.transcript_ids), protein_ids=list(antigen.protein_ids),
        species=antigen.species,
        prediction_ids=sorted({e.prediction_group_source for e in peptide.epitopes}),
        input_ids=sorted({e.input_provenance.input_id for e in peptide.epitopes if e.input_provenance}),
        evidence_group=evidence_id, source_event=event,
        source_protein=source_protein_record(antigen))
    if antigen.origin is not None:
        from .antigen_origin import origin_dict
        record['origin'] = origin_dict(antigen)
    if 'source_window' in peptide.window_selection_audit:
        record['source_window'] = peptide.window_selection_audit['source_window']
        record['parent_window'] = peptide.window_selection_audit['parent_window']
        record['combined_score'] = peptide.combined_score
    contexts = coding_contexts(antigen, source_evidence)
    if contexts or ('isovar_family', 'variant_orfs') in antigen.source_metadata:
        record['coding_contexts'] = contexts
    return record


def antigen_occurrences(ranked, options, modality, *, source_evidence=None):
    """Yield exact windows/ligands using the same content rules in both modalities."""
    from .antigen_allocation import AntigenAllocation, variant_enabled
    policy = AntigenAllocation.resolve(options.antigen_allocation)
    if options.antigen_content not in ('mutation_spanning', 'minimal_epitope'):
        raise ValueError("antigen_content must be 'mutation_spanning' or 'minimal_epitope'")
    sources = {id(peptide): source for source, peptides in ranked for peptide in peptides}
    for name, antigen, peptide in iter_named_antigens(ranked, options.candidates_per_slot):
        if not variant_enabled(antigen, policy, source_evidence):
            continue
        source = _source_record(sources[id(peptide)], name, antigen, peptide, source_evidence or {})
        if options.antigen_content == 'minimal_epitope':
            targets = top_target_epitopes(peptide, n=options.epitopes_per_antigen)
            if not targets:
                logger.info('Skipping %s: no target epitope predictions available.', name)
            for index, epitope in enumerate(targets):
                suffix = 'epitope' if len(targets) == 1 else 'epitope%d' % (index + 1)
                # Preserve the established modality labels; the source mapping
                # records the actual emitted name rather than guessing a suffix.
                label = (name[:-1] + ', ' + suffix + ')' if modality == 'peptide' and name.endswith(')')
                         else name + ' (' + suffix + ')' if modality == 'peptide' else name + '_' + suffix)
                yield AssemblyAntigen(label, epitope.sequence, [source])
        else:
            required = ([(e.offset, e.offset + len(e.sequence)) for e in peptide.target_epitopes]
                        if 'source_window' in peptide.window_selection_audit else ())
            sequence = select_antigen_window(antigen, name, options.max_antigen_length_aa,
                                             required_target_intervals=required)
            if len(sequence) < options.min_antigen_length_aa:
                logger.warning('Antigen %s emitted at %d aa, below --%s-min-antigen-length-aa (%d).',
                               name, len(sequence), modality, options.min_antigen_length_aa)
            yield AssemblyAntigen(name, sequence, [source])


def rank_assembly_windows(ranked):
    """Let each biological window compete on its own configured score."""
    from .ranking import rank_constructs
    ranked = list(ranked)
    if not any('source_window' in p.window_selection_audit for _, ps in ranked for p in ps):
        return ranked
    ordered = rank_constructs([entry for source, peptides in ranked for entry in (
        [(source, [p]) for p in peptides] if peptides and all(
            'source_window' in p.window_selection_audit for p in peptides) else [(source, peptides)])])
    # Preserve the longitudinal support tier when individual source windows compete.
    return sorted(ordered, key=lambda entry: entry[1][0].window_selection_audit.get("longitudinal_tier", 0)
                  if entry[1] else 0)


def antigens_for_assembly(ranked, options, modality, *, source_evidence=None):
    """Group identical final antigen sequences before any packing/product cap.

    Distinct overlapping windows remain distinct sequences. Shared event and
    evidence-group identities make their related provenance explicit; neither
    sequence count nor candidate count establishes independent target coverage.
    """
    from .antigen_allocation import AntigenAllocation, selection_type
    policy = AntigenAllocation.resolve(options.antigen_allocation)
    occurrences = list(antigen_occurrences(ranked, options, modality, source_evidence=source_evidence))
    # Enabled sources establish the shared product's name and allocation kind.
    # Disabled origins remain in the provenance and audit, but cannot hide an
    # independently eligible occurrence of the same sequence.
    occurrences.sort(key=lambda a: policy.max_per_kind.get(selection_type(a.sources[0])) == 0)
    by_sequence, labels = {}, {}
    for occurrence in occurrences:
        labels.setdefault(occurrence.amino_acids, []).append(occurrence.name)
        existing = by_sequence.get(occurrence.amino_acids)
        if existing is not None:
            existing.sources.extend(s for s in occurrence.sources if s not in existing.sources)
            continue
        by_sequence[occurrence.amino_acids] = occurrence
    used_names = set()
    for antigen in by_sequence.values():
        for source_index, source in enumerate(antigen.sources):
            source['is_representative'] = (source_index == 0)
        name = ' / '.join(dict.fromkeys(labels[antigen.amino_acids]))
        antigen.name = name
        index = 2
        while antigen.name in used_names:
            antigen.name = name + ' [sequence %d]' % index
            index += 1
        used_names.add(antigen.name)

    return list(by_sequence.values())


def product_gene_names(product):
    """Use recorded gene labels; preserve historical FASTA descriptions on replay."""
    if product.antigens and all('gene_names' in antigen for antigen in product.antigens):
        return list(dict.fromkeys(gene for antigen in product.antigens for gene in antigen['gene_names']))
    from .vaccine_library import gene_names_from_antigen_names
    return gene_names_from_antigen_names(product.antigen_names)


def summarize_products(products):
    """Count actual products, sequences and recorded events without inferring independence."""
    antigens = [a for product in products for a in product.antigens]
    sources = {json.dumps(s, sort_keys=True) for a in antigens for s in a.get('sources', ())}
    events, unassigned, evidence_groups = set(), 0, set()
    for serialized in sources:
        source = json.loads(serialized)
        if source['source_event'] is None:
            unassigned += 1
        else:
            events.add(json.dumps(source['source_event'], sort_keys=True))
        if source['evidence_group']:
            evidence_groups.add(source['evidence_group'])
    return dict(constructs=len(products), unique_construct_sequences=len({p.sequence for p in products}),
                antigen_slots=sum(len(p.antigen_names) for p in products),
                unique_antigen_sequences=(len({a['aa'] for a in antigens})
                    if len(antigens) == sum(len(p.antigen_names) for p in products) else None),
                source_candidates=len(sources), source_events=len(events),
                source_candidates_without_event=unassigned, evidence_groups=len(evidence_groups))


def pack_antigens(antigens, options, length_for_group, max_length, unit, audit):
    """Allocate and pack whole sequences within hard product limits.

    Modality-specific callers supply the assembled length, including linkers
    and other fixed elements. An oversized sequence is excluded before type
    allocation, so it cannot displace a later sequence that fits.
    """
    from .antigen_allocation import allocate_antigens
    eligible, exclusions = [], {}
    for antigen in antigens:
        length = length_for_group([antigen])
        if length > max_length:
            exclusions[antigen.name] = dict(
                outcome='construct_length_limit', length=length, limit=max_length, unit=unit)
            logger.warning('Excluding %s: assembled length %d exceeds limit %d %s.',
                           antigen.name, length, max_length, unit)
        else:
            eligible.append(antigen)
    ordered = allocate_antigens(eligible, options.antigen_allocation, audit)
    groups, current = [], []
    for antigen in ordered:
        if current and (len(current) >= options.antigens_per_construct or
                        length_for_group(current + [antigen]) > max_length):
            groups.append(current)
            current = []
        if len(groups) >= options.max_constructs:
            break
        current.append(antigen)
    if current:
        groups.append(current)
    logger.info('Construct assembly: selected %d / %d eligible antigen sequences into %d constructs '
                '(maximum %d constructs); %d excluded by length.',
                sum(len(group) for group in groups), len(ordered), len(groups),
                options.max_constructs, len(exclusions))
    return groups, exclusions


def record_assembly_decisions(audit, antigens, products, target_alleles, exclusions=None):
    """Record outcomes of the current packer; never reconstruct historical reasons."""
    if audit is None:
        return
    from .antigen_allocation import finalize_allocation
    finalize_allocation(audit, products)
    allocation = {d['name']: d for d in audit.get('allocation', {}).get('decisions', ())}
    audit.update(
        order='allele_coverage_then_input_order' if target_alleles else 'input_order',
        deduplication='exact_amino_acid_sequence', overlap=(
            'non_overlapping_source_windows' if any('source_window' in s for a in antigens for s in a.sources)
            else 'retain_distinct_sequences'),
        antigens=[dict(name=antigen.name, sequence=antigen.amino_acids,
                       order=allocation.get(antigen.name, {}).get('allocation_order', index), input_order=index,
                       sources=antigen.sources,
                       products=[p.name for p in products if antigen.name in p.antigen_names],
                       outcome=((exclusions or {}).get(antigen.name, {}).get('outcome') or
                                ('emitted' if any(antigen.name in p.antigen_names for p in products)
                                else 'antigen_type_cap' if allocation.get(antigen.name, {}).get('reason') == 'antigen_type_cap'
                                else 'construct_capacity')),
                       allocation=allocation.get(antigen.name),
                       length_constraint={k: v for k, v in (exclusions or {}).get(antigen.name, {}).items()
                                          if k != 'outcome'})
                  for index, antigen in enumerate(antigens, 1)])
    if 'allocation' in audit:
        audit['order'] = audit['allocation']['policy']['mode'] + '_antigen_types_then_' + audit['order']


def source_matches_candidate(source, antigen, sequence, prediction_ids, input_ids):
    """Match one retained product source to a candidate's exact evidence identity."""
    return (source['source_identifier'] == antigen.source_identifier
            and source['gene_name'] == antigen.gene_name
            and source.get('transcript_ids', list(antigen.transcript_ids)) == list(antigen.transcript_ids)
            and source.get('protein_ids', list(antigen.protein_ids)) == list(antigen.protein_ids)
            and set(source['input_ids']) <= input_ids
            and set(source['prediction_ids']) <= prediction_ids
            and source['candidate_sequence'] in sequence)


def emitted_antigens_for_candidate(antigen, sequence, epitopes, products):
    """Map a ranked candidate to actual product/antigen names using retained evidence."""
    prediction_ids = {e.prediction_group_source for e in epitopes}
    input_ids = {e.input_provenance.input_id for e in epitopes if e.input_provenance}
    return {product.name: sorted({name for name, sources in product.antigen_sources.items()
        for source in sources
        if source_matches_candidate(source, antigen, sequence, prediction_ids, input_ids)}) for product in products}
