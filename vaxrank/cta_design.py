"""CTA design decisions and unfiltered measurements of actual final products."""

import json
from pathlib import Path

import pandas as pd
from topiary import TopiaryResult

from .cta_expression import load_cta_expression_result
from .native_serialization import (
    WindowAuditArchive,
    _json_loads,
    _native_serializable_classes,
    from_native_repr,
    native_graph_node_classes,
    to_native_repr,
    validate_native_repr,
)


def _validate_compacted_window_refs(node, archive):
    """Verify every window-evidence reference pointer in a compacted audit."""
    if isinstance(node, list):
        for item in node:
            _validate_compacted_window_refs(item, archive)
    elif isinstance(node, dict):
        audit = node.get("window_selection")
        if isinstance(audit, dict):
            alts = audit.get("alternatives")
            if isinstance(alts, dict) and archive.marker in alts:
                rows = archive.resolve(alts, list)
                for row in rows:
                    if not isinstance(row, dict):
                        raise ValueError("Invalid window alternative")
                    source = row.get("source")
                    if isinstance(source, dict) and archive.marker in source:
                        archive.resolve(source, dict)
                    parent = row.get("parent_window")
                    if isinstance(parent, dict) and isinstance(parent.get("sequence"), dict):
                        if archive.marker in parent["sequence"]:
                            archive.resolve(parent["sequence"], str)
            mfg = audit.get("manufacturing_alternatives")
            if isinstance(mfg, list):
                for row in mfg:
                    if isinstance(row, dict):
                        parent = row.get("parent_window")
                        if isinstance(parent, dict) and isinstance(parent.get("sequence"), dict):
                            if archive.marker in parent["sequence"]:
                                archive.resolve(parent["sequence"], str)
        for key in archive._WALK_KEYS:
            if key in node:
                _validate_compacted_window_refs(node[key], archive)


def selected_regions(ranked, dataset):
    """Recover exact selected coordinates from persisted native occurrences."""
    originals = {e.prediction_id: e for e in dataset.epitopes}
    from .vaccine_library import iter_named_antigens
    names = {id(p): name for name, _, p in iter_named_antigens(
        ranked, candidates_per_slot=max((len(peptides) for _, peptides in ranked), default=1))}
    regions = []
    for source, peptides in ranked:
        for peptide in peptides:
            coordinates = {originals[e.prediction_id].offset - e.offset
                           for e in peptide.epitopes if e.prediction_id in originals}
            if len(coordinates) != 1:
                raise ValueError('CTA selected window requires unambiguous native occurrence coordinates')
            start = coordinates.pop()
            end = start + len(peptide.amino_acids)
            if source.amino_acids[start:end] != peptide.amino_acids:
                raise ValueError('CTA selected window differs from the recorded native protein')
            regions.append(dict(name=names[id(peptide)], antigen=source, start=start, end=end,
                                sequence=peptide.amino_acids, target_epitope_score=peptide.target_epitope_score,
                                epitopes=tuple(peptide.target_epitopes), window_selection=peptide.window_selection_audit))
    return regions


def write_cta_design(args, ranked, dataset, products, predictor=None, *, state=None):
    """Persist every target decision and actual product context for replay.

    Final-context MHC inventories are separate from native ranking. Neither
    predicts antigen processing, mature termini or clinical safety. No missing
    product/native mapping is filled with an arbitrary sequence alignment.
    """
    admission_payload = dataset.selection.get('cta_expression_admission')
    if admission_payload is None:
        return
    admission = load_cta_expression_result(admission_payload)
    regions = selected_regions(ranked, dataset)
    mhc_species = next((p.scope.mhc_species for p in dataset.provenance if p.scope.mhc_species), None)
    products = products or {}
    from .assembly_antigens import emitted_antigens_for_candidate, source_matches_candidate
    all_products = [p for records in products.values() for p in records or ()]
    emitted = {r['name']: emitted_antigens_for_candidate(
        r['antigen'], r['sequence'], r['epitopes'], all_products) for r in regions}
    sequences = {modality + ':' + p.name: p.cds_aa if modality == 'mrna' else p.sequence
                 for modality, records in products.items() for p in records or ()}
    unsupported = {modality + ':' + p.name: 'unsupported_chemical_modifications'
                   for modality, records in products.items() for p in records or ()
                   if modality == 'peptide' and (p.components.get('n_terminal_acetylation')
                                                 or p.components.get('c_terminal_amidation'))}
    # A replayed audit is usable only for the identical products and native
    # source/region graph; a different policy cannot inherit an old audit.
    from .construct_replay import design_digest
    construct_assembly = (
        state.construct_assembly
        if state is not None
        else getattr(args, '_construct_assembly', None)
    )
    construct_policy = (
        state.construct_policy
        if state is not None
        else getattr(args, '_construct_policy', None)
    )
    assembly_identities = {
        modality: (construct_assembly or {})[modality]['identity']
        for modality in products
    }
    identity = design_digest(
        args,
        (products, regions, construct_policy, assembly_identities),
        state=state,
    )
    saved = dataset.selection.get('cta_product_audit')
    compact_audit_body = None
    compact_audit_records = None
    audit_predictions = ()
    if saved is not None and saved['identity'] == identity:
        saved_node = _json_loads(saved['payload'])
        if not isinstance(saved_node, dict):
            raise ValueError('Native payload decoded to %s, expected dict' % type(saved_node).__name__)
        registry = _native_serializable_classes()
        graph_registry = native_graph_node_classes()
        validate_memo: dict = {}
        if WindowAuditArchive.table in saved_node:
            archive = WindowAuditArchive(payload=saved_node)
            validate_native_repr(saved_node, registry, graph_registry, memo=validate_memo)
            validate_native_repr(archive.records, registry, graph_registry, memo=validate_memo)
            _validate_compacted_window_refs(saved_node, archive)
            compact_audit_body = saved_node
            compact_audit_records = archive.records
        else:
            validate_native_repr(saved_node, registry, graph_registry, memo=validate_memo)
            compacted = WindowAuditArchive.compact_copy(saved_node)
            compact_audit_records = compacted.pop(WindowAuditArchive.table, None)
            compact_audit_body = compacted
        raw_predictions = compact_audit_body.get('predictions')
        if isinstance(raw_predictions, list):
            audit_predictions = from_native_repr(raw_predictions, list)
    else:
        audit = dict(products=products, sequences=sequences, selected_regions=regions,
                     mhc_status='unassessed', reason='mhc_predictor_not_requested',
                     predictions=(), unassessed_products=unsupported,
                     unassessed_processing_compartments=('proteasomal', 'extracellular_serum', 'endolysosomal'))
        from .construct_sequence import ConstructEvidence, ConstructSequence, ConstructChemicalModification
        from .construct_audit import audit_construct_sequence
        from .version import __version__
        evidence = ConstructEvidence('vaxrank CTA design', 'documented',
                                     'Actual emitted product', vaccine_version=__version__)
        product_audits = []
        for modality, records in products.items():
            for product in records:
                name = modality + ':' + product.name
                sequence = sequences[name]
                first_source = (next(iter(product.antigen_sources.get(product.antigen_names[0], ())), None)
                                if len(product.antigen_names) == 1 else None)
                matches = [r for r in regions if first_source and source_matches_candidate(
                    first_source, r['antigen'], r['sequence'],
                    {e.prediction_group_source for e in r['epitopes']},
                    {e.input_provenance.input_id for e in r['epitopes'] if e.input_provenance})]
                region = matches[0] if len(matches) == 1 else None
                modifications = []
                if modality == 'peptide':
                    for key, label, offset in (
                            ('n_terminal_acetylation', 'N-terminal acetylation', 0),
                            ('c_terminal_amidation', 'C-terminal amidation', len(sequence))):
                        if product.components.get(key):
                            modifications.append(ConstructChemicalModification(offset, offset, label, evidence))
                if region and sequence == region['sequence']:
                    record = ConstructSequence(
                        name, sequence, modality, evidence,
                        native_antigen=region['antigen'],
                        native_start=region['start'],
                        native_end=region['end'],
                        chemical_modifications=tuple(modifications),
                    )
                else:
                    record = ConstructSequence(
                        name, sequence, modality, evidence,
                        mapping_status='unresolved',
                        mapping_reason='composite_or_changed_native_region_mapping',
                        chemical_modifications=tuple(modifications),
                    )
                product_audits.append(audit_construct_sequence(
                    record, predictor, genome=args.genome, host_reference=dataset.host_reference,
                    mhc_species=mhc_species))
        audit['product_audits'] = tuple(product_audits)
        emitted_names = {name for records in products.values() for p in records for name in p.antigen_names}
        audit['assembly_coverage'] = dict(
            native_mapping_policy='first_enabled_ranked_source',
            selected_regions=len(regions), emitted_regions=sum(any(emitted[r['name']].values()) for r in regions),
            unassembled_region_names=tuple(r['name'] for r in regions if not any(emitted[r['name']].values())),
            unresolved_product_antigen_names=tuple(sorted(emitted_names - {
                name for r in regions for names in emitted[r['name']].values() for name in names})))
        if predictor is not None and sequences:
            evidence = ConstructEvidence('vaxrank CTA design', 'documented',
                                         'Selected native protein region', vaccine_version=__version__)
            audit['native_region_audits'] = tuple(audit_construct_sequence(
                ConstructSequence(r['name'], r['sequence'], 'peptide', evidence,
                                  native_antigen=r['antigen'], native_start=r['start'], native_end=r['end']),
                predictor, genome=args.genome, host_reference=dataset.host_reference,
                mhc_species=mhc_species) for r in regions)
            requested = {name: sequence for name, sequence in sequences.items() if name not in unsupported}
            if requested:
                frame = predictor.predict_from_named_sequences(requested)
                from .allele_validation import validate_prediction_frame
                validate_prediction_frame(
                    frame,
                    'CTA final products',
                    kind_support=getattr(predictor, 'kind_support', None),
                )
                for row in frame.itertuples():
                    if sequences[row.source_sequence_name][int(row.peptide_offset):int(row.peptide_offset) + len(row.peptide)] != row.peptide:
                        raise ValueError('Final product prediction differs from its exact sequence context')
                audit.update(mhc_status='predictions_returned' if not frame.empty else 'no_predictions',
                             reason='processing_unassessed', predictions=frame.to_dict('records'))
            else:
                audit['reason'] = 'unsupported_chemical_modifications'
        audit_predictions = audit['predictions']
        audit_repr = to_native_repr(audit)
        compact_audit_repr = WindowAuditArchive.compact_copy(audit_repr)
        dataset.selection['cta_product_audit'] = dict(
            identity=identity, payload=json.dumps(compact_audit_repr, allow_nan=False)
        )
        compact_audit_records = compact_audit_repr.get(WindowAuditArchive.table)
        compact_audit_body = (
            {k: v for k, v in compact_audit_repr.items() if k != WindowAuditArchive.table}
            if compact_audit_records else compact_audit_repr
        )
    if args.output_dir:
        directory = Path(args.output_dir)
        directory.mkdir(parents=True, exist_ok=True)
        admitted_ids = {r['antigen'].source_identifier for r in regions}
        contributed_ids = {r['antigen'].source_identifier for r in regions
                           if any(emitted[r['name']].values())}
        decisions = [dict(input_identifier=d.input_identifier, gene_id=d.gene_id,
                          canonical_gene_id=d.gene_identity.get('canonical_gene_id') if d.gene_identity else None,
                          identity_status=d.gene_identity.get('status') if d.gene_identity else 'legacy_unverified',
                          gene_name=d.gene_name, transcript_id=d.transcript_id,
                          expression_value=d.value, expression_unit=admission.input_contract.expression_unit,
                          measurement_level=admission.input_contract.measurement_level,
                          admission_status=d.status,
                          product_status='contributed' if d.assessment and d.assessment.antigen.source_identifier in contributed_ids
                          else 'not_assembled_or_mapping_unresolved' if d.assessment and d.assessment.antigen.source_identifier in admitted_ids
                          else 'not_selected',
                          design_status='selected_region' if d.assessment and d.assessment.antigen.source_identifier in admitted_ids
                          else 'no_eligible_region' if d.status == 'admitted' else d.status)
                     for d in admission.decisions]
        pd.DataFrame(decisions).to_csv(directory / 'cta_target_decisions.csv', index=False)
        design = dict(
            admission=to_native_repr(admission),
            final_product_audit=compact_audit_body,
            interpretation='Public MS is not a patient measurement. MHC inventories and target masks do not establish processing, immunogenicity or clinical safety.',
        )
        if compact_audit_records:
            design[WindowAuditArchive.table] = compact_audit_records
        (directory / 'cta_design.json').write_text(json.dumps(design, allow_nan=False) + '\n')
        if audit_predictions:
            TopiaryResult(pd.DataFrame(audit_predictions)).to_tsv(directory / 'cta_product_predictions.tsv')
    design_dataset = (
        state.dataset
        if state is not None
        else getattr(args, '_design_dataset', None)
    )
    if args.output_epitopes and design_dataset is not dataset:
        dataset.save(args.output_epitopes)
