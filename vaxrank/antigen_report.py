"""Views of recorded antigen evidence, without inferring biological confidence."""

from .coding_context import coding_contexts, initiation_evidence, isovar_candidates


UNRECORDED = 'Not recorded'
ADMISSION_NOTE = (
    'Admission is a recorded construct-selection decision. It does not by itself '
    'establish tumor specificity or completed scientific review.')
SUPPORT_NOTE = (
    'RNA reconstruction, coding-interval and ORF-occurrence support have different '
    'subjects. These counts are not exact peptide-occurrence support, normalized '
    'expression or direct evidence of translation.')


def _display(value):
    if value is None or value == '':
        return UNRECORDED
    if isinstance(value, bool):
        return 'yes' if value else 'no'
    if isinstance(value, (list, tuple)):
        return '; '.join(str(item) for item in value) or 'none recorded'
    return value


def _section(title, rows, note=''):
    return dict(title=title, rows=[(label, _display(value)) for label, value in rows], note=note)


def _evidence_rows(value, label):
    """Keep catalog citations and their qualifiers as labelled scalar rows."""
    if isinstance(value, dict):
        return [row for key, item in value.items()
                for row in _evidence_rows(item, label + ' / ' + key.replace('_', ' '))]
    if isinstance(value, (list, tuple)) and any(isinstance(item, dict) for item in value):
        return [row for index, item in enumerate(value, 1)
                for row in _evidence_rows(item, label + ' %d' % index)]
    return [(label, value)]


def _support(support, subject):
    support = support or {}
    rows = [(subject + ' — reads', support.get('reads')),
            (subject + ' — fragments', support.get('fragments'))]
    if support.get('scope'):
        rows.append((subject + ' — recorded scope', support['scope']))
    if support.get('evidence_scope'):
        rows.append((subject + ' — sample / input', support['evidence_scope']))
    return rows


def metadata_values(antigen):
    """Retain all source metadata values, including merged/conflicting origins."""
    metadata = {}
    for name, value in antigen.source_metadata:
        metadata.setdefault(name, []).append(value)
    return metadata


def patient_background_sections(peptides, source_evidence):
    """Show exact pair provenance once, with bounded construction/phase states."""
    import json

    def interval(value):
        return '[%s, %s)' % tuple(value) if value is not None else None

    def state(value):
        return value.replace('_', ' ') if value else None

    references = {}
    for peptide in peptides:
        for epitope in peptide.epitopes:
            evidence = epitope.comparison_evidence
            if evidence is None:
                continue
            for alternative in evidence.get('alternatives', ()):
                key = (evidence.get('evidence_id'), evidence['event_id'], evidence['hypothesis_id'],
                       alternative['translation_id'], alternative['transcript_id'], alternative.get('pair_id'))
                references.setdefault(key, []).append((epitope.sequence, alternative))
    sections = []
    for index, ((identity, event_id, hypothesis_id, translation_id, transcript_id, pair_id), comparisons) in enumerate(references.items(), 1):
        source = (source_evidence or {}).get(identity, {}).get('result', {})
        event = next((e for e in source.get('events', ()) if e['event_id'] == event_id), {})
        pair = next((p for p in event.get('pairs', ()) if p['pair_id'] == pair_id), {})
        mutant, baseline = pair.get('mutant', {}), pair.get('baseline') or {}
        rows = [('Sample', source.get('sample_id')), ('RNA read set', source.get('source')),
                ('Source evidence identity', identity), ('Event identity', event_id),
                ('Hypothesis identity', hypothesis_id), ('Pair identity', pair_id),
                ('Translation identity', translation_id),
                ('Transcript identity', transcript_id),
                ('Somatic reversion policy', state(source.get('baseline_policy'))),
                ('Pair state', state(pair.get('state')) or 'Exact pair not recorded'),
                ('Pair reason', state(pair.get('reason'))),
                ('Retained hypothesis set complete', event.get('protein_hypotheses_complete')),
                ('Producer hypothesis cap', 'Unlimited (0)' if event.get('protein_sequence_limit') == 0
                 else event.get('protein_sequence_limit')),
                ('Mutant nucleotide identity', mutant.get('nucleotide_sequence_id')),
                ('Mutant coding interval (nt, 0-based half-open)', interval(mutant.get('coding_interval'))),
                ('Mutant bounded protein', mutant.get('protein_sequence')),
                ('Mutant coding-window phase', state(pair.get('phase', {}).get('state'))),
                ('Baseline construction', state(baseline.get('construction'))),
                ('Baseline observation', state(baseline.get('observation'))),
                ('Baseline nucleotide identity', baseline.get('nucleotide_sequence_id')),
                ('Baseline coding interval (nt, 0-based half-open)', interval(baseline.get('coding_interval'))),
                ('Baseline available interval (nt, 0-based half-open)', interval(baseline.get('available_coding_interval'))),
                ('Baseline bounded protein', baseline.get('protein_sequence')),
                ('Original REF-allele phase', state(baseline.get('reference_allele_phase')))]
        for label, field in (('Removed edit', 'removed_edits'), ('Retained edit', 'retained_edits')):
            edits = pair.get(field)
            if not edits:
                rows.append((label + 's', 'None recorded' if edits == [] else None))
            for number, edit in enumerate(edits or (), 1):
                prefix = '%s %d' % (label, number)
                rows += [(prefix + ' — origin', edit['origin'].replace('_', ' ')),
                         (prefix + ' — reference → alternate', '%s → %s' % (
                             edit['reference_bases'] or '∅', edit['alt_bases'] or '∅')),
                         (prefix + ' — transcript', edit['transcript_id']),
                         (prefix + ' — reference cDNA interval', interval(edit['cdna_interval'])),
                         (prefix + ' — observed cDNA interval', interval(edit['observed_interval'])),
                         (prefix + ' — source event', edit['source_event_id'])]
        rows += _support(mutant.get('rna_support'), 'Mutant RNA reconstruction')
        support = baseline.get('reference_allele_coding_support') or {}
        rows += _support(support.get('single_read_span_support'), 'Separate original REF-allele single-read spans')
        rows += _support(support.get('allele_observation_span_support'), 'Separate original REF-allele observation spans')
        seen = set()
        for sequence, comparison in comparisons:
            value = json.dumps(comparison, sort_keys=True)
            if value not in seen:
                detail = [comparison['state'], 'target aa ' + interval(comparison['mutant_protein_interval'])]
                if comparison.get('baseline_protein_interval') is not None:
                    detail.append('baseline aa ' + interval(comparison['baseline_protein_interval']))
                if comparison.get('sequence') is not None:
                    detail.append('baseline sequence ' + comparison['sequence'])
                if comparison.get('reason'):
                    detail.append(comparison['reason'].replace('_', ' '))
                rows.append(('Peptide comparison: ' + sequence, '; '.join(detail)))
                seen.add(value)
        sections.append(_section('Patient-background comparison %d' % index, rows,
            'A computed bounded counterfactual retains germline and unexplained edits. '
            'Separate REF-allele RNA spans are not evidence of patient-normal tissue or protein expression. '
            'All displayed intervals are zero-based, half-open; peptide predictions use peptide-only context. '
            'Complete source and read-set records remain in the native evidence export.'))
    return sections


def rna_support_sections(antigen):
    """Render source-qualified common RNA measurements without aggregation."""
    sections = []
    for index, evidence in enumerate(antigen.rna_support, 1):
        record = evidence.measurement
        rows = [("Applicability", evidence.scope), ("Protein interval", evidence.protein_interval),
                ("Sample / library", record["evidence_scope"]),
                ("Feature identity", record["feature"]["identifier"]),
                ("RNA path", record["feature"]["path_id"]),
                ("Required RNA intervals (nt)", record["feature"]["intervals"]),
                ("Support rule", record["feature"]["mode"]),
                ("Fragment rule", record["feature"].get("fragment_mode", "union")),
                ("Geometry model", record["normalization_model"]),
                ("Geometry extent", record["geometry_scope"])]
        rows += [(name.replace("_", " "), value) for name, value in record["values"].items()]
        rows += [(name.replace("_", " ") + " — unavailable", reason)
                 for name, reason in record["unavailable"].items()]
        rows += [("Sampling provenance", record["sampling_profile"]["provenance"]),
                 ("Measurement identity", record["measurement_id"])]
        rows += _evidence_rows(record["provenance"], "Observation provenance")
        sections.append(_section("Common RNA feature support %d" % index, rows,
            "Counts describe the declared local RNA feature. Geometric normalization is experimental; "
            "it is not TPM, protein abundance or evidence of translation. Event support does not "
            "establish observation of the whole coding window. Libraries remain separate."))
    return sections


def shared_sequence_rna_sections(peptides):
    """Render recorded within-library shared-sequence RNA set unions."""
    seen = set()
    records = []
    for peptide in peptides:
        for record in getattr(peptide, "shared_sequence_rna_support", ()) or ():
            union_id = record.get("union_id")
            if union_id not in seen:
                seen.add(union_id)
                records.append(record)
    sections = []
    for index, record in enumerate(records, 1):
        values = record["values"]
        rows = [
            ("Candidate window", record["sequence"]),
            ("Sample / library", record["evidence_scope"]),
            ("Fragment rule", record["fragment_mode"]),
            ("Union reads", values["reads"]),
            ("Union fragments", values["fragments"]),
            ("Joint paired-mate-only fragments", len(record["joint_only_fragment_ids"])),
            ("Naive sum of source reads", values["sum_of_source_reads"]),
            ("Naive sum of source fragments", values["sum_of_source_fragments"]),
            ("Library reads denominator", values["library_reads"]),
            ("Library fragments denominator", values["library_fragments"]),
            ("Union reads per million", values["reads_per_million"]),
            ("Union fragments per million", values["fragments_per_million"]),
            ("Read evidence set identity", record["evidence_set_id"]),
            ("Fragment evidence set identity", record["fragment_evidence_set_id"]),
            ("Shared union identity", record["union_id"]),
            ("Attribution limitations", record["attribution_limitations"]),
        ]
        rows += [
            (name.replace("_", " ") + " — unavailable", reason)
            for name, reason in record["unavailable"].items()
        ]
        for member_index, member in enumerate(record["members"], 1):
            label = member.get("gene_name") or member.get("gene_id") or member.get("source_identifier") or (
                "Origin %d" % member_index
            )
            detail = (
                "%d reads (%d shared, %d exclusive), %d fragments (%d shared, %d exclusive)"
                % (
                    member["reads"],
                    member["reads_shared_with_other_sources"],
                    member["reads_exclusive_to_source"],
                    member["fragments"],
                    member["fragments_shared_with_other_sources"],
                    member["fragments_exclusive_to_source"],
                )
            )
            rows.append(("Origin %d (%s)" % (member_index, label), detail))
        sections.append(_section(
            "Shared-sequence RNA union %d" % index,
            rows,
            "Within-library Isovar set union across origins encoding this exact candidate sequence. "
            "Distinct libraries remain separate, shared reads/fragments are counted once, and "
            "effective-length-normalized group densities remain undefined.",
        ))
    return sections


def normal_observation_sections(antigen):
    """Render recorded matched-normal DNA and blood/normal RNA observations."""
    observations = getattr(antigen, "normal_observations", ()) or ()
    if not observations:
        return []
    from .normal_observations import NORMAL_ALT_INTERPRETATION_NOTE, summarize_normal_assessment
    summary = summarize_normal_assessment(antigen.tumor_specificity, observations)
    rows = [
        ("Asserted somatic origin", summary["asserts_somatic"]),
        ("Matched-normal DNA state", summary["normal_dna_state"]),
        ("Normal / blood RNA state", summary["normal_rna_state"]),
        ("Conflict with somatic assumption", summary["conflict"]),
        ("Conflict reasons", summary["conflict_reasons"]),
        ("Review triggers", summary["review_reasons"]),
    ]
    for lib in summary["libraries"]:
        pipeline_parts = []
        for run in lib["pipelines"]:
            ver = (" " + run["pipeline_version"]) if run["pipeline_version"] else ""
            counts = (
                "unmeasured"
                if run["depth"] is None or run["alt_count"] is None
                else "%d/%d alt (%s)" % (run["alt_count"], run["depth"], run["coverage_adequacy"])
            )
            pipeline_parts.append("%s%s: %s" % (run["pipeline"], ver, counts))
        label = "%s library %s (%s)" % (
            lib["assay"], lib["library_id"], ", ".join(lib["tissues"])
        )
        detail = "state=%s, %d dependent pipeline(s)%s — %s" % (
            lib["summary_state"],
            lib["dependent_pipeline_count"],
            (
                ", max observed alt=%d" % lib["max_observed_alt"]
                if lib["max_observed_alt"] is not None
                else ""
            ),
            "; ".join(pipeline_parts),
        )
        rows.append((label, detail))
    note = (
        "Dependent pipelines on one library remain grouped and are never summed. "
        + (NORMAL_ALT_INTERPRETATION_NOTE if summary["conflict"] else
           "Normal DNA and normal/blood RNA observations remain separate by assay.")
    )
    return [_section("Matched-normal and blood observations", rows, note)]


def sv_junctions_for_candidate(result, candidate, source_identifier):
    """Select the recorded orientation and path, even when reciprocal paths share an ID."""
    from topiary import sv_junction_evidence

    event, path = candidate.get('event_id'), candidate.get('path_id')
    if not event or not path:
        return []
    junctions = sv_junction_evidence(result)
    for fragment in result.get('fragments', ()):
        annotations = fragment.get('annotations') or {}
        if (annotations.get('isovar_candidate_id') or fragment.get('fragment_id')) == source_identifier:
            junctions = annotations.get('sv_junctions', ())
            break
    return [j for j in junctions if j['event_id'] == event and j['path_id'] == path]


def junction_window_rows(junction, label):
    """Keep exact RNA windows, missing assessments and two-read overlaps distinct."""
    rows = []
    for key, subject in (('support_scope', 'window scope'), ('anchor_bases', 'anchor bases')):
        if junction.get(key) is not None:
            rows.append((label + subject, junction[key]))
    for name, subject in (('junction', 'junction'), ('upstream', 'upstream splice'),
                          ('downstream', 'downstream splice'), ('both', 'both splices')):
        window = label + 'exact window (' + subject + ')'
        reason = junction.get(name + '_unassessed')
        count = junction.get(name + '_fragments')
        if reason:
            rows.append((window + ' — unassessed', reason))
        elif count is not None:
            rows.append((window + ' — fragments', count))
    for side in ('upstream', 'downstream'):
        for key, subject in (('overlap_bases', 'splice overlap (bases)'),
                             ('splice_transcripts', 'compatible splice transcripts'),
                             ('splice_read', 'splice read'), ('junction_read', 'junction read')):
            value = junction.get(side + '_' + key)
            if value is not None:
                rows.append((label + side + ' ' + subject, value))
    return rows


def initiation_section(record, subject, coding_start=None):
    """Show the upstream selection, frame and output without selecting a new antigen."""
    rows = [('Assessment scope', record['status'])]
    for field, label in (('path_id', 'RNA path'), ('path_index', 'DNA path index'),
                         ('reason', 'Assessment unavailable'), ('support_unavailable', 'RNA support unavailable')):
        if field in record:
            rows.append((label, record[field]))
    if record.get('phase'):
        rows.append(('Product phase', [' '.join(pair) for pair in record['phase']]))
    if 'leading_initiation' in record:
        lead = record['leading_initiation']
        frame = record['frame_preserving']
        output = record['canonical_output']
        sites = record['sites']
        rows += [('Initiation models', record['model_versions']),
                 ('Leading start status', lead['status']),
                 ('Leading start', lead['primary_offset'] if lead['primary_offset'] is not None else 'none selected'),
                 ('Competing starts', lead['alternative_offsets']),
                 ('Access uncertain', lead['uncertain_access']),
                 ('Model conflicts', lead['model_conflicts']),
                 ('Selection reasons', lead['reasons']),
                 ('Frame preservation', frame['status']),
                 ('Frame-preserving start', frame['best_offset'] if frame['best_offset'] is not None else 'none selected'),
                 ('Alternative frame-preserving starts', frame['alternative_offsets']),
                 ('Frame assessment reasons', frame['reasons']),
                 ('Predicted canonical output', output['direction']),
                 ('Output confidence', output['confidence']),
                 ('Output mechanisms', output['mechanisms']),
                 ('Output assessment reasons', output['reasons']),
                 ('Candidate start sites', record['candidate_count'])]
        if coding_start is not None:
            rows.append(('Candidate coding offset', coding_start))
            site = next((s for s in sites if s['start_offset'] == coding_start), None)
            if site:
                rows += [('Start rank on this RNA path', site['rank']), ('Start tier', site['tier']),
                         ('Start-specific conflicts', site['conflicts'])]
    return _section(subject + ' initiation assessment', rows,
        'Offsets are zero-based on this sequence. These predictions do not establish translation '
        'or change antigen admission or ranking.')


def modeled_product_rows(evidence, fragment_id):
    """Show the selected Topiary outcome and its own ordered reference boundaries."""
    fragment = evidence['fragments'][fragment_id]
    transcript = fragment['transcript_id']
    info = fragment['annotations']
    rows = [('Modeled transcript', transcript), ('Predicted protein window', fragment['sequence']),
            ('Reference protein window', fragment['reference_sequence'])]
    for number, locus in enumerate(evidence['exon_boundaries'].get(transcript, ()), 1):
        for side, boundaries in locus.items():
            rows.append(('Locus %d %s exon boundaries (nearest first)' % (number, side),
                         ['exon {exon_number}, position {position}, keep {keeps}'.format(**b) for b in boundaries]))
    if 'orf_model_index' in info:
        index = info['orf_outcome_index']
        outcome = evidence['orf_models'][info['orf_model_index']]['outcomes'][index]
        rows += [('ORF outcome (0-based)', index),
                 ('Germline phase', [' '.join(pair) for pair in info['orf_phase']]),
                 ('Baseline initiation context', outcome['baseline']['initiation_context']),
                 ('Mutant initiation context', outcome['mutant']['initiation_context']),
                 ('Predicted initiation efficiency change', outcome['initiation_efficiency_delta'])]
    return rows


def observed_path_rows(audit, candidate):
    """Keep RNA placement, protein models and candidate-specific differences separate."""
    reconciliation = audit['reconciliation']
    path_id = candidate.get('path_id')
    path = next((p for p in reconciliation['observed_paths'] if p['path_id'] == path_id), None)
    if path is None or candidate.get('event_id') != audit['event_id']:
        return []
    rows = [('Observed RNA source', audit['source_id']), ('RNA view', audit['view_id']),
            ('RNA event linkage', (path.get('event_linkage') or {}).get('status')),
            ('Translation observed', reconciliation['translation_observed']),
            ('Somatic causation proven', reconciliation['somatic_causation_proven']),
            ('RNA assessment limitations', reconciliation.get('limitations'))]
    support = path.get('full_sequence_support')
    if support is not None:
        rows.append(('Exact full-path fragments', len(support['complete_fragments'])))
    comparison = reconciliation.get('product_comparison')
    if not comparison:
        return rows
    rows += [('Product comparison', comparison['status']), ('Comparison scope', comparison['scope'])]
    for key, label in (('incomplete_normal_proteins', 'Incomplete normal protein indices'),
                       ('unresolved_normal_cdna', 'Unresolved normal cDNA indices')):
        if key in comparison:
            rows.append((label, comparison[key]))
    placed = next(p for p in comparison['paths'] if p['path_id'] == path_id)
    for match in placed['matches']:
        predicted = match['kind'] == 'prediction'
        models = comparison['predictions' if predicted else 'normal_products']
        model = models[match['index']]
        label = ('Prediction' if predicted else 'Normal product') + ' [%d]' % match['index']
        rows += [(label + ' transcript', model['transcript_id']), (label + ' RNA placement', match['status'])]
        for key in ('paired_normal_index', 'sample', 'germline_completeness'):
            if key in model:
                rows.append((label + ' ' + key.replace('_', ' '), model[key]))

    # Several different starts can share this RNA path. A prediction's
    # difference is never evidence for one of the path's local readings.
    readings = [r for r in placed['readings'] if r['coding_start'] == candidate.get('coding_start')
                and r['amino_acids'] == candidate.get('protein_sequence')]
    if len(readings) != 1 or 'difference' not in readings[0]:
        return rows + [('Reading comparison', 'unassessed')]
    difference = readings[0]['difference']
    rows.append(('Compared reading start (0-based)', readings[0]['coding_start']))
    for key in ('novel_junctions', 'ambiguous_junctions', 'novel_residues', 'ambiguous_residues'):
        rows.append(('Reading ' + key.replace('_', ' '), difference[key]))
    peptides = difference['peptides']
    rows.append(('Peptide windows returned', len(peptides)))
    for status in sorted({p['status'] for p in peptides}):
        rows.append(('Peptide windows ' + status, sum(p['status'] == status for p in peptides)))
    return rows


def rna_path_rows(result, candidate, source_identifier, family):
    """Render one path with native annotations and portable junction measurements."""
    paths = result.get('paths', ())
    if family == 'sv' and result.get('event_id') and candidate.get('event_id') != result['event_id']:
        return []
    path_id = candidate.get('path_id')
    if family == 'fusion' and len(paths) == 1:
        path = paths[0]
    else:
        path = next((p for p in paths if path_id and p.get('path_id') == path_id), {})
    junctions = sv_junctions_for_candidate(result, candidate, source_identifier)
    if not path and not junctions:
        return []

    frame = path.get('frame_status') if path else junctions[0].get('frame_status')
    rows = [('RNA path', path.get('path_id', path_id)), ('Path frame status', frame)]
    for partner, transcripts in path.get('compatible_transcripts', {}).items():
        rows.append((partner.title() + ' compatible transcripts', transcripts))
    # A native path has richer endpoint and read details. Index exact-window
    # measurements by interval so that one junction cannot borrow another's.
    by_interval = {(j['query_start'], j['query_end']): j for j in junctions}
    for number, junction in enumerate(path.get('junctions', junctions), 1):
        label = 'Junction %d ' % number
        rows.append((label + 'relation', junction.get('relation')))
        if path:
            interval = junction.get('query_interval', ())
            rows.append((label + 'annotated', junction.get('annotated')))
            for name in ('query_interval', 'left', 'right'):
                if name in junction:
                    rows.append((label + name.replace('_', ' '), junction[name]))
            rows += _support(junction.get('direct_support'), label + 'direct support')
            measurement = by_interval.get(tuple(interval), {})
        else:
            interval = [junction['query_start'], junction['query_end']]
            rows.append((label + 'query interval', interval))
            rows.append((label + 'direct support — fragments', junction.get('direct_fragments')))
            measurement = junction
        rows += junction_window_rows(measurement, label)
    return rows


def antigen_evidence_sections(antigen, source_evidence=None):
    """Render every recorded attestation and source context without merging counts.

    ``source_evidence`` is the existing native source catalog, keyed by evidence
    identity. Missing historical fields remain unknown. Multiple metadata values
    are retained separately; an ambiguous origin never supplies another origin's
    reference model or sample evidence.
    """
    sections = rna_support_sections(antigen) + normal_observation_sections(antigen)
    attestation = antigen.tumor_specificity
    for index, record in enumerate(attestation.evidence_records, 1):
        rows = [('Evidence type', record.evidence_kind), ('Source', record.evidence_source),
                ('Source version', record.evidence_version), ('Subject', record.subject_id),
                ('Sample', record.sample_id), ('Declared patient-specific', record.patient_specific),
                ('Recorded decision', record.passed)]
        if record.numeric_value is not None or record.threshold is not None:
            rows += [('Value', record.numeric_value), ('Units', record.unit),
                     ('Threshold', record.threshold)]
        rows += [(name.replace('_', ' '), value) for name, value in record.details]
        sections.append(_section('Admission evidence %d' % index, rows,
            'Scope and decisions are supplied by the evidence source; they are not independent validation.'))

    metadata = metadata_values(antigen)
    model_ids = metadata.get('topiary_evidence_id', [])
    fragments = metadata.get('topiary_fragment_id', [])
    if source_evidence and len(model_ids) == len(fragments) == 1 and model_ids[0] in source_evidence:
        evidence = source_evidence[model_ids[0]]
        sections.append(_section('Modeled DNA products',
            modeled_product_rows(evidence, fragments[0]),
            'Exon boundaries describe possible retained reference sequence. '
            'They do not establish an RNA junction or expression.'))
        annotations = evidence['fragments'][fragments[0]]['annotations']
        for record in annotations.get('initiation_assessments', ()):
            sections.append(initiation_section(record, 'DNA product'))
    identities = metadata.get('isovar_evidence_id', [])
    sources = [(identity, (source_evidence or {}).get(identity, {})) for identity in identities]
    candidates = isovar_candidates(antigen)
    for index, context in enumerate(coding_contexts(antigen, source_evidence), 1):
        sections.append(_section('Coding reference context %d' % index,
            [(label, context.get(name)) for name, label in (
                ('kind', 'Reference kind'), ('orf_type', 'ORF type'),
                ('orf_id', 'ORF identity'), ('source', 'Reference catalog'),
                ('reference_key', 'Reference identity'),
                ('source_transcript_id', 'Source transcript'))],
            'The coding reference is separate from the source event and sample evidence.'))
    for index, candidate in enumerate(candidates, 1):
        # Older exports already record this fact as sequence_extent. Reading
        # that explicit state does not re-run admission or infer missing RNA.
        partial = candidate.get('partial_coding_candidate', {
            'complete_coding_candidate': False,
            'partial_coding_candidate': True,
        }.get(candidate.get('sequence_extent')))
        rows = [('Coding extent', candidate.get('sequence_extent')),
                ('Partial coding candidate', partial),
                ('Ambiguous coding interpretation', candidate.get('ambiguous_coding_candidate'))]
        rows += initiation_evidence(candidate, details=True)
        if 'occurrence_rna_support' in candidate:
            rows += _support(candidate.get('rna_support'), 'ORF candidate union support')
            rows += _support(candidate.get('occurrence_rna_support'), 'ORF occurrence support')
        elif 'rna_support' in candidate:
            rows += _support(candidate['rna_support'], 'RNA reconstruction support')
        else:
            rows += [('Candidate RNA support', None)]
        coding = candidate.get('coding_support')
        if coding is not None:
            rows += [('Coding interval fully tiled', coding.get('fully_tiled')),
                     ('Minimum coding-interval fragment depth', coding.get('minimum_fragment_depth')),
                     ('Coding-support scope', coding.get('scope'))]
            rows += _support(coding.get('single_read_span_support'), 'Single-read coding-interval span support')
        for name, label in (
                ('rna_candidate_id', 'RNA candidate identity'),
                ('model_id', 'Reference model identity'),
                ('reference_orf_source_gene_id', 'Reference ORF source gene'),
                ('sequence_id', 'RNA sequence identity'),
                ('origin', 'RNA sequence origin'),
                ('all_bases_observed', 'All coding bases observed'),
                ('sequence_status', 'RNA sequence status'),
                ('translation_table', 'Translation table'),
                ('support_scope', 'Admission support scope'),
                ('uncertainty_flags', 'Recorded uncertainties')):
            if name in candidate:
                rows.append((label, candidate[name]))
        sections.append(_section('Candidate RNA and coding evidence %d' % index, rows, SUPPORT_NOTE))
        for reference_index, reference in enumerate(candidate.get('reference_orfs', ()), 1):
            context = reference.get('reference_context', {})
            rows = [(label, reference.get(name)) for name, label in (
                ('gene_name', 'Gene'), ('protein_id', 'Protein / ORF'),
                ('reference_key', 'Reference identity'), ('source', 'Reference catalog'),
                ('protein_matches_reference', 'Protein matches reference'),
                ('start_status', 'Reference start coverage'), ('stop_status', 'Reference stop coverage'))]
            rows += [(label, context.get(name)) for name, label in (
                ('species', 'Source species'), ('strain', 'Strain'),
                ('assembly_accession', 'Assembly accession'), ('genome_build', 'Reference assembly'),
                ('annotation_name', 'Annotation'), ('annotation_version', 'Annotation version'))]
            sections.append(_section('Coding reference %d.%d' % (index, reference_index), rows,
                'Reference attribution is separate from RNA evidence in this sample.'))

    for index, (identity, evidence) in enumerate(sources, 1):
        from .isovar_antigens import SV_AUDIT_SCHEMA
        document = evidence.get('isovar_result', {})
        audit = document if document.get('schema') == SV_AUDIT_SCHEMA else None
        result = audit['reconstruction'] if audit else document
        controls = evidence.get('options', {}).get('admission', {})
        rows = [('Evidence identity', identity), ('Producer schema', document.get('schema')),
                ('Producer family', evidence.get('family')),
                ('Sample', result.get('sample_id') or result.get('provenance', {}).get('sample_id')),
                ('Input source', result.get('source') or result.get('provenance', {}).get('source')),
                ('Allow partial coding candidates', controls.get('allow_partial')),
                ('Allow ambiguous coding candidates', controls.get('allow_ambiguous')),
                ('Minimum admission fragments', controls.get('min_fragments'))]
        unambiguous = len(candidates) == 1 and len(sources) == 1
        note = '' if evidence else 'Linked source record unavailable; only its identity is retained.'
        if not unambiguous:
            note += (' ' if note else '') + (
            'Candidate-to-source pairing is not uniquely recorded. Contexts are retained '
            'separately; reference-model and RNA-path evidence are not assigned by guesswork.')
        sections.append(_section('Recorded Isovar source %d' % index, rows, note))

        # Only one unambiguous candidate/context pair can identify its reference
        # model. In merged historical metadata, retain contexts without guessing.
        if not unambiguous:
            continue
        candidate = candidates[0]
        for model in result.get('models', ()):
            if not candidate.get('model_id') or model.get('model_id') != candidate['model_id']:
                continue
            reference = model['reference']
            rows = [(label, reference.get(name)) for name, label in (
                ('orf_id', 'Reference ORF'), ('orf_type', 'Reference ORF type'),
                ('source', 'Reference catalog'), ('reference_key', 'Reference identity'),
                ('source_transcript_id', 'Reference transcript'), ('source_gene_id', 'Reference gene'))]
            for name, value in (reference.get('evidence') or {}).items():
                rows += _evidence_rows(value, 'Catalog ' + name.replace('_', ' '))
            sections.append(_section('Reference ORF evidence', rows,
                'Reference/catalog evidence is not evidence observed in this sample.'))
        rows = rna_path_rows(result, candidate, antigen.source_identifier, evidence.get('family'))
        if rows:
            sections.append(_section('Recorded RNA path evidence', rows, SUPPORT_NOTE))
        if audit:
            rows = observed_path_rows(audit, candidate)
            if rows:
                sections.append(_section('Observed RNA and modeled products', rows,
                    'Sequence differences are relative to the supplied normal products. '
                    'RNA compatibility alone cannot establish translation or tumor specificity.'))
                for record in evidence.get('initiation_assessments', ()):
                    if record['path_id'] == candidate['path_id']:
                        sections.append(initiation_section(record, 'Observed RNA path', candidate.get('coding_start')))
    return sections
