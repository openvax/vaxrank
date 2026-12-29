"""Table flags and replay bundles have the same meaning across input routes."""

import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import pandas as pd
import pytest

from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.peptide import PeptideConstructConfig
from vaxrank.report import make_csv_report, new_columns
from vaxrank.selection_policy import record_construct_configuration

from .test_assembly_antigens import candidate
from .test_epitope_dataset import forbidden

DATA = Path(__file__).parent / 'data/epitope_fixtures'


def test_candidate_table_preserves_sources_and_empty_mutation_fields(tmp_path):
    ranked = [candidate(0), candidate(1, prefix='GGG'), candidate(2, 'GILGFVFTL')]
    csv, xlsx = tmp_path / 'candidates.csv', tmp_path / 'candidates.xlsx'
    make_csv_report(ranked, csv_report_path=csv, excel_report_path=xlsx)
    frame = pd.read_csv(csv)
    pd.testing.assert_frame_equal(frame, pd.read_excel(xlsx, sheet_name='All'), check_dtype=False)
    assert list(frame) == list(new_columns())
    assert list(frame.source_rank) == [1, 2, 3] and set(frame.window_rank) == {1}
    assert frame.chr.isna().all() and frame.expression_score.isna().all()
    assert frame.mutation_start.isna().all()
    assert [json.loads(x) for x in frame.gene_ids] == [['gene-0'], ['gene-1'], ['gene-2']]
    assert list(frame.amino_acids) == [peptides[0].amino_acids for _, peptides in ranked]
    assert frame.source_identifier.nunique() == 3
    assert len(pd.ExcelFile(xlsx).sheet_names) == 4


@pytest.mark.parametrize('flag,filename', [('--external-input', 'lens_example.tsv'),
                                           ('--external-input', 'pvacseq_example.tsv')])
def test_cli_rank_tables_have_parity_with_native_reload(tmp_path, monkeypatch, flag, filename):
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    native = tmp_path / 'native.tsv'
    frames = []
    for label, inputs in [('source', [flag, str(DATA / filename)]),
                          ('native', ['--external-input', str(native)])]:
        csv, xlsx, predictions = [tmp_path / (label + suffix) for suffix in ('.csv', '.xlsx', '-predictions.csv')]
        run_cli(inputs + ['--output-csv', str(csv), '--output-xlsx-report', str(xlsx),
                         '--output-neoepitope-report', str(predictions), '--no-processing-aware-annotation']
                + (['--output-epitopes', str(native)] if label == 'source' else []))
        frame = pd.read_csv(csv)
        pd.testing.assert_frame_equal(frame, pd.read_excel(xlsx, sheet_name='All'), check_dtype=False)
        assert list(frame) == list(new_columns()) and not frame.empty
        evidence = pd.read_csv(predictions)
        assert 'Prediction identity' in evidence and 'vaxrank_score' in evidence
        assert 'source_kind' not in evidence
        frames.append(frame)
    pd.testing.assert_frame_equal(*frames)


def test_successful_empty_native_writes_requested_table_schemas(tmp_path, monkeypatch):
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    native = tmp_path / 'empty.tsv'
    EpitopeDataset.from_predictions(()).save(native)
    csv, xlsx, predictions = [tmp_path / n for n in ('rank.csv', 'rank.xlsx', 'predictions.csv')]
    run_cli(['--external-input', str(native), '--output-csv', str(csv),
             '--output-xlsx-report', str(xlsx), '--output-neoepitope-report', str(predictions),
             '--no-processing-aware-annotation'])
    assert pd.read_csv(csv).empty and pd.read_excel(xlsx).empty
    assert list(pd.read_csv(csv)) == list(pd.read_excel(xlsx)) == list(new_columns())
    assert pd.read_csv(predictions).empty and 'vaxrank_score' in pd.read_csv(predictions)


def test_native_bundle_replays_without_optional_policy_exports(tmp_path, monkeypatch):
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    monkeypatch.setattr('vaxrank.cli.entry_point.make_pdf_report', lambda **kwargs: None)
    first, second, policy = [tmp_path / p for p in ('first', 'second', 'policy')]
    run_cli(['--external-input', str(DATA / 'lens_example.tsv'), '--config', 'builtin:lens-v1',
             '--output-dir', str(first), '--vaccine-type', 'peptide', '--output-policy-dir', str(policy),
             '--no-processing-aware-annotation'])
    native = first / 'candidate_predictions.parquet'
    saved = EpitopeDataset.load(native)
    assert saved.policy_evaluations and saved.provenance
    assert (policy / 'selection_policy.json').is_file()
    assert list((policy / 'policy_evidence').glob('*-decisions.tsv'))
    assert not (first / 'input_provenance.json').exists()
    assert not (first / 'selection_policy.json').exists()
    assert not (first / 'ranked_vaccine_peptides.json').exists()
    assert not Path(str(native) + '.policy').exists()
    shutil.rmtree(policy)
    run_cli(['--external-input', str(native), '--output-dir', str(second),
             '--no-processing-aware-annotation'])
    assert (first / 'vaccine.fasta').read_bytes() == (second / 'vaccine.fasta').read_bytes()
    restored = EpitopeDataset.load(second / 'candidate_predictions.parquet')
    assert restored.provenance == saved.provenance and restored.policy_evaluations
    assert restored.selection['construct_assembly'] == saved.selection['construct_assembly']


def test_construct_configuration_never_reads_a_stale_output_file(tmp_path):
    path = tmp_path / 'selection_policy.json'
    content = '{"effective_constructs": {"unrelated": true}}'
    path.write_text(content)
    record_construct_configuration(SimpleNamespace(output_policy_dir=str(tmp_path)), 'peptide',
                                   PeptideConstructConfig())
    assert path.read_text() == content


def test_conflicting_output_paths_fail_before_loading_input(tmp_path):
    path = tmp_path / 'same.csv'
    with pytest.raises(ValueError, match='different output files'):
        run_cli(['--external-input', str(tmp_path / 'missing.tsv'),
                 '--output-csv', str(path), '--output-neoepitope-report', str(path)])


def test_output_path_collisions_with_derived_bundles_and_inputs_fail_fast(tmp_path):
    """Writers cannot silently clobber derived bundle files, policy exports, or inputs (#1162)."""
    lens_copy = tmp_path / 'lens_copy.tsv'
    original_bytes = (DATA / 'lens_example.tsv').read_bytes()
    lens_copy.write_bytes(original_bytes)
    lens_alias = tmp_path / 'lens_alias.tsv'
    lens_alias.symlink_to(lens_copy)

    # 1. Explicit CSV colliding with peptide writer's order_form.csv (even with --force-overwrite)
    out_single = tmp_path / 'out_single'
    with pytest.raises(ValueError, match=r'--output-csv.*order_form\.csv.*different output files'):
        run_cli([
            '--external-input', str(lens_copy),
            '--output-dir', str(out_single),
            '--vaccine-type', 'peptide',
            '--output-csv', str(out_single / 'order_form.csv'),
            '--force-overwrite',
            '--no-processing-aware-annotation',
            '--log-path', str(tmp_path / 'case1.log'),
        ])
    assert not out_single.exists()
    assert not (tmp_path / 'case1.log').exists()

    # 2. Multi-modality derived destination collision (mrna/manifest.json)
    out_multi = tmp_path / 'out_multi'
    with pytest.raises(ValueError, match=r'--output-json-file.*mrna/manifest\.json.*different output files'):
        run_cli([
            '--external-input', str(lens_copy),
            '--output-dir', str(out_multi),
            '--vaccine-type', 'peptide', 'mrna',
            '--output-json-file', str(out_multi / 'mrna' / 'manifest.json'),
            '--force-overwrite',
            '--no-processing-aware-annotation',
            '--log-path', str(tmp_path / 'case2.log'),
        ])
    assert not out_multi.exists()

    # 3. --output-policy-dir selection_policy.json collision
    policy_dir = tmp_path / 'policy'
    with pytest.raises(ValueError, match=r'--output-json-file.*selection_policy\.json.*different output files'):
        run_cli([
            '--external-input', str(lens_copy),
            '--output-policy-dir', str(policy_dir),
            '--output-json-file', str(policy_dir / 'selection_policy.json'),
            '--no-processing-aware-annotation',
            '--log-path', str(tmp_path / 'case3.log'),
        ])
    assert not policy_dir.exists()

    # 4. Output colliding with local input via direct path, format= prefix, and symlink alias
    for ext_arg, out_arg in (
        (str(lens_copy), str(lens_copy)),
        (f'lens={lens_copy}', str(lens_alias)),
        (str(lens_alias), str(lens_copy)),
    ):
        with pytest.raises(ValueError, match=r'--output-csv.*must not overwrite input.*--external-input'):
            run_cli([
                '--external-input', ext_arg,
                '--output-csv', out_arg,
                '--force-overwrite',
                '--no-processing-aware-annotation',
                '--log-path', str(tmp_path / 'case4.log'),
            ])
        assert lens_copy.read_bytes() == original_bytes
        assert not (tmp_path / 'case4.log').exists()

    # 5. --log-path colliding with input file must fail before opening the log
    with pytest.raises(ValueError, match=r'--log-path.*must not overwrite input.*--external-input'):
        run_cli([
            '--external-input', str(lens_copy),
            '--output-csv', str(tmp_path / 'ok.csv'),
            '--log-path', str(lens_alias),
            '--no-processing-aware-annotation',
        ])
    assert lens_copy.read_bytes() == original_bytes


def test_legacy_json_export_and_replay_roundtrip(tmp_path, monkeypatch):
    """Exported legacy JSON replays cleanly via --input-json-file (#1163)."""
    import serializable

    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    ranked_json = tmp_path / 'ranked.json'
    first_csv = tmp_path / 'first.csv'
    replay_csv = tmp_path / 'replay.csv'
    replay_pred = tmp_path / 'replay_predictions.csv'
    limited_csv = tmp_path / 'limited.csv'

    run_cli([
        '--external-input', str(DATA / 'lens_example.tsv'),
        '--output-json-file', str(ranked_json),
        '--output-csv', str(first_csv),
        '--no-processing-aware-annotation',
        '--log-path', str(tmp_path / 'first.log'),
    ])
    assert ranked_json.is_file()
    raw_json = json.loads(ranked_json.read_text())
    assert not any(k.startswith('_') for k in raw_json.get('args', {}))

    # Replay into ranked CSV and prediction report
    run_cli([
        '--input-json-file', str(ranked_json),
        '--output-csv', str(replay_csv),
        '--output-neoepitope-report', str(replay_pred),
        '--no-processing-aware-annotation',
        '--log-path', str(tmp_path / 'replay.log'),
    ])
    first_df = pd.read_csv(first_csv)
    replay_df = pd.read_csv(replay_csv)
    assert list(replay_df['source_identifier']) == list(first_df['source_identifier'])
    assert list(replay_df['amino_acids']) == list(first_df['amino_acids'])
    assert replay_pred.is_file()
    assert not pd.read_csv(replay_pred).empty

    # Replay with --max-sources 1 limits ranked sources without needing design args
    run_cli([
        '--input-json-file', str(ranked_json),
        '--max-sources', '1',
        '--output-csv', str(limited_csv),
        '--no-processing-aware-annotation',
        '--log-path', str(tmp_path / 'limited.log'),
    ])
    limited_df = pd.read_csv(limited_csv)
    assert len(limited_df) == 1
    assert list(limited_df['source_identifier']) == list(first_df['source_identifier'][:1])

    # Older legacy JSON file lacking newer config/args fields still replays cleanly
    older_data = serializable.from_json(ranked_json.read_text())
    older_data['args'] = {'vcf': ['old.vcf'], 'output_patient_id': 'LEGACY-PT'}
    older_json = tmp_path / 'older.json'
    older_json.write_text(serializable.to_json(older_data))
    older_csv = tmp_path / 'older.csv'
    run_cli([
        '--input-json-file', str(older_json),
        '--output-csv', str(older_csv),
        '--no-processing-aware-annotation',
        '--log-path', str(tmp_path / 'older.log'),
    ])
    older_df = pd.read_csv(older_csv)
    assert list(older_df['source_identifier']) == list(first_df['source_identifier'])
