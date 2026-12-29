"""Candidate evidence and new junction queries have separate CLI policies."""

import json
from pathlib import Path

import pandas as pd
import pytest
from mhctools.base_predictor import BasePredictor
from mhctools.pred import PeptideResult, Prediction

from vaxrank.cli import entry_point as ep
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.epitope_io import load_predictions
from vaxrank.mrna import RNAConstruct
from vaxrank.native_serialization import from_native_json, to_native_json
from .input_scope_helpers import write_input_manifest


DATA = Path(__file__).parent / 'data/epitope_fixtures'
INPUTS = [('lens', str(DATA / 'lens_example.tsv')),
          ('pvacseq', str(DATA / 'pvacseq_example.tsv'))]
ALLELES = ['HLA-A*02:01', 'HLA-B*07:02']


def forbidden(*args, **kwargs):
    raise AssertionError('An unrequested prediction model was used')


class JunctionPredictor(BasePredictor):
    prediction_method_name = 'junction-test'
    predictor_version = '2.0'

    def __init__(self, alleles):
        super().__init__(alleles=alleles)
        self.calls = []

    def kind_support(self):
        return {'pMHC_presentation': {'mhc_dependence': 'single_allele'}}

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        self.calls.append(list(peptides))
        return [PeptideResult(tuple(Prediction(
            peptide=p, allele=a, kind='pMHC_presentation', value=None, score=.1,
            percentile_rank=5.0, predictor_name='junction-test', predictor_version='2.0')
            for a in self.alleles)) for p in peptides]


@pytest.fixture
def junction_factory(monkeypatch):
    built = []

    def build(args):
        model = JunctionPredictor(ep.mhc_alleles_from_args(args))
        built.append((args, model))
        return model

    monkeypatch.setattr(ep, 'mhc_binding_predictor_from_args', build)
    return built


def run_external(tmp_path, name, extra=()):
    directory = tmp_path / name
    directory.mkdir()
    manifest = write_input_manifest(tmp_path / 'inputs.json', INPUTS,
                                    reference_assembly='GRCh37')
    ep.main([
        '--input-manifest', manifest, '--output-dir', str(directory),
        '--vaccine-type', 'mrna', '--ensembl-release', '75',
        '--pdf-backend', 'weasyprint', '--no-processing-aware-annotation',
        '--mrna-antigens-per-construct', '2', '--mrna-max-constructs', '1',
        '--mrna-signal-peptide', '', '--mrna-no-mitd', '--mrna-poly-a-length', '0',
        *extra])
    return directory


def test_historical_cli_scores_unchanged_and_only_junctions_are_predicted(
        tmp_path, monkeypatch, junction_factory):
    import mhctools.cli
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    written = []
    write = ep.write_mrna_outputs

    def capture(constructs, **kwargs):
        written.extend(constructs)
        return write(constructs, **kwargs)

    monkeypatch.setattr(ep, 'write_mrna_outputs', capture)
    baseline = run_external(tmp_path, 'baseline')
    assert not junction_factory
    selected = run_external(tmp_path, 'selected', ['--mrna-junction-predictor', 'junction-test'])
    assert len(junction_factory) == 1
    args, model = junction_factory[0]
    assert args.mhc_predictor == [['junction-test']]
    assert set(model.alleles) == set(ALLELES)
    assert model.calls
    original = load_predictions(baseline / 'candidate_predictions.parquet')
    recovered = load_predictions(selected / 'candidate_predictions.parquet')
    assert [e.to_json() for e in recovered] == [e.to_json() for e in original]
    pd.testing.assert_frame_equal(pd.read_csv(baseline / 'ranked_candidates.csv'),
                                  pd.read_csv(selected / 'ranked_candidates.csv'))
    manifest = json.loads((selected / 'manifest.json').read_text())[0]
    details = manifest['elements']['junction_swap']
    assert details['enabled'] and details['policy'] == 'explicit_junction_model'
    prediction = details['prediction']
    assert prediction['alleles'] == ALLELES
    assert prediction['peptide_lengths'] == [8, 9, 10, 11]
    assert prediction['models'] == [{'predictor_name': 'junction-test',
                                     'predictor_version': '2.0', 'kind': 'pMHC_presentation'}]
    assert len(model.calls) == 1
    assert model.calls[0] == list(dict.fromkeys(
        p for q in prediction['requests'] for p in q['peptides']
    ))
    assert prediction['scored_prediction_count'] == sum(len(q['peptides']) for q in prediction['requests']) * len(ALLELES)
    # Every recorded query is a chimeric junction window, not a candidate rescore.
    from vaxrank.junction_swap import junction_kmers
    from vaxrank.vaccine_library import get_linker
    antigens = manifest['antigens']
    for request in prediction['requests']:
        assert request['junction_index'] == 0
        expected = junction_kmers(antigens[0]['aa'],
                                  get_linker(request['linker_name']).amino_acids,
                                  antigens[1]['aa'], (8, 9, 10, 11))
        assert request['peptides'] == expected
    reloaded = from_native_json(to_native_json(written[-1]), RNAConstruct)
    assert reloaded.elements['junction_swap'] == details
    assert json.loads((baseline / 'manifest.json').read_text())[0]['elements'][
        'junction_swap']['policy'] == 'none'


def test_no_junction_cli_does_not_initialize_selected_model(tmp_path, monkeypatch):
    monkeypatch.setattr(ep, 'mhc_binding_predictor_from_args', forbidden)
    directory = run_external(tmp_path, 'disabled', [
        '--mrna-junction-predictor', 'unused', '--mrna-no-optimize-linkers'])
    metadata = json.loads((directory / 'manifest.json').read_text())[0]['elements']['junction_swap']
    assert metadata == {'enabled': False, 'note': 'junction prediction disabled',
                        'prediction': None, 'policy': 'none'}


def test_explicit_optimization_without_model_fails_through_cli(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(ep, 'mhc_binding_predictor_from_args', forbidden)
    # Through the CLI this is reported as one line and a non-zero exit rather
    # than a traceback (openvax/vaxrank#457); the wording is what matters.
    with pytest.raises(SystemExit) as exit_info:
        run_external(tmp_path, 'missing-model', ['--mrna-optimize-linkers'])
    assert exit_info.value.code == 1
    assert 'requires --mrna-junction-predictor' in capsys.readouterr().err


def external_args(*extra):
    return parse_vaxrank_args(['--external-input', INPUTS[0][1], *extra])


@pytest.mark.parametrize('input_flag', ['--input-antigens', '--input-isovar'])
def test_native_sequence_inputs_require_explicit_junction_model(input_flag, junction_factory):
    args = parse_vaxrank_args([input_flag, 'source.json', '--mhc-predictor', 'random',
                               '--mhc-alleles', 'A0201'])
    assert ep.resolve_mhc_for_linker_optimizer(args) == (None, None)
    assert not junction_factory


@pytest.mark.parametrize('input_flag', ['--external-input', '--input-json-file'])
def test_report_coverage_does_not_supply_junction_genotype(input_flag, junction_factory):
    args = parse_vaxrank_args([input_flag, 'saved-input',
                               '--mrna-junction-predictor', 'junction-test'])
    args._inferred_mhc_alleles_from_lens = ALLELES
    with pytest.raises(ValueError, match='report allele coverage does not establish genotype'):
        ep.resolve_mhc_for_linker_optimizer(args)
    assert not junction_factory


@pytest.mark.parametrize('query', ['A0101', 'not-an-allele'])
def test_bad_junction_alleles_fail_before_model_load(query, junction_factory):
    args = external_args('--mrna-junction-predictor', 'junction-test',
                         '--mrna-junction-alleles', query)
    args._declared_mhc_alleles = ALLELES
    with pytest.raises(ValueError, match='outside declared genotype|invalid mhc_alleles'):
        ep.resolve_mhc_for_linker_optimizer(args)
    assert not junction_factory


def test_junction_subset_and_model_paths_are_independent(junction_factory):
    args = external_args('--external-policy', 'rescore',
                         '--mhc-predictor', 'random', '--mhc-alleles', 'B0702',
                         '--mhc-predictor-path', '/candidate/tool',
                         '--mhc-predictor-models-path', '/candidate/models',
                         '--mrna-junction-predictor', 'junction-test',
                         '--mrna-junction-alleles', 'A0201',
                         '--mrna-junction-predictor-path', '/junction/tool')
    args._declared_mhc_alleles = ALLELES
    before = vars(args).copy()
    _, alleles = ep.resolve_mhc_for_linker_optimizer(args)
    assert alleles == ALLELES[:1]
    built_args = junction_factory[0][0]
    assert built_args.mhc_predictor_path == '/junction/tool'
    assert built_args.mhc_predictor_models_path is None
    assert vars(args) == before


def test_vcf_bam_auto_mode_reuses_explicit_candidate_model(junction_factory):
    args = parse_vaxrank_args(['--vcf', 'calls.vcf', '--bam', 'rna.bam',
                               '--mhc-predictor', 'random', '--mhc-alleles', 'H2-Kb'])
    _, alleles = ep.resolve_mhc_for_linker_optimizer(args)
    assert alleles == ['H2-K*b']
    assert junction_factory[0][0].mhc_predictor == args.mhc_predictor


def test_hla_mouse_junction_query_requires_explicit_repertoire(junction_factory):
    from pyensembl import EnsemblRelease
    args = external_args('--mrna-junction-predictor', 'junction-test',
                         '--mrna-junction-alleles', 'HLA-A*02:01')
    args.genome = EnsemblRelease(93, species='mouse')
    args._input_species_scope = dict(host_taxon_id=10090)
    with pytest.raises(ValueError, match='conflicts with host_taxon_id'):
        ep.resolve_mhc_for_linker_optimizer(args)
    assert not junction_factory
    args._input_species_scope = dict(host_taxon_id=10090, mhc_species=['human'])
    assert ep.resolve_mhc_for_linker_optimizer(args)[1] == ['HLA-A*02:01']
    assert len(junction_factory) == 1


def test_offline_junction_checks_saved_host_without_a_taxon(junction_factory):
    args = external_args('--mrna-junction-predictor', 'junction-test',
                         '--mrna-junction-alleles', 'HLA-A*02:01')
    args._input_species_scope = dict(reference_assembly='GRCm38')
    with pytest.raises(ValueError, match='conflicts with host_taxon_id'):
        ep.resolve_mhc_for_linker_optimizer(args)
    assert not junction_factory


@pytest.mark.parametrize('models', [('mhcflurry', 'netmhcpan'), ('mhcflurry,netmhcpan',)])
def test_multiple_candidate_models_keep_shared_linker_in_auto_mode(
        models, monkeypatch, caplog):
    monkeypatch.setattr(ep, 'mhc_binding_predictor_from_args', forbidden)
    args = parse_vaxrank_args(['--vcf', 'calls.vcf', '--bam', 'rna.bam',
                               '--mhc-predictor', *models, '--mhc-alleles', 'A0201'])
    before = vars(args).copy()
    with caplog.at_level('INFO'):
        assert ep.resolve_mhc_for_linker_optimizer(args) == (None, None)
    assert 'multiple candidate predictors' in caplog.text
    assert vars(args) == before


@pytest.mark.parametrize('options', [
    ['--mrna-optimize-linkers'], ['--mrna-junction-alleles', 'A0201']])
def test_explicit_junction_request_with_multiple_candidates_requires_model(
        options, junction_factory):
    args = parse_vaxrank_args(['--vcf', 'calls.vcf', '--bam', 'rna.bam',
                               '--mhc-predictor', 'mhcflurry', 'netmhcpan',
                               '--mhc-alleles', 'A0201', *options])
    with pytest.raises(ValueError, match='requires --mrna-junction-predictor'):
        ep.resolve_mhc_for_linker_optimizer(args)
    assert not junction_factory


def test_multiple_candidate_models_accept_independent_junction_override(junction_factory):
    args = parse_vaxrank_args(['--vcf', 'calls.vcf', '--bam', 'rna.bam',
                               '--mhc-predictor', 'mhcflurry', 'netmhcpan',
                               '--mhc-alleles', 'A0201',
                               '--mrna-junction-predictor', 'junction-test'])
    _, alleles = ep.resolve_mhc_for_linker_optimizer(args)
    assert alleles == ALLELES[:1]
    assert junction_factory[0][0].mhc_predictor == [['junction-test']]
    assert args.mhc_predictor == [['mhcflurry'], ['netmhcpan']]


def test_osteosarc_vcf_bam_with_multiple_models_emits_default_reports(tmp_path, monkeypatch):
    """Original same-sample RNA exercises the CLI; random scores test plumbing only."""
    import random
    import socket
    import pysam
    from mhctools import RandomBindingPredictor
    from mhctools.cli import mhc_predictors
    from varcode import load_vcf
    from orfdata import ReferenceContext
    from vaxrank.testdata.sid import sid_reads, sid_variants
    from .osteosarc_selection_helpers import DATA as SID_DATA, load_selection_inputs

    def no_network(*args, **kwargs):
        raise AssertionError('Offline fixture attempted a network connection')

    monkeypatch.setattr(socket.socket, 'connect', no_network)
    monkeypatch.setattr(socket, 'create_connection', no_network)
    monkeypatch.setattr(ep, 'mhc_binding_predictor_from_args', forbidden)
    monkeypatch.setenv('VAXRANK_REF_PEPTIDES_DIR', str(tmp_path / 'kmers'))
    model_calls = []

    class OtherRandomPredictor(RandomBindingPredictor):
        def predict_peptides(self, peptides):
            model_calls.append(list(peptides))
            predictions = super().predict_peptides(peptides)
            for prediction in predictions:
                prediction.prediction_method_name = 'other-random'
            return predictions

    monkeypatch.setitem(mhc_predictors, 'other-random', OtherRandomPredictor)
    config = tmp_path / 'config.yaml'
    config.write_text('epitopes:\n  default_methods:\n    pMHC_affinity: random\n')
    genome, cases, _ = load_selection_inputs(tmp_path / 'reference')
    context = tmp_path / 'reference-context.json'
    context.write_text(json.dumps(ReferenceContext(
        9606, 'human', genome.reference_name, genome.annotation_name,
        str(genome.annotation_version)).to_dict()))
    ids = ['DYNC1H1-chr14-101980529', 'EXOC4-chr7-133274996']
    subsets = [sid_reads('osteosarc/selection_validation/isovar/' + cases[v]['bam'])
               for v in ids]
    # Both cohorts come from the same original BAM, not separate observations.
    assert len({s.receipt['cohort']['source'] for s in subsets}) == 1
    bam = tmp_path / 'rna.bam'
    pysam.merge('-o', str(bam), *[str(SID_DATA / 'isovar' / cases[v]['bam']) for v in ids])
    pysam.index(str(bam))
    vcf = tmp_path / 'calls.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n##reference=GRCh38\n'
                   '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' + ''.join(
                       '%s\t%d\t.\t%s\t%s\t.\tPASS\t.\n' % v.allele
                       for v in sid_variants(ids)))
    # Supply the fixture's isolated, partial Ensembl reference to the real VCF reader.
    loads = []

    def load_fixture(args):
        loads.append(args.vcf)
        return load_vcf(str(vcf), genome=genome)

    monkeypatch.setattr('varcode.cli.variant_collection_from_args', load_fixture)
    output = tmp_path / 'vaccines'
    output.mkdir()
    state = random.getstate()
    random.seed(0)
    try:
        ep.main([
            '--vcf', str(vcf), '--bam', str(bam),
            '--mhc-predictor', 'random', 'other-random', '--mhc-alleles', 'HLA-B*27:05',
            '--config', str(config),
            '--vaccine-peptide-length', '25', '--min-epitope-score', '0',
            '--no-processing-aware-annotation', '--reference-context', str(context),
            '--mrna-antigens-per-construct', '2', '--mrna-max-constructs', '1',
            '--mrna-signal-peptide', '', '--mrna-no-mitd',
            '--pdf-backend', 'weasyprint', '--output-dir', str(output)])
    finally:
        random.setstate(state)
    assert loads == [[str(vcf)]]
    assert model_calls
    for modality in ['peptide', 'mrna']:
        assert json.loads((output / modality / 'manifest.json').read_text())
        assert not (output / modality / 'vaccine_report.pdf').exists()
        assert not (output / modality / 'vaccine_report.txt').exists()
    assert (output / 'vaccine_report.pdf').stat().st_size > 0
    report = (output / 'vaccine_report.txt').read_text()
    assert 'Emitted products' in report and 'Candidate ranking' in report
    assert 'Candidate window details' not in report
    construct, = json.loads((output / 'mrna/manifest.json').read_text())
    assert len(construct['antigens']) == 2
    assert construct['elements']['junction_swap'] == {
        'enabled': False, 'note': 'junction prediction disabled',
        'prediction': None, 'policy': 'none'}


@pytest.mark.parametrize('input_flag', ['--external-input', '--input-json-file'])
def test_explicit_junction_model_uses_public_mhctools_factory(input_flag):
    args = parse_vaxrank_args([input_flag, 'saved-input',
                               '--mrna-junction-predictor', 'random',
                               '--mrna-junction-alleles', 'A0201'])
    predictor, alleles = ep.resolve_mhc_for_linker_optimizer(args)
    assert predictor.alleles == alleles == ALLELES[:1]
    predictions = [p for r in predictor.predict(['SIINFEKLA']) for p in r.preds]
    assert predictions and all(p.allele == ALLELES[0] for p in predictions)


def test_yaml_and_cli_precedence_for_junction_policy(tmp_path, junction_factory):
    config = tmp_path / 'policy.yaml'
    config.write_text('mrna:\n  optimize_linkers: true\n'
                      '  junction_predictor: junction-test\n  junction_alleles: A0201\n')
    args = external_args('--config', str(config))
    _, alleles = ep.resolve_mhc_for_linker_optimizer(args)
    assert alleles == ALLELES[:1]
    args = external_args('--config', str(config), '--mrna-no-optimize-linkers')
    assert ep.resolve_mhc_for_linker_optimizer(args) == (None, None)
    assert len(junction_factory) == 1
    config.write_text(config.read_text().replace('optimize_linkers: true',
                                                'optimize_linkers: false'))
    assert ep.resolve_mhc_for_linker_optimizer(external_args('--config', str(config))) == (None, None)
    assert len(junction_factory) == 1
    args = external_args('--config', str(config), '--mrna-optimize-linkers')
    assert ep.resolve_mhc_for_linker_optimizer(args)[1] == ALLELES[:1]
    assert len(junction_factory) == 2
