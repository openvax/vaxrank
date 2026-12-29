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

"""Tests for DNA VAF extraction from varcode VCF metadata."""

from types import SimpleNamespace

from vaxrank.vaf import extract_dna_vaf_by_variant


def _stub_collection(metadata_by_source):
    return SimpleNamespace(source_to_metadata_dict=metadata_by_source)


def _entry(sample_info, alt_allele_index=0):
    return {
        'id': '.',
        'qual': None,
        'filter': 'PASS',
        'info': {},
        'sample_info': sample_info,
        'alt_allele_index': alt_allele_index,
    }


def test_dna_vaf_prefers_af_field():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOR': {'AF': 0.42, 'AD': [10, 5]}})}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert out[v] == 0.42


def test_dna_vaf_falls_back_to_ad():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOR': {'AD': [70, 30]}})}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert abs(out[v] - 0.30) < 1e-9


def test_dna_vaf_uses_alt_allele_index():
    v = object()
    sample = {'TUMOR': {'AD': [60, 20, 20]}}
    coll = _stub_collection({'a.vcf': {v: _entry(sample, alt_allele_index=1)}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert abs(out[v] - 0.20) < 1e-9


def test_dna_vaf_auto_picks_single_sample():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'ONLY': {'AF': 0.1}})}})
    out = extract_dna_vaf_by_variant(coll)
    assert out[v] == 0.1


def test_dna_vaf_skips_multi_sample_without_name():
    v = object()
    sample = {'TUMOR': {'AF': 0.4}, 'NORMAL': {'AF': 0.0}}
    coll = _stub_collection({'a.vcf': {v: _entry(sample)}})
    out = extract_dna_vaf_by_variant(coll)
    assert v not in out


def test_dna_vaf_skips_when_neither_af_nor_ad():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOR': {'GT': '0/1'}})}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert v not in out


def test_dna_vaf_handles_af_as_list():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOR': {'AF': [0.25]}})}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert out[v] == 0.25


def test_dna_vaf_af_uses_alt_allele_index():
    # FORMAT/AF is one value per ALT allele on multiallelic records.
    # A variant split from the second ALT must read the second entry,
    # not always entry [0]. Regression for the bug where _parse_af
    # always took value[0].
    v = object()
    sample = {'TUMOR': {'AF': [0.1, 0.4]}}
    coll = _stub_collection({'a.vcf': {v: _entry(sample, alt_allele_index=1)}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert out[v] == 0.4


def test_dna_vaf_af_index_out_of_range_falls_back_to_ad():
    # If AF doesn't have an entry for this alt_allele_index but AD does,
    # fall back to AD rather than mis-reporting the wrong allele's VAF.
    v = object()
    sample = {'TUMOR': {'AF': [0.1], 'AD': [60, 20, 20]}}
    coll = _stub_collection({'a.vcf': {v: _entry(sample, alt_allele_index=1)}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert abs(out[v] - 0.20) < 1e-9


def test_dna_vaf_empty_collection():
    coll = SimpleNamespace(source_to_metadata_dict={})
    assert extract_dna_vaf_by_variant(coll) == {}


def test_dna_vaf_zero_depth_returns_none():
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOR': {'AD': [0, 0]}})}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert v not in out


def test_dna_vaf_warns_when_tumor_sample_name_unmatched(caplog):
    # User typo: VCF FORMAT has 'TUMOUR' but --tumor-sample-name was
    # 'TUMOR'. Before the guard, dict.get() returned None silently and
    # every variant dropped out without a hint.
    import logging
    v = object()
    coll = _stub_collection({'a.vcf': {v: _entry({'TUMOUR': {'AF': 0.4}})}})
    with caplog.at_level(logging.WARNING):
        out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert v not in out
    assert any('TUMOR' in rec.message and 'TUMOUR' in rec.message
               for rec in caplog.records), \
        "Expected a warning that 'TUMOR' didn't match and listed 'TUMOUR'"


def test_dna_vaf_ad_with_none_entry_returns_none():
    # AD=[ref, None, alt2] would, with the prior `[x for x in v if x is
    # not None]` filter, shift indices and silently report the wrong
    # allele's VAF. The entry must be rejected instead.
    v = object()
    sample = {'TUMOR': {'AD': [50, None, 30]}}
    coll = _stub_collection({'a.vcf': {v: _entry(sample, alt_allele_index=1)}})
    out = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert v not in out


def test_dna_vaf_and_depths_support_sv_format_vaf_dv_dr_and_info_fallbacks():
    """SV FORMAT/VAF, FORMAT/DV+DR, and INFO/AF+VAF are extracted cleanly (#1391)."""
    from vaxrank.vaf import extract_dna_allele_depths_by_variant

    v_vaf = object()
    v_dv_dr = object()
    v_info = object()
    v_info_only = object()
    coll = _stub_collection({
        'sv.vcf': {
            v_vaf: _entry({'TUMOR': {'VAF': 0.37, 'DV': 11, 'DR': 19}}),
            v_dv_dr: _entry({'TUMOR': {'DV': 12, 'DR': 28}}),
            v_info: {
                'id': '.', 'qual': None, 'filter': 'PASS',
                'info': {'VAF': 0.45},
                'sample_info': {'TUMOR': {'GT': '0/1'}},
                'alt_allele_index': 0,
            },
            v_info_only: {
                'id': '.', 'qual': None, 'filter': 'PASS',
                'info': {'AF': [0.22]},
                'sample_info': {},
                'alt_allele_index': 0,
            },
        }
    })
    vafs = extract_dna_vaf_by_variant(coll, tumor_sample_name='TUMOR')
    assert abs(vafs[v_vaf] - 0.37) < 1e-9
    assert abs(vafs[v_dv_dr] - 0.30) < 1e-9
    assert abs(vafs[v_info] - 0.45) < 1e-9
    assert abs(vafs[v_info_only] - 0.22) < 1e-9

    depths = extract_dna_allele_depths_by_variant(coll, tumor_sample_name='TUMOR')
    assert depths[v_vaf].alt_reads == 11
    assert depths[v_vaf].ref_reads == 19
    assert depths[v_vaf].total_depth == 30
    assert abs(depths[v_vaf].vaf - 0.37) < 1e-9
    assert depths[v_vaf].depth_source == 'FORMAT:DV/DR'
    assert depths[v_vaf].status == 'measured'

    assert depths[v_dv_dr].alt_reads == 12
    assert depths[v_dv_dr].ref_reads == 28
    assert depths[v_dv_dr].total_depth == 40
    assert abs(depths[v_dv_dr].vaf - 0.30) < 1e-9
    assert depths[v_dv_dr].depth_source == 'FORMAT:DV/DR'
