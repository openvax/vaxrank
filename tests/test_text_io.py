"""Delimiter detection for tabular inputs (#1302)."""

import gzip

import pytest

from vaxrank.epitope_dataset import read_table
from vaxrank.text_io import native_table_separator


@pytest.mark.parametrize("name", ["out.tsv", "out.TSV", "out.tsv.gz", "out.TSV.GZ"])
def test_missing_tsv_files_are_tab_delimited(tmp_path, name):
    assert native_table_separator(tmp_path / "missing" / name) == "\t"


@pytest.mark.parametrize("name, header, expected", [
    ("table.txt", "peptide\tallele\tvalue\n", "\t"),
    # Commas inside a column name do not make a tab-separated header CSV.
    ("table.txt", "peptide\talleles (A,B,C)\tvalue\n", "\t"),
    ("table.txt", "peptide,allele,value\n", ","),
    ("table.txt", "peptide\n", ","),
    ("quant.sf", "Name\tLength\tTPM\n", "\t"),
    ("quant.sf", "Name\n", "\t"),
    ("rsem.genes.results", "gene_id,TPM\n", ","),
    ("table.csv", "peptide,allele\n", ","),
])
def test_separator_follows_the_header(tmp_path, name, header, expected):
    path = tmp_path / name
    path.write_text("# comment, with commas\n" + header)
    assert native_table_separator(path) == expected
    assert native_table_separator(path, header) == expected
    compressed = tmp_path / (name + ".gz")
    compressed.write_bytes(gzip.compress(path.read_bytes()))
    assert native_table_separator(compressed) == expected


def test_legacy_csv_text_in_a_tsv_gz_is_still_recognized(tmp_path):
    path = tmp_path / "legacy.tsv.gz"
    path.write_bytes(gzip.compress(b"peptide,allele,value\n"))
    assert native_table_separator(path) == ","


def test_missing_file_without_a_tsv_name_still_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        native_table_separator(tmp_path / "missing.txt")


def test_csv_header_containing_a_tab_stays_comma_delimited():
    assert native_table_separator("table.csv", 'peptide,"a\tb",value\n') == ","


def test_read_table_splits_the_columns_of_a_tab_separated_txt(tmp_path):
    columns = ["peptide", "allele", "kind", "value"]
    row = ["SIINFEKL", "HLA-A*02:01", "pMHC_affinity", "15.0"]
    path = tmp_path / "predictions.txt"
    path.write_text("\t".join(columns) + "\n" + "\t".join(row) + "\n")
    df = read_table(path).df
    assert set(columns) <= set(df.columns)
    assert df["peptide"].tolist() == ["SIINFEKL"]
