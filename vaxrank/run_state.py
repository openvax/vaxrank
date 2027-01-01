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

"""Explicit per-run state and Python-only ranking/replay entry points."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from .modalities import resolve_vaccine_types


@dataclass
class RunState:
    """Mutable per-run execution state kept separate from CLI arguments.

    Every CLI or Python run owns its own :class:`RunState` instance so
    selection, replay, prediction inventory, and export never mutate
    ``argparse.Namespace`` with private attributes or share state across runs.
    """

    dataset: Any = None
    construct_assembly: dict[str, Any] | None = None
    construct_policy: dict[str, Any] | None = None
    assembly_input_snapshot: Any = None
    saved_modality_config: dict[str, dict[str, Any]] = field(default_factory=dict)
    saved_construct_config: dict[str, Any] | None = None
    inherited_modality_config: dict[str, dict[str, Any]] = field(default_factory=dict)
    inherited_source_limit: int | None = None
    external_vaccine_overrides: Any = None
    input_species_scope: dict[str, Any] = field(default_factory=dict)
    candidate_prediction_mode: str | None = None
    candidate_model_runs: list[dict[str, Any]] = field(default_factory=list)
    prediction_models_cache: dict[Any, list[Any]] = field(default_factory=dict)
    effective_epitope_configuration: dict[str, Any] = field(default_factory=dict)
    recorded_prediction_configuration: dict[str, Any] = field(default_factory=dict)
    effective_prediction_configuration: dict[str, Any] = field(default_factory=dict)
    junction_replayed: bool = False
    declared_mhc_alleles: tuple[str, ...] | list[str] | None = None
    inferred_mhc_alleles: list[str] = field(default_factory=list)
    masked_mhc_alleles: list[str] = field(default_factory=list)
    proxy_expression_summary: dict[str, Any] | None = None
    dna_vaf_by_variant: dict[Any, Any] | None = None
    dna_allele_depths_by_variant: dict[Any, Any] = field(default_factory=dict)
    detected_dna_mhc_apm_bundle: Any = None
    dna_annotation: Any = None
    phase_refined_annotation: Any = None
    isovar_candidate_set: Any = None
    topiary_result: Any = None
    upstream_exports: dict[str, Path] = field(default_factory=dict)
    upstream_stage_status: dict[str, str] = field(default_factory=dict)

    def provenance_arguments(self) -> dict[str, Any]:
        """Return non-empty resolved scope fields for human-readable reports."""
        rows: dict[str, Any] = {}
        if self.declared_mhc_alleles:
            rows["_declared_mhc_alleles"] = list(self.declared_mhc_alleles)
        if self.inferred_mhc_alleles:
            rows["_inferred_mhc_alleles_from_lens"] = list(self.inferred_mhc_alleles)
        if self.input_species_scope:
            rows["_input_species_scope"] = dict(self.input_species_scope)
        return rows


def sync_selected_candidate_counts(patient_info, ranked):
    """Synchronize selected-candidate counts on *patient_info* with *ranked*."""
    if patient_info is None:
        return
    selected_count = sum(bool(peptides) for _, peptides in ranked)
    patient_info.num_variants_with_vaccine_peptides = selected_count
    if isinstance(getattr(patient_info, 'antigen_summary', None), dict):
        patient_info.antigen_summary = {
            **patient_info.antigen_summary,
            'ranked_sources': selected_count,
        }


@dataclass
class RankedRun:
    """Explicit result of loading and ranking direct, external, or saved evidence.

    Carries the ranked candidates, native :class:`~vaxrank.EpitopeDataset`,
    patient summary, resolved configurations, and isolated :class:`RunState`
    in one typed return object.
    """

    ranked: list[tuple[Any, list[Any]]]
    dataset: Any
    patient_info: Any
    report_df: Any = None
    predictions: Any = ()
    dna_vaf_by_variant: dict[Any, Any] = field(default_factory=dict)
    epitope_config: Any = None
    vaccine_config: Any = None
    manufacturability_config: Any = None
    state: RunState = field(default_factory=RunState)
    report_metadata: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def from_report_json(cls, path: str | Path, *, max_sources: int | None = None) -> RankedRun:
        """Read saved rankings without creating missing native evidence.

        Parameters
        ----------
        path : str or pathlib.Path
            A ranked report written by Vaxrank, optionally gzip compressed.
        max_sources : int, optional
            Retain this many nonempty sources in saved order after validation.

        Returns
        -------
        RankedRun
            Saved rankings and patient metadata. The dataset and complete
            predictions are unavailable. Individual windows can still carry
            saved predictions for the per-allele report.
        """
        import serializable

        from .allele_validation import validate_peptide_alleles
        from .text_io import open_text_auto

        with open_text_auto(path) as stream:
            data = serializable.from_json(stream.read())
        if not isinstance(data, dict) or not isinstance(data.get("variants"), (list, tuple)):
            raise ValueError(f"{path}: expected a ranked JSON report with a variants list")
        ranked = list(data.pop("variants"))
        for i, (_, windows) in enumerate(ranked, 1):
            for j, window in enumerate(windows, 1):
                for epitope in window.epitopes:
                    validate_peptide_alleles(epitope, f"{path}, variant {i}, vaccine peptide {j}")
        if max_sources is not None:
            if isinstance(max_sources, bool) or not isinstance(max_sources, int) or max_sources < 0:
                raise ValueError(f"--max-sources must be a non-negative integer, got {max_sources!r}")
            ranked = [(source, windows) for source, windows in ranked if windows][:max_sources]
        if "patient_info" not in data:
            raise ValueError(f"{path}: missing patient_info in ranked JSON report")
        patient = data.pop("patient_info")
        sync_selected_candidate_counts(patient, ranked)
        return cls(
            ranked=ranked, patient_info=patient, dataset=None, predictions=None,
            dna_vaf_by_variant=data.pop("dna_vaf_by_variant", {}) or {},
            report_metadata=data,
        )

    def report_data(self, default_args: dict[str, Any]) -> dict[str, Any]:
        """Return report fields with saved arguments when available.

        Parameters
        ----------
        default_args : dict
            Current public arguments for runs without saved report settings.

        Returns
        -------
        dict
            Current ranking, patient metadata and arguments for report writers.
        """
        return dict(self.report_metadata, variants=self.ranked, patient_info=self.patient_info,
                    args=self.report_metadata.get('args', default_args), dna_vaf_by_variant=self.dna_vaf_by_variant)

    def restore_products(
        self,
        modality: str,
        options: Any,
        context: dict[str, Any] | None = None,
    ) -> list[Any] | None:
        """Restore saved construct products for *modality* if the design matches."""
        from .construct_replay import restore_products

        return restore_products(
            None,
            self.ranked,
            modality,
            options,
            context=context,
            state=self.state,
        )


def _normalize_input_specs(
    inputs: str | Path | Sequence[str | Path | tuple[str, str | Path]],
) -> list[str]:
    if isinstance(inputs, (str, Path)):
        raw_items: Iterable[Any] = [inputs]
    else:
        raw_items = inputs
    specs: list[str] = []
    for item in raw_items:
        if isinstance(item, tuple) and len(item) == 2:
            fmt, path = item
            specs.append(f"{fmt}={path}")
        else:
            specs.append(str(item))
    return specs


def rank_inputs(
    inputs: str | Path | Sequence[str | Path | tuple[str, str | Path]] = (),
    *,
    manifest: str | Path | None = None,
    fusions: Sequence[str | Path] = (),
    antigens: Sequence[str | Path] = (),
    isovar_inputs: Sequence[str | Path] = (),
    gene_expression: str | Path | None = None,
    genome: Any = None,
    alleles: Sequence[str] | None = None,
    prediction_policy: str = "keep",
    epitope_config: Any = None,
    vaccine_config: Any = None,
    manufacturability_config: Any = None,
    vaccine_types: Sequence[str] | str | None = None,
    max_sources: int | None = None,
    patient_id: str = "",
    config: str | Path | list[str] | None = None,
    duplicate_candidates: str | None = None,
    output_dir: str | Path | None = None,
    output_epitopes: str | Path | None = None,
    output_policy_dir: str | Path | None = None,
    direct_runner: Any = None,
) -> RankedRun:
    """Import, rank, or replay antigen/epitope inputs from Python without ``argparse``.

    Parameters
    ----------
    inputs : str, Path, or sequence of path or (format, path)
        External prediction tables, saved native ``candidate_predictions.parquet``
        or legacy ``candidate_predictions.tsv`` datasets, LENS/pVACseq/Topiary/Exacto
        reports, or auto-detected files.
    manifest : str or Path, optional
        Optional input manifest path.
    fusions : sequence of str or Path, optional
        Optional RNA fusion input paths.
    antigens : sequence of str or Path, optional
        Optional native ``AntigenDataset`` JSON paths.
    isovar_inputs : sequence of str or Path, optional
        Optional saved Isovar JSON / ``RNACandidateSet`` paths.
    gene_expression : str or Path, optional
        Optional bulk or CTA gene expression table.
    genome : pyensembl.Genome, optional
        Optional host reference genome.
    alleles : sequence of str, optional
        Optional patient MHC alleles.
    prediction_policy : {"keep", "augment", "rescore"}, default "keep"
        External prediction handling policy.
    epitope_config : EpitopeConfig, optional
        Optional epitope scoring/filtering configuration.
    vaccine_config : VaccineConfig, optional
        Optional vaccine peptide / window-selection configuration.
    manufacturability_config : ManufacturabilityConfig, optional
        Optional peptide manufacturability scoring configuration.
    vaccine_types : sequence of str or str, optional
        Active vaccine modalities (default: all known modalities).
    max_sources : int, optional
        Optional cap on ranked antigen sources.
    patient_id : str, optional
        Optional patient identifier label.
    config : str, Path, or list of str, optional
        Optional YAML config path(s).
    duplicate_candidates : str, optional
        Optional duplicate-candidate policy for generalized Topiary observations.
    output_dir, output_epitopes, output_policy_dir : str or Path, optional
        Optional output locations used for reference paths or policy export.
    direct_runner : callable, optional
        Optional direct variant execution hook for callers supplying custom
        Isovar results.

    Returns
    -------
    RankedRun
    """
    import msgspec

    from .config.loader import (
        extract_epitope_config_kwargs,
        extract_manufacturability_config_kwargs,
        extract_vaccine_config_kwargs,
        load_vaxrank_config,
    )
    from .epitope_config import EpitopeConfig
    from .external_input import ExternalConstructOptions
    from .external_rescoring import load_unified_run
    from .manufacturability_config import ManufacturabilityConfig
    from .vaccine_config import VaccineConfig

    explicit_args: set[str] = set()
    if max_sources is not None:
        explicit_args.add("max_sources")
    if vaccine_types is not None:
        explicit_args.add("vaccine_type")

    resolved_types = resolve_vaccine_types(vaccine_types)
    config_paths = (
        [str(p) for p in config]
        if isinstance(config, list)
        else ([str(config)] if config is not None else None)
    )
    request = SimpleNamespace(
        external_input=_normalize_input_specs(inputs),
        input_manifest=str(manifest) if manifest is not None else None,
        fusions=[str(p) for p in fusions],
        input_antigens=[str(p) for p in antigens],
        input_isovar=[str(p) for p in isovar_inputs],
        gene_expression=str(gene_expression) if gene_expression is not None else None,
        genome=genome,
        mhc_alleles=",".join(alleles) if alleles else None,
        mhc_alleles_file=None,
        mhc_predictor=None,
        external_policy=prediction_policy,
        external_predictions=prediction_policy,
        external_peptide_only=False,
        external_prediction_prefix=None,
        vaccine_type=resolved_types,
        max_sources=max_sources,
        output_patient_id=patient_id,
        config=config_paths,
        config_set_overrides=None,
        config_expr_overrides=None,
        config_overrides=None,
        duplicate_candidates=duplicate_candidates,
        output_dir=str(output_dir) if output_dir is not None else None,
        output_epitopes=str(output_epitopes) if output_epitopes is not None else None,
        output_policy_dir=(
            str(output_policy_dir) if output_policy_dir is not None else None
        ),
        output_input_predictions=None,
        output_passing_variants_csv=None,
        output_cta_admission=None,
        hitlist_local_evidence=False,
        index_native_references=False,
        patient_background_pairs=None,
        reference_context=None,
        host_reference=None,
        host_species=None,
        host_taxon_id=None,
        mhc_species=None,
        min_fusion_reads=None,
        fusion_padding=None,
        vcf=None,
        maf=None,
        variant=None,
        json_variants=None,
        bam=None,
        normal_bam=None,
        normal_cram_reference=None,
        germline_vcf=None,
        cancer_type=None,
        cancer_lineage=None,
        _explicit_cli_args=explicit_args,
        _parser_defaults={},
    )
    merged_config = load_vaxrank_config(request) if config_paths else {}
    effective_epitope = epitope_config
    if effective_epitope is None:
        epitope_kwargs = extract_epitope_config_kwargs(merged_config)
        if epitope_kwargs:
            effective_epitope = msgspec.convert(epitope_kwargs, EpitopeConfig)
    effective_vaccine = vaccine_config
    if effective_vaccine is None:
        effective_vaccine = VaccineConfig(**extract_vaccine_config_kwargs(merged_config))
    effective_mfg = manufacturability_config
    if effective_mfg is None and "peptide" in resolved_types:
        effective_mfg = ManufacturabilityConfig(
            **extract_manufacturability_config_kwargs(merged_config)
        )

    options = ExternalConstructOptions.from_configs(
        vaccine_config=effective_vaccine,
        manufacturability_config=effective_mfg,
    )
    state = RunState(external_vaccine_overrides=SimpleNamespace(**vars(request)))
    return load_unified_run(
        request,
        effective_epitope,
        options,
        genome,
        state=state,
        direct_runner=direct_runner,
    )


def replay_saved_design(
    path: str | Path,
    *,
    vaccine_types: Sequence[str] | str | None = None,
    max_sources: int | None = None,
    config: str | Path | list[str] | None = None,
) -> RankedRun:
    """Reload and replay a saved native ``EpitopeDataset`` without ``argparse``.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a saved native ``candidate_predictions.parquet`` (or legacy ``.tsv``) export.
    vaccine_types : sequence of str or str, optional
        Optional modality override; defaults to the saved run's modalities.
    max_sources : int, optional
        Optional ranked source cap override.
    config : str, Path, or list of str, optional
        Optional YAML config override.

    Returns
    -------
    RankedRun
    """
    return rank_inputs(
        [("epitopes", path)],
        vaccine_types=vaccine_types,
        max_sources=max_sources,
        config=config,
    )
