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

"""Public API, imported lazily on first access to keep CLI startup lightweight."""

from importlib import import_module
from typing import TYPE_CHECKING

from .version import __version__

if TYPE_CHECKING:
    from .amino_acids import (
        STANDARD_AMINO_ACIDS as STANDARD_AMINO_ACIDS,
        has_only_standard_amino_acids as has_only_standard_amino_acids,
        validate_amino_acid_sequence as validate_amino_acid_sequence,
    )
    from .antigen_input import (
        AntigenDataset as AntigenDataset,
        antigens_from_variant as antigens_from_variant,
        predict_antigens as predict_antigens,
    )
    from .antigen_origin import (
        AntigenOrigin as AntigenOrigin,
        CodingReference as CodingReference,
        GenomicEndpoint as GenomicEndpoint,
        JunctionOrigin as JunctionOrigin,
        VariantOrigin as VariantOrigin,
    )
    from .candidate_epitope import (
        CandidateEpitope as CandidateEpitope,
        Peptide as Peptide,
    )
    from .config.defaults import (
        DEFAULT_CLASS1_PEPTIDE_LENGTHS as DEFAULT_CLASS1_PEPTIDE_LENGTHS,
        DEFAULT_PREFERRED_PEPTIDE_LENGTH as DEFAULT_PREFERRED_PEPTIDE_LENGTH,
    )
    from .combined_score_dsl import (
        selected_combined_score_bindings as selected_combined_score_bindings,
    )
    from .window_selection import (
        IndexedParentEpitopes as IndexedParentEpitopes,
        WindowRankingContext as WindowRankingContext,
        candidate_window_coordinates as candidate_window_coordinates,
        select_source_window_intervals as select_source_window_intervals,
    )
    from .core_logic import (
        run_vaxrank as run_vaxrank,
        select_vaccine_peptides_by_reading_frame as select_vaccine_peptides_by_reading_frame,
        vaccine_peptides_for_antigen as vaccine_peptides_for_antigen,
    )
    from .epitope_config import EpitopeConfig as EpitopeConfig
    from .epitope_logic import (
        EpitopePredictionRequest as EpitopePredictionRequest,
        predict_epitopes as predict_epitopes,
        predict_epitopes_batch as predict_epitopes_batch,
    )
    from .external_rescoring import (
        detect_external_input_format as detect_external_input_format,
    )
    from .fusion_input import (
        antigens_from_fusions as antigens_from_fusions,
        load_fusion_input as load_fusion_input,
    )
    from .host_reference import HostReference as HostReference
    from .identifiers import (
        normalize_ensembl_gene_id as normalize_ensembl_gene_id,
        normalize_mhc_allele as normalize_mhc_allele,
    )
    from .isovar_antigens import antigens_from_isovar as antigens_from_isovar
    from .isovar_input import load_isovar_input as load_isovar_input
    from .manufacturability import (
        DATA_GROUNDED_MANUFACTURABILITY_RULES as DATA_GROUNDED_MANUFACTURABILITY_RULES,
        DEFAULT_MANUFACTURABILITY_RULES as DEFAULT_MANUFACTURABILITY_RULES,
        MANUFACTURABILITY_RULE_PRESETS as MANUFACTURABILITY_RULE_PRESETS,
        ManufacturabilityScores as ManufacturabilityScores,
        OPENVAX_V1_MANUFACTURABILITY_RULES as OPENVAX_V1_MANUFACTURABILITY_RULES,
        resolve_manufacturability_rules as resolve_manufacturability_rules,
    )
    from .manufacturability_config import (
        ManufacturabilityConfig as ManufacturabilityConfig,
    )
    from .mutant_protein_fragment import (
        reading_frame_key as reading_frame_key,
        reading_frame_label as reading_frame_label,
    )
    from .patient_background import PatientBackgroundPairs as PatientBackgroundPairs
    from .proteome import to_proteome as to_proteome
    from .risk_ligand import (
        build_targeted_risk_ligand_index as build_targeted_risk_ligand_index,
    )
    from .rna_support import RNAFeatureEvidence as RNAFeatureEvidence
    from .run_state import (
        RankedRun as RankedRun,
        RunState as RunState,
        rank_inputs as rank_inputs,
        replay_saved_design as replay_saved_design,
    )
    from .essential_self_ligands import (
        DEFAULT_ESSENTIAL_TISSUE_TIERS as DEFAULT_ESSENTIAL_TISSUE_TIERS,
        DEFAULT_MIN_ESSENTIAL_NTPM as DEFAULT_MIN_ESSENTIAL_NTPM,
        EssentialTissueGene as EssentialTissueGene,
        EssentialTissueGeneSet as EssentialTissueGeneSet,
        EssentialTissueSet as EssentialTissueSet,
        ValidatedEssentialSelfIndex as ValidatedEssentialSelfIndex,
        ValidatedEssentialSelfLigand as ValidatedEssentialSelfLigand,
        discover_local_hitlist_source as discover_local_hitlist_source,
        extend_validated_essential_self_index as extend_validated_essential_self_index,
        query_validated_essential_self_ligands as query_validated_essential_self_ligands,
        resolve_essential_tissues_from_oncoref as resolve_essential_tissues_from_oncoref,
        resolve_highly_expressed_essential_genes as resolve_highly_expressed_essential_genes,
        resolve_host_species as resolve_host_species,
    )
    from .clonality import (
        load_candidate_clonality as load_candidate_clonality,
        read_clonality_columns as read_clonality_columns,
    )
    from .construct_replay import (
        AssemblyInputSnapshot as AssemblyInputSnapshot,
        CONSTRUCT_REPLAY_CONTRACT as CONSTRUCT_REPLAY_CONTRACT,
    )
    from .epitope_io import dataframe_to_arrow_csv_table as dataframe_to_arrow_csv_table
    from .file_digest import (
        file_sha256 as file_sha256,
        hash_files_parallel as hash_files_parallel,
        msgpack_sha256 as msgpack_sha256,
    )
    from .germline_proteome import (
        CodingExonIndex as CodingExonIndex,
        DEFAULT_GERMLINE_EXON_MARGIN_BP as DEFAULT_GERMLINE_EXON_MARGIN_BP,
        GermlineProteomeOverlay as GermlineProteomeOverlay,
        germline_altered_window as germline_altered_window,
        iter_filtered_vcf_records as iter_filtered_vcf_records,
        load_scoped_germline_contexts as load_scoped_germline_contexts,
    )
    from .safety_enforcement import (
        DOCUMENTED_SAFETY_ASSUMPTIONS as DOCUMENTED_SAFETY_ASSUMPTIONS,
        FinalConstructSafetyScan as FinalConstructSafetyScan,
        SafetyEnforcementError as SafetyEnforcementError,
        SafetyEnforcementResult as SafetyEnforcementResult,
        SafetyLigandFinding as SafetyLigandFinding,
        SafetyPolicyConfig as SafetyPolicyConfig,
        SafetyRunState as SafetyRunState,
        WindowRepairOutcome as WindowRepairOutcome,
        WindowSafetyDecision as WindowSafetyDecision,
        avoid_validated_essential_self_in_window as avoid_validated_essential_self_in_window,
        enforce_safety_on_antigen_candidates as enforce_safety_on_antigen_candidates,
        evaluate_window_safety as evaluate_window_safety,
        is_conservative_substitution as is_conservative_substitution,
        repair_antigen_window as repair_antigen_window,
        rescan_final_constructs as rescan_final_constructs,
        resolve_safety_tissue_risk as resolve_safety_tissue_risk,
        run_safety_policy as run_safety_policy,
        scan_constructs_for_validated_essential_self_ligands as scan_constructs_for_validated_essential_self_ligands,
        write_safety_exclusion_reports as write_safety_exclusion_reports,
    )
    from .spps_manufacturability import (
        SPPS_PROCESS_PROFILES as SPPS_PROCESS_PROFILES,
        ManufacturabilityAssessment as ManufacturabilityAssessment,
        PortfolioDeliveryForecast as PortfolioDeliveryForecast,
        SppsProcessProfile as SppsProcessProfile,
        apply_process_profile_overrides as apply_process_profile_overrides,
        assess_peptide_manufacturability as assess_peptide_manufacturability,
        assess_peptides_manufacturability_batch as assess_peptides_manufacturability_batch,
        forecast_portfolio_delivery as forecast_portfolio_delivery,
        normalize_process_profile_spec as normalize_process_profile_spec,
        resolve_spps_process_profile as resolve_spps_process_profile,
    )
    from .vaccine_antigen import (
        ANTIGEN_KIND_CTA as ANTIGEN_KIND_CTA,
        ANTIGEN_KIND_ERV as ANTIGEN_KIND_ERV,
        ANTIGEN_KIND_FUSION as ANTIGEN_KIND_FUSION,
        ANTIGEN_KIND_SPLICE as ANTIGEN_KIND_SPLICE,
        AminoAcidInterval as AminoAcidInterval,
        SelfReferenceMatch as SelfReferenceMatch,
        SelfReferenceSource as SelfReferenceSource,
        TargetableMask as TargetableMask,
        TumorSpecificityAttestation as TumorSpecificityAttestation,
        TumorSpecificityEvidence as TumorSpecificityEvidence,
        VaccineAntigen as VaccineAntigen,
    )
    from .vaccine_config import VaccineConfig as VaccineConfig
    from .vaccine_library import (
        antigen_construct_name as antigen_construct_name,
        select_antigen_window as select_antigen_window,
    )
    from .vaccine_peptide import VaccinePeptide as VaccinePeptide


_LAZY_EXPORTS = {
    "DEFAULT_PREFERRED_PEPTIDE_LENGTH": (".config.defaults", "DEFAULT_PREFERRED_PEPTIDE_LENGTH"),
    "DEFAULT_CLASS1_PEPTIDE_LENGTHS": (".config.defaults", "DEFAULT_CLASS1_PEPTIDE_LENGTHS"),
    "IndexedParentEpitopes": (".window_selection", "IndexedParentEpitopes"),
    "WindowRankingContext": (".window_selection", "WindowRankingContext"),
    "candidate_window_coordinates": (".window_selection", "candidate_window_coordinates"),
    "select_source_window_intervals": (".window_selection", "select_source_window_intervals"),
    "selected_combined_score_bindings": (
        ".combined_score_dsl",
        "selected_combined_score_bindings",
    ),
    "run_vaxrank": (".core_logic", "run_vaxrank"),
    "select_vaccine_peptides_by_reading_frame": (
        ".core_logic",
        "select_vaccine_peptides_by_reading_frame",
    ),
    "vaccine_peptides_for_antigen": (".core_logic", "vaccine_peptides_for_antigen"),
    "reading_frame_key": (".mutant_protein_fragment", "reading_frame_key"),
    "reading_frame_label": (".mutant_protein_fragment", "reading_frame_label"),
    "STANDARD_AMINO_ACIDS": (".amino_acids", "STANDARD_AMINO_ACIDS"),
    "has_only_standard_amino_acids": (".amino_acids", "has_only_standard_amino_acids"),
    "validate_amino_acid_sequence": (".amino_acids", "validate_amino_acid_sequence"),
    "normalize_ensembl_gene_id": (".identifiers", "normalize_ensembl_gene_id"),
    "normalize_mhc_allele": (".identifiers", "normalize_mhc_allele"),
    "EpitopeConfig": (".epitope_config", "EpitopeConfig"),
    "EpitopePredictionRequest": (".epitope_logic", "EpitopePredictionRequest"),
    "predict_epitopes": (".epitope_logic", "predict_epitopes"),
    "predict_epitopes_batch": (".epitope_logic", "predict_epitopes_batch"),
    "CandidateEpitope": (".candidate_epitope", "CandidateEpitope"),
    "Peptide": (".candidate_epitope", "Peptide"),
    "VaccineConfig": (".vaccine_config", "VaccineConfig"),
    "AntigenOrigin": (".antigen_origin", "AntigenOrigin"),
    "VariantOrigin": (".antigen_origin", "VariantOrigin"),
    "CodingReference": (".antigen_origin", "CodingReference"),
    "GenomicEndpoint": (".antigen_origin", "GenomicEndpoint"),
    "JunctionOrigin": (".antigen_origin", "JunctionOrigin"),
    "ANTIGEN_KIND_CTA": (".vaccine_antigen", "ANTIGEN_KIND_CTA"),
    "ANTIGEN_KIND_ERV": (".vaccine_antigen", "ANTIGEN_KIND_ERV"),
    "ANTIGEN_KIND_FUSION": (".vaccine_antigen", "ANTIGEN_KIND_FUSION"),
    "ANTIGEN_KIND_SPLICE": (".vaccine_antigen", "ANTIGEN_KIND_SPLICE"),
    "AminoAcidInterval": (".vaccine_antigen", "AminoAcidInterval"),
    "SelfReferenceMatch": (".vaccine_antigen", "SelfReferenceMatch"),
    "SelfReferenceSource": (".vaccine_antigen", "SelfReferenceSource"),
    "TargetableMask": (".vaccine_antigen", "TargetableMask"),
    "TumorSpecificityAttestation": (".vaccine_antigen", "TumorSpecificityAttestation"),
    "TumorSpecificityEvidence": (".vaccine_antigen", "TumorSpecificityEvidence"),
    "VaccineAntigen": (".vaccine_antigen", "VaccineAntigen"),
    "VaccinePeptide": (".vaccine_peptide", "VaccinePeptide"),
    "AntigenDataset": (".antigen_input", "AntigenDataset"),
    "antigens_from_variant": (".antigen_input", "antigens_from_variant"),
    "predict_antigens": (".antigen_input", "predict_antigens"),
    "HostReference": (".host_reference", "HostReference"),
    "antigens_from_isovar": (".isovar_antigens", "antigens_from_isovar"),
    "load_isovar_input": (".isovar_input", "load_isovar_input"),
    "PatientBackgroundPairs": (".patient_background", "PatientBackgroundPairs"),
    "antigen_construct_name": (".vaccine_library", "antigen_construct_name"),
    "select_antigen_window": (".vaccine_library", "select_antigen_window"),
    "to_proteome": (".proteome", "to_proteome"),
    "RNAFeatureEvidence": (".rna_support", "RNAFeatureEvidence"),
    "antigens_from_fusions": (".fusion_input", "antigens_from_fusions"),
    "load_fusion_input": (".fusion_input", "load_fusion_input"),
    "detect_external_input_format": (".external_rescoring", "detect_external_input_format"),
    "RankedRun": (".run_state", "RankedRun"),
    "RunState": (".run_state", "RunState"),
    "rank_inputs": (".run_state", "rank_inputs"),
    "replay_saved_design": (".run_state", "replay_saved_design"),
    "ManufacturabilityConfig": (".manufacturability_config", "ManufacturabilityConfig"),
    "ManufacturabilityScores": (".manufacturability", "ManufacturabilityScores"),
    "DEFAULT_MANUFACTURABILITY_RULES": (".manufacturability", "DEFAULT_MANUFACTURABILITY_RULES"),
    "OPENVAX_V1_MANUFACTURABILITY_RULES": (".manufacturability", "OPENVAX_V1_MANUFACTURABILITY_RULES"),
    "DATA_GROUNDED_MANUFACTURABILITY_RULES": (".manufacturability", "DATA_GROUNDED_MANUFACTURABILITY_RULES"),
    "MANUFACTURABILITY_RULE_PRESETS": (".manufacturability", "MANUFACTURABILITY_RULE_PRESETS"),
    "resolve_manufacturability_rules": (".manufacturability", "resolve_manufacturability_rules"),
    "SppsProcessProfile": (".spps_manufacturability", "SppsProcessProfile"),
    "SPPS_PROCESS_PROFILES": (".spps_manufacturability", "SPPS_PROCESS_PROFILES"),
    "ManufacturabilityAssessment": (".spps_manufacturability", "ManufacturabilityAssessment"),
    "PortfolioDeliveryForecast": (".spps_manufacturability", "PortfolioDeliveryForecast"),
    "resolve_spps_process_profile": (".spps_manufacturability", "resolve_spps_process_profile"),
    "normalize_process_profile_spec": (".spps_manufacturability", "normalize_process_profile_spec"),
    "apply_process_profile_overrides": (".spps_manufacturability", "apply_process_profile_overrides"),
    "assess_peptide_manufacturability": (".spps_manufacturability", "assess_peptide_manufacturability"),
    "assess_peptides_manufacturability_batch": (".spps_manufacturability", "assess_peptides_manufacturability_batch"),
    "forecast_portfolio_delivery": (".spps_manufacturability", "forecast_portfolio_delivery"),
    "DEFAULT_ESSENTIAL_TISSUE_TIERS": (".essential_self_ligands", "DEFAULT_ESSENTIAL_TISSUE_TIERS"),
    "DEFAULT_MIN_ESSENTIAL_NTPM": (".essential_self_ligands", "DEFAULT_MIN_ESSENTIAL_NTPM"),
    "EssentialTissueGene": (".essential_self_ligands", "EssentialTissueGene"),
    "EssentialTissueGeneSet": (".essential_self_ligands", "EssentialTissueGeneSet"),
    "EssentialTissueSet": (".essential_self_ligands", "EssentialTissueSet"),
    "ValidatedEssentialSelfIndex": (".essential_self_ligands", "ValidatedEssentialSelfIndex"),
    "ValidatedEssentialSelfLigand": (".essential_self_ligands", "ValidatedEssentialSelfLigand"),
    "discover_local_hitlist_source": (".essential_self_ligands", "discover_local_hitlist_source"),
    "extend_validated_essential_self_index": (
        ".essential_self_ligands",
        "extend_validated_essential_self_index",
    ),
    "query_validated_essential_self_ligands": (
        ".essential_self_ligands",
        "query_validated_essential_self_ligands",
    ),
    "resolve_essential_tissues_from_oncoref": (
        ".essential_self_ligands",
        "resolve_essential_tissues_from_oncoref",
    ),
    "resolve_highly_expressed_essential_genes": (
        ".essential_self_ligands",
        "resolve_highly_expressed_essential_genes",
    ),
    "resolve_host_species": (".essential_self_ligands", "resolve_host_species"),
    "load_candidate_clonality": (".clonality", "load_candidate_clonality"),
    "read_clonality_columns": (".clonality", "read_clonality_columns"),
    "dataframe_to_arrow_csv_table": (".epitope_io", "dataframe_to_arrow_csv_table"),
    "AssemblyInputSnapshot": (".construct_replay", "AssemblyInputSnapshot"),
    "CONSTRUCT_REPLAY_CONTRACT": (".construct_replay", "CONSTRUCT_REPLAY_CONTRACT"),
    "file_sha256": (".file_digest", "file_sha256"),
    "hash_files_parallel": (".file_digest", "hash_files_parallel"),
    "msgpack_sha256": (".file_digest", "msgpack_sha256"),
    "CodingExonIndex": (".germline_proteome", "CodingExonIndex"),
    "DEFAULT_GERMLINE_EXON_MARGIN_BP": (".germline_proteome", "DEFAULT_GERMLINE_EXON_MARGIN_BP"),
    "GermlineProteomeOverlay": (".germline_proteome", "GermlineProteomeOverlay"),
    "germline_altered_window": (".germline_proteome", "germline_altered_window"),
    "iter_filtered_vcf_records": (".germline_proteome", "iter_filtered_vcf_records"),
    "load_scoped_germline_contexts": (".germline_proteome", "load_scoped_germline_contexts"),
    "build_targeted_risk_ligand_index": (".risk_ligand", "build_targeted_risk_ligand_index"),
    "DOCUMENTED_SAFETY_ASSUMPTIONS": (".safety_enforcement", "DOCUMENTED_SAFETY_ASSUMPTIONS"),
    "FinalConstructSafetyScan": (".safety_enforcement", "FinalConstructSafetyScan"),
    "SafetyEnforcementError": (".safety_enforcement", "SafetyEnforcementError"),
    "SafetyEnforcementResult": (".safety_enforcement", "SafetyEnforcementResult"),
    "SafetyLigandFinding": (".safety_enforcement", "SafetyLigandFinding"),
    "SafetyPolicyConfig": (".safety_enforcement", "SafetyPolicyConfig"),
    "SafetyRunState": (".safety_enforcement", "SafetyRunState"),
    "WindowRepairOutcome": (".safety_enforcement", "WindowRepairOutcome"),
    "WindowSafetyDecision": (".safety_enforcement", "WindowSafetyDecision"),
    "avoid_validated_essential_self_in_window": (
        ".safety_enforcement",
        "avoid_validated_essential_self_in_window",
    ),
    "enforce_safety_on_antigen_candidates": (".safety_enforcement", "enforce_safety_on_antigen_candidates"),
    "evaluate_window_safety": (".safety_enforcement", "evaluate_window_safety"),
    "is_conservative_substitution": (".safety_enforcement", "is_conservative_substitution"),
    "repair_antigen_window": (".safety_enforcement", "repair_antigen_window"),
    "rescan_final_constructs": (".safety_enforcement", "rescan_final_constructs"),
    "resolve_safety_tissue_risk": (".safety_enforcement", "resolve_safety_tissue_risk"),
    "run_safety_policy": (".safety_enforcement", "run_safety_policy"),
    "scan_constructs_for_validated_essential_self_ligands": (
        ".safety_enforcement",
        "scan_constructs_for_validated_essential_self_ligands",
    ),
    "write_safety_exclusion_reports": (".safety_enforcement", "write_safety_exclusion_reports"),
}

__all__ = ["__version__", *list(_LAZY_EXPORTS)]


def __getattr__(name):
    """PEP 562: load public Vaxrank objects on first attribute access."""
    if name in _LAZY_EXPORTS:
        module_name, attr_name = _LAZY_EXPORTS[name]
        value = getattr(import_module(module_name, package=__name__), attr_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    """Include lazy public exports in interactive discovery before first use."""
    return sorted(set(globals()) | set(__all__))
