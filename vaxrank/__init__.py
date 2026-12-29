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
    from .config.defaults import (
        DEFAULT_CLASS1_PEPTIDE_LENGTHS as DEFAULT_CLASS1_PEPTIDE_LENGTHS,
        DEFAULT_PREFERRED_PEPTIDE_LENGTH as DEFAULT_PREFERRED_PEPTIDE_LENGTH,
    )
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
    from .cleavage_inference import (
        audit_pepsickle_inputs as audit_pepsickle_inputs,
        audit_peptidase_inputs as audit_peptidase_inputs,
    )
    from .cleavage_profile import (
        CleavageIntervalEvidence as CleavageIntervalEvidence,
        CleavageProfile as CleavageProfile,
        profile_from_cleavage_result as profile_from_cleavage_result,
        profile_from_residue_scores as profile_from_residue_scores,
    )
    from .construct_audit import (
        DEFAULT_STRONG_SELF_FILTERS as DEFAULT_STRONG_SELF_FILTERS,
        DEFAULT_STRONG_SELF_POLICY as DEFAULT_STRONG_SELF_POLICY,
        ConstructAudit as ConstructAudit,
        ConstructComparisonEntry as ConstructComparisonEntry,
        ConstructComparisonReport as ConstructComparisonReport,
        NonTargetSelfFinding as NonTargetSelfFinding,
        TargetLigandCleavageOverlay as TargetLigandCleavageOverlay,
        audit_construct_sequence as audit_construct_sequence,
        build_construct_comparison_report as build_construct_comparison_report,
        comparison_entry_from_audit as comparison_entry_from_audit,
        load_construct_sequences as load_construct_sequences,
        load_cta_gene_ids as load_cta_gene_ids,
        load_risk_ligand_index as load_risk_ligand_index,
        non_target_self_findings as non_target_self_findings,
        render_construct_comparison_html as render_construct_comparison_html,
        resolve_intended_ligand_spans as resolve_intended_ligand_spans,
        save_construct_sequences as save_construct_sequences,
        save_risk_ligand_index as save_risk_ligand_index,
        target_ligand_cleavage_overlays as target_ligand_cleavage_overlays,
        write_construct_audits as write_construct_audits,
        write_construct_comparison_report as write_construct_comparison_report,
    )
    from .construct_half_life import (
        WHOLE_PEPTIDE_HALF_LIFE_KINDS as WHOLE_PEPTIDE_HALF_LIFE_KINDS,
        ConstructHalfLifeAssessment as ConstructHalfLifeAssessment,
        ConstructHalfLifeRankEntry as ConstructHalfLifeRankEntry,
        HalfLifeAssessmentError as HalfLifeAssessmentError,
        WholePeptideHalfLifeObservation as WholePeptideHalfLifeObservation,
        assess_construct_half_life as assess_construct_half_life,
        assess_constructs_half_life as assess_constructs_half_life,
        rank_construct_audits_with_half_life as rank_construct_audits_with_half_life,
    )
    from .construct_sequence import (
        ConstructChemicalModification as ConstructChemicalModification,
        ConstructEvidence as ConstructEvidence,
        ConstructPlacement as ConstructPlacement,
        ConstructSequence as ConstructSequence,
        ConstructSequenceEdit as ConstructSequenceEdit,
    )
    from .core_logic import (
        run_vaxrank as run_vaxrank,
        select_vaccine_peptides_by_reading_frame as select_vaccine_peptides_by_reading_frame,
        vaccine_peptides_for_antigen as vaccine_peptides_for_antigen,
    )
    from .mutant_protein_fragment import (
        reading_frame_key as reading_frame_key,
        reading_frame_label as reading_frame_label,
    )
    from .cta_admission import (
        CTAAdmissionAssessment as CTAAdmissionAssessment,
        CTAAdmissionError as CTAAdmissionError,
        CTAAdmissionPolicy as CTAAdmissionPolicy,
        CTAOverrideEvidence as CTAOverrideEvidence,
        CTAReferenceEvidence as CTAReferenceEvidence,
        CTAReferenceResolution as CTAReferenceResolution,
        PatientTumorExpressionEvidence as PatientTumorExpressionEvidence,
        assess_cta_antigen as assess_cta_antigen,
        build_cta_vaccine_antigen as build_cta_vaccine_antigen,
        resolve_cta_reference_evidence as resolve_cta_reference_evidence,
    )
    from .cta_targeting import (
        cta_fragments_from_bundle as cta_fragments_from_bundle,
        self_proteome_from_bundle as self_proteome_from_bundle,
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
        FusionAdmissionPolicy as FusionAdmissionPolicy,
        antigens_from_fusions as antigens_from_fusions,
        evaluate_antigen_admission as evaluate_antigen_admission,
        load_fusion_input as load_fusion_input,
        separate_target_antigens as separate_target_antigens,
    )
    from .run_state import (
        RankedRun as RankedRun,
        RunState as RunState,
        rank_inputs as rank_inputs,
        replay_saved_design as replay_saved_design,
    )
    from .host_reference import HostReference as HostReference
    from .identifiers import (
        normalize_ensembl_gene_id as normalize_ensembl_gene_id,
        normalize_mhc_allele as normalize_mhc_allele,
    )
    from .isovar_antigens import (
        antigens_from_fragments as antigens_from_fragments,
        antigens_from_isovar as antigens_from_isovar,
    )
    from .isovar_input import (
        load_isovar_input as load_isovar_input,
        nc_orf_antigens_from_isovar_results as nc_orf_antigens_from_isovar_results,
        reconstruct_isovar_antigens as reconstruct_isovar_antigens,
    )
    from .isovar_options import (
        IsovarAdmission as IsovarAdmission,
        IsovarSourceOptions as IsovarSourceOptions,
    )
    from .proxy_expression import (
        rollup_transcript_tpm_to_gene as rollup_transcript_tpm_to_gene,
    )
    from .near_self import (
        BLOSUM62 as BLOSUM62,
        DEFAULT_NEAR_SELF_COMPARATOR as DEFAULT_NEAR_SELF_COMPARATOR,
        AminoAcidSubstitutionMatrix as AminoAcidSubstitutionMatrix,
        HammingRiskComparator as HammingRiskComparator,
        NearSelfAssessment as NearSelfAssessment,
        NearSelfError as NearSelfError,
        NearSelfQuery as NearSelfQuery,
        NearestRiskLigandHit as NearestRiskLigandHit,
        SimilarityComparatorProvenance as SimilarityComparatorProvenance,
        SubstitutionEvidence as SubstitutionEvidence,
        assess_near_self as assess_near_self,
        assess_near_self_queries as assess_near_self_queries,
    )
    from .oncovirus import (
        LigandSourceClassification as LigandSourceClassification,
        OncovirusCatalog as OncovirusCatalog,
        OncovirusMatch as OncovirusMatch,
        OncovirusProtein as OncovirusProtein,
        bundled_oncovirus_fasta_path as bundled_oncovirus_fasta_path,
        bundled_oncovirus_metadata as bundled_oncovirus_metadata,
        classify_ranked_ligands as classify_ranked_ligands,
        ligand_source as ligand_source,
        load_oncovirus_catalog as load_oncovirus_catalog,
        parse_viral_fasta as parse_viral_fasta,
    )
    from .patient_background import PatientBackgroundPairs as PatientBackgroundPairs
    from .prediction_input import (
        finite_prediction_value as finite_prediction_value,
        prediction_integer as prediction_integer,
    )
    from .proteome import to_proteome as to_proteome
    from .protein_synthesis import (
        ABUNDANCE_VOCABULARY_COLUMNS as ABUNDANCE_VOCABULARY_COLUMNS,
        ALT_PROTEIN_SYNTHESIS_RATE_COLUMN as ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
        ALT_TPM_COLUMN as ALT_TPM_COLUMN,
        CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS as CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS,
        DEFAULT_HLA_C_WEIGHT as DEFAULT_HLA_C_WEIGHT,
        DEFAULT_INV_RANK_FLOOR as DEFAULT_INV_RANK_FLOOR,
        DEFAULT_ODDS_MAX_P as DEFAULT_ODDS_MAX_P,
        DEFAULT_TRANSLATION_EFFICIENCY_ALPHA as DEFAULT_TRANSLATION_EFFICIENCY_ALPHA,
        LINEAR_MEAN_RIBOSOME_LOAD_UNITS as LINEAR_MEAN_RIBOSOME_LOAD_UNITS,
        LINEAR_TRANSLATION_RATE_UNITS as LINEAR_TRANSLATION_RATE_UNITS,
        LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS as LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
        LN_TRANSLATION_EFFICIENCY_COLUMN as LN_TRANSLATION_EFFICIENCY_COLUMN,
        LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN as LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
        LN_TRANSLATION_EFFICIENCY_UNITS as LN_TRANSLATION_EFFICIENCY_UNITS,
        LOG2_TRANSLATION_EFFICIENCY_COLUMN as LOG2_TRANSLATION_EFFICIENCY_COLUMN,
        LOG2_TRANSLATION_EFFICIENCY_UNITS as LOG2_TRANSLATION_EFFICIENCY_UNITS,
        NONCODING_TRANSCRIPT_BIOTYPES as NONCODING_TRANSCRIPT_BIOTYPES,
        PEPTIDE_TPM_COLUMN as PEPTIDE_TPM_COLUMN,
        PROTEIN_ABUNDANCE_COLUMN as PROTEIN_ABUNDANCE_COLUMN,
        PROTEIN_SYNTHESIS_RATE_COLUMN as PROTEIN_SYNTHESIS_RATE_COLUMN,
        RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN as RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
        RELATIVE_TRANSLATION_WEIGHT_COLUMN as RELATIVE_TRANSLATION_WEIGHT_COLUMN,
        RELATIVE_TRANSLATION_WEIGHT_UNITS as RELATIVE_TRANSLATION_WEIGHT_UNITS,
        SUPPORTED_ORFDATA_TRANSLATION_UNITS as SUPPORTED_ORFDATA_TRANSLATION_UNITS,
        SUPPORTED_TRANSLATION_UNITS as SUPPORTED_TRANSLATION_UNITS,
        SYNTHESIS_SCORING_MODES as SYNTHESIS_SCORING_MODES,
        TRANSLATION_RATE_COLUMN as TRANSLATION_RATE_COLUMN,
        ChainedAnnotator as ChainedAnnotator,
        ProteinSynthesisAnnotator as ProteinSynthesisAnnotator,
        attach_protein_synthesis_rate as attach_protein_synthesis_rate,
        chain_annotators as chain_annotators,
        hla_c_locus_weight as hla_c_locus_weight,
        inv_rank_synthesis_expression as inv_rank_synthesis_expression,
        load_orfdata_translation_table as load_orfdata_translation_table,
        load_peptide_abundance_table as load_peptide_abundance_table,
        normalize_transcript_id as normalize_transcript_id,
        odds_synthesis_expression as odds_synthesis_expression,
        predict_orfdata_translation_weights as predict_orfdata_translation_weights,
        predict_protein_synthesis_rate as predict_protein_synthesis_rate,
        protein_synthesis_epitope_config as protein_synthesis_epitope_config,
        protein_synthesis_vaccine_config as protein_synthesis_vaccine_config,
        resolve_antigen_peptide_transcripts as resolve_antigen_peptide_transcripts,
    )
    from .purity_evidence import (
        PURITY_EVIDENCE_SCHEMA as PURITY_EVIDENCE_SCHEMA,
        ResolvedPurityEvidence as ResolvedPurityEvidence,
        load_purity_evidence_file as load_purity_evidence_file,
        resolve_purity_evidence as resolve_purity_evidence,
    )
    from .reference_proteome import (
        DiskProteinSourceSnapshot as DiskProteinSourceSnapshot,
        clear_reference_proteome_caches as clear_reference_proteome_caches,
        ensembl_dataset_cache_identity as ensembl_dataset_cache_identity,
        load_source_proteome_cache as load_source_proteome_cache,
        prebake_reference_proteome as prebake_reference_proteome,
        prune_unreferenced_proteome_caches as prune_unreferenced_proteome_caches,
        reference_proteome_cache_fingerprint as reference_proteome_cache_fingerprint,
        save_source_proteome_cache as save_source_proteome_cache,
        self_reference_matches as self_reference_matches,
        source_proteome_cache_dir as source_proteome_cache_dir,
        verify_reference_proteome_cache as verify_reference_proteome_cache,
    )
    from .risk_ligand import (
        PROTEIN_RESOLUTION_ALL_ISOFORMS as PROTEIN_RESOLUTION_ALL_ISOFORMS,
        PROTEIN_RESOLUTION_LONGEST_ISOFORM as PROTEIN_RESOLUTION_LONGEST_ISOFORM,
        PROTEIN_RESOLUTION_REPRESENTATIVE as PROTEIN_RESOLUTION_REPRESENTATIVE,
        PatientHLARiskLigandIndex as PatientHLARiskLigandIndex,
        ProteinResolutionCoverage as ProteinResolutionCoverage,
        ResolvedRiskProtein as ResolvedRiskProtein,
        RiskCoverageGap as RiskCoverageGap,
        RiskLigand as RiskLigand,
        RiskLigandCoverage as RiskLigandCoverage,
        RiskLigandError as RiskLigandError,
        RiskLigandIndexProvenance as RiskLigandIndexProvenance,
        RiskLigandPrediction as RiskLigandPrediction,
        RiskLigandSelectionPolicy as RiskLigandSelectionPolicy,
        RiskLigandSource as RiskLigandSource,
        RiskPercentileThreshold as RiskPercentileThreshold,
        RiskProteinSequenceSet as RiskProteinSequenceSet,
        build_patient_hla_risk_ligand_index as build_patient_hla_risk_ligand_index,
        resolve_tissue_risk_protein_sequences as resolve_tissue_risk_protein_sequences,
        risk_ligand_index_from_prediction_frame as risk_ligand_index_from_prediction_frame,
    )
    from .rna_support import RNAFeatureEvidence as RNAFeatureEvidence
    from .safety_assessment import (
        AntigenSafetyAssessment as AntigenSafetyAssessment,
        ConstructBoundary as ConstructBoundary,
        EmittedSafetyLigand as EmittedSafetyLigand,
        MHCRequest as MHCRequest,
        SafetyAssessmentError as SafetyAssessmentError,
        SafetyPrediction as SafetyPrediction,
        SafetyPredictionCoverage as SafetyPredictionCoverage,
        WindowSafetyAssessment as WindowSafetyAssessment,
        assess_antigen_safety as assess_antigen_safety,
        assess_vaccine_antigen_window as assess_vaccine_antigen_window,
        near_self_queries_for_window as near_self_queries_for_window,
        safety_assessment_from_prediction_frame as safety_assessment_from_prediction_frame,
    )
    from .tissue_risk import (
        HPAEvidenceCoverage as HPAEvidenceCoverage,
        HPAReferenceProvenance as HPAReferenceProvenance,
        SafetyTissueGroup as SafetyTissueGroup,
        TissueRiskAssessment as TissueRiskAssessment,
        TissueRiskDerivationError as TissueRiskDerivationError,
        TissueRiskEvidence as TissueRiskEvidence,
        TissueRiskPolicy as TissueRiskPolicy,
        TissueRiskProtein as TissueRiskProtein,
        build_hpa_reference_provenance as build_hpa_reference_provenance,
        derive_tissue_risk_proteins as derive_tissue_risk_proteins,
        resolve_tissue_risk_policy as resolve_tissue_risk_policy,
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
    "finite_prediction_value": (".prediction_input", "finite_prediction_value"),
    "prediction_integer": (".prediction_input", "prediction_integer"),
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
    "antigens_from_fragments": (".isovar_antigens", "antigens_from_fragments"),
    "antigens_from_isovar": (".isovar_antigens", "antigens_from_isovar"),
    "load_isovar_input": (".isovar_input", "load_isovar_input"),
    "nc_orf_antigens_from_isovar_results": (".isovar_input", "nc_orf_antigens_from_isovar_results"),
    "reconstruct_isovar_antigens": (".isovar_input", "reconstruct_isovar_antigens"),
    "IsovarAdmission": (".isovar_options", "IsovarAdmission"),
    "IsovarSourceOptions": (".isovar_options", "IsovarSourceOptions"),
    "PatientBackgroundPairs": (".patient_background", "PatientBackgroundPairs"),
    "ConstructChemicalModification": (".construct_sequence", "ConstructChemicalModification"),
    "ConstructEvidence": (".construct_sequence", "ConstructEvidence"),
    "ConstructPlacement": (".construct_sequence", "ConstructPlacement"),
    "ConstructSequence": (".construct_sequence", "ConstructSequence"),
    "ConstructSequenceEdit": (".construct_sequence", "ConstructSequenceEdit"),
    "DEFAULT_STRONG_SELF_FILTERS": (".construct_audit", "DEFAULT_STRONG_SELF_FILTERS"),
    "DEFAULT_STRONG_SELF_POLICY": (".construct_audit", "DEFAULT_STRONG_SELF_POLICY"),
    "ConstructAudit": (".construct_audit", "ConstructAudit"),
    "ConstructComparisonEntry": (".construct_audit", "ConstructComparisonEntry"),
    "ConstructComparisonReport": (".construct_audit", "ConstructComparisonReport"),
    "NonTargetSelfFinding": (".construct_audit", "NonTargetSelfFinding"),
    "TargetLigandCleavageOverlay": (".construct_audit", "TargetLigandCleavageOverlay"),
    "audit_construct_sequence": (".construct_audit", "audit_construct_sequence"),
    "build_construct_comparison_report": (".construct_audit", "build_construct_comparison_report"),
    "comparison_entry_from_audit": (".construct_audit", "comparison_entry_from_audit"),
    "load_construct_sequences": (".construct_audit", "load_construct_sequences"),
    "load_cta_gene_ids": (".construct_audit", "load_cta_gene_ids"),
    "load_risk_ligand_index": (".construct_audit", "load_risk_ligand_index"),
    "non_target_self_findings": (".construct_audit", "non_target_self_findings"),
    "render_construct_comparison_html": (".construct_audit", "render_construct_comparison_html"),
    "resolve_intended_ligand_spans": (".construct_audit", "resolve_intended_ligand_spans"),
    "save_construct_sequences": (".construct_audit", "save_construct_sequences"),
    "save_risk_ligand_index": (".construct_audit", "save_risk_ligand_index"),
    "target_ligand_cleavage_overlays": (".construct_audit", "target_ligand_cleavage_overlays"),
    "write_construct_audits": (".construct_audit", "write_construct_audits"),
    "write_construct_comparison_report": (".construct_audit", "write_construct_comparison_report"),
    "WHOLE_PEPTIDE_HALF_LIFE_KINDS": (".construct_half_life", "WHOLE_PEPTIDE_HALF_LIFE_KINDS"),
    "ConstructHalfLifeAssessment": (".construct_half_life", "ConstructHalfLifeAssessment"),
    "ConstructHalfLifeRankEntry": (".construct_half_life", "ConstructHalfLifeRankEntry"),
    "HalfLifeAssessmentError": (".construct_half_life", "HalfLifeAssessmentError"),
    "WholePeptideHalfLifeObservation": (".construct_half_life", "WholePeptideHalfLifeObservation"),
    "assess_construct_half_life": (".construct_half_life", "assess_construct_half_life"),
    "assess_constructs_half_life": (".construct_half_life", "assess_constructs_half_life"),
    "rank_construct_audits_with_half_life": (".construct_half_life", "rank_construct_audits_with_half_life"),
    "CleavageProfile": (".cleavage_profile", "CleavageProfile"),
    "CleavageIntervalEvidence": (".cleavage_profile", "CleavageIntervalEvidence"),
    "profile_from_cleavage_result": (".cleavage_profile", "profile_from_cleavage_result"),
    "profile_from_residue_scores": (".cleavage_profile", "profile_from_residue_scores"),
    "audit_pepsickle_inputs": (".cleavage_inference", "audit_pepsickle_inputs"),
    "audit_peptidase_inputs": (".cleavage_inference", "audit_peptidase_inputs"),
    "antigen_construct_name": (".vaccine_library", "antigen_construct_name"),
    "select_antigen_window": (".vaccine_library", "select_antigen_window"),
    "AntigenSafetyAssessment": (".safety_assessment", "AntigenSafetyAssessment"),
    "ConstructBoundary": (".safety_assessment", "ConstructBoundary"),
    "EmittedSafetyLigand": (".safety_assessment", "EmittedSafetyLigand"),
    "MHCRequest": (".safety_assessment", "MHCRequest"),
    "SafetyAssessmentError": (".safety_assessment", "SafetyAssessmentError"),
    "SafetyPrediction": (".safety_assessment", "SafetyPrediction"),
    "SafetyPredictionCoverage": (".safety_assessment", "SafetyPredictionCoverage"),
    "WindowSafetyAssessment": (".safety_assessment", "WindowSafetyAssessment"),
    "assess_antigen_safety": (".safety_assessment", "assess_antigen_safety"),
    "assess_vaccine_antigen_window": (".safety_assessment", "assess_vaccine_antigen_window"),
    "near_self_queries_for_window": (".safety_assessment", "near_self_queries_for_window"),
    "safety_assessment_from_prediction_frame": (
        ".safety_assessment",
        "safety_assessment_from_prediction_frame",
    ),
    "HPAEvidenceCoverage": (".tissue_risk", "HPAEvidenceCoverage"),
    "HPAReferenceProvenance": (".tissue_risk", "HPAReferenceProvenance"),
    "SafetyTissueGroup": (".tissue_risk", "SafetyTissueGroup"),
    "TissueRiskAssessment": (".tissue_risk", "TissueRiskAssessment"),
    "TissueRiskDerivationError": (".tissue_risk", "TissueRiskDerivationError"),
    "TissueRiskEvidence": (".tissue_risk", "TissueRiskEvidence"),
    "TissueRiskPolicy": (".tissue_risk", "TissueRiskPolicy"),
    "TissueRiskProtein": (".tissue_risk", "TissueRiskProtein"),
    "build_hpa_reference_provenance": (".tissue_risk", "build_hpa_reference_provenance"),
    "derive_tissue_risk_proteins": (".tissue_risk", "derive_tissue_risk_proteins"),
    "resolve_tissue_risk_policy": (".tissue_risk", "resolve_tissue_risk_policy"),
    "PROTEIN_RESOLUTION_ALL_ISOFORMS": (".risk_ligand", "PROTEIN_RESOLUTION_ALL_ISOFORMS"),
    "PROTEIN_RESOLUTION_LONGEST_ISOFORM": (".risk_ligand", "PROTEIN_RESOLUTION_LONGEST_ISOFORM"),
    "PROTEIN_RESOLUTION_REPRESENTATIVE": (".risk_ligand", "PROTEIN_RESOLUTION_REPRESENTATIVE"),
    "PatientHLARiskLigandIndex": (".risk_ligand", "PatientHLARiskLigandIndex"),
    "ProteinResolutionCoverage": (".risk_ligand", "ProteinResolutionCoverage"),
    "ResolvedRiskProtein": (".risk_ligand", "ResolvedRiskProtein"),
    "RiskCoverageGap": (".risk_ligand", "RiskCoverageGap"),
    "RiskLigand": (".risk_ligand", "RiskLigand"),
    "RiskLigandCoverage": (".risk_ligand", "RiskLigandCoverage"),
    "RiskLigandError": (".risk_ligand", "RiskLigandError"),
    "RiskLigandIndexProvenance": (".risk_ligand", "RiskLigandIndexProvenance"),
    "RiskLigandPrediction": (".risk_ligand", "RiskLigandPrediction"),
    "RiskLigandSelectionPolicy": (".risk_ligand", "RiskLigandSelectionPolicy"),
    "RiskLigandSource": (".risk_ligand", "RiskLigandSource"),
    "RiskPercentileThreshold": (".risk_ligand", "RiskPercentileThreshold"),
    "RiskProteinSequenceSet": (".risk_ligand", "RiskProteinSequenceSet"),
    "build_patient_hla_risk_ligand_index": (
        ".risk_ligand",
        "build_patient_hla_risk_ligand_index",
    ),
    "resolve_tissue_risk_protein_sequences": (
        ".risk_ligand",
        "resolve_tissue_risk_protein_sequences",
    ),
    "risk_ligand_index_from_prediction_frame": (
        ".risk_ligand",
        "risk_ligand_index_from_prediction_frame",
    ),
    "BLOSUM62": (".near_self", "BLOSUM62"),
    "DEFAULT_NEAR_SELF_COMPARATOR": (".near_self", "DEFAULT_NEAR_SELF_COMPARATOR"),
    "AminoAcidSubstitutionMatrix": (".near_self", "AminoAcidSubstitutionMatrix"),
    "HammingRiskComparator": (".near_self", "HammingRiskComparator"),
    "NearSelfAssessment": (".near_self", "NearSelfAssessment"),
    "NearSelfError": (".near_self", "NearSelfError"),
    "NearSelfQuery": (".near_self", "NearSelfQuery"),
    "NearestRiskLigandHit": (".near_self", "NearestRiskLigandHit"),
    "SimilarityComparatorProvenance": (".near_self", "SimilarityComparatorProvenance"),
    "SubstitutionEvidence": (".near_self", "SubstitutionEvidence"),
    "assess_near_self": (".near_self", "assess_near_self"),
    "assess_near_self_queries": (".near_self", "assess_near_self_queries"),
    "CTAAdmissionAssessment": (".cta_admission", "CTAAdmissionAssessment"),
    "CTAAdmissionError": (".cta_admission", "CTAAdmissionError"),
    "CTAAdmissionPolicy": (".cta_admission", "CTAAdmissionPolicy"),
    "CTAOverrideEvidence": (".cta_admission", "CTAOverrideEvidence"),
    "CTAReferenceEvidence": (".cta_admission", "CTAReferenceEvidence"),
    "CTAReferenceResolution": (".cta_admission", "CTAReferenceResolution"),
    "PatientTumorExpressionEvidence": (".cta_admission", "PatientTumorExpressionEvidence"),
    "assess_cta_antigen": (".cta_admission", "assess_cta_antigen"),
    "build_cta_vaccine_antigen": (".cta_admission", "build_cta_vaccine_antigen"),
    "resolve_cta_reference_evidence": (".cta_admission", "resolve_cta_reference_evidence"),
    "cta_fragments_from_bundle": (".cta_targeting", "cta_fragments_from_bundle"),
    "self_proteome_from_bundle": (".cta_targeting", "self_proteome_from_bundle"),
    "DiskProteinSourceSnapshot": (".reference_proteome", "DiskProteinSourceSnapshot"),
    "clear_reference_proteome_caches": (
        ".reference_proteome",
        "clear_reference_proteome_caches",
    ),
    "ensembl_dataset_cache_identity": (
        ".reference_proteome",
        "ensembl_dataset_cache_identity",
    ),
    "load_source_proteome_cache": (".reference_proteome", "load_source_proteome_cache"),
    "prebake_reference_proteome": (".reference_proteome", "prebake_reference_proteome"),
    "prune_unreferenced_proteome_caches": (
        ".reference_proteome",
        "prune_unreferenced_proteome_caches",
    ),
    "reference_proteome_cache_fingerprint": (
        ".reference_proteome",
        "reference_proteome_cache_fingerprint",
    ),
    "save_source_proteome_cache": (".reference_proteome", "save_source_proteome_cache"),
    "self_reference_matches": (".reference_proteome", "self_reference_matches"),
    "source_proteome_cache_dir": (".reference_proteome", "source_proteome_cache_dir"),
    "verify_reference_proteome_cache": (
        ".reference_proteome",
        "verify_reference_proteome_cache",
    ),
    "to_proteome": (".proteome", "to_proteome"),
    "ABUNDANCE_VOCABULARY_COLUMNS": (".protein_synthesis", "ABUNDANCE_VOCABULARY_COLUMNS"),
    "ALT_PROTEIN_SYNTHESIS_RATE_COLUMN": (".protein_synthesis", "ALT_PROTEIN_SYNTHESIS_RATE_COLUMN"),
    "ALT_TPM_COLUMN": (".protein_synthesis", "ALT_TPM_COLUMN"),
    "CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS": (".protein_synthesis", "CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS"),
    "DEFAULT_HLA_C_WEIGHT": (".protein_synthesis", "DEFAULT_HLA_C_WEIGHT"),
    "DEFAULT_INV_RANK_FLOOR": (".protein_synthesis", "DEFAULT_INV_RANK_FLOOR"),
    "DEFAULT_ODDS_MAX_P": (".protein_synthesis", "DEFAULT_ODDS_MAX_P"),
    "DEFAULT_TRANSLATION_EFFICIENCY_ALPHA": (".protein_synthesis", "DEFAULT_TRANSLATION_EFFICIENCY_ALPHA"),
    "LINEAR_MEAN_RIBOSOME_LOAD_UNITS": (".protein_synthesis", "LINEAR_MEAN_RIBOSOME_LOAD_UNITS"),
    "LINEAR_TRANSLATION_RATE_UNITS": (".protein_synthesis", "LINEAR_TRANSLATION_RATE_UNITS"),
    "LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS": (".protein_synthesis", "LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS"),
    "LN_TRANSLATION_EFFICIENCY_COLUMN": (".protein_synthesis", "LN_TRANSLATION_EFFICIENCY_COLUMN"),
    "LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN": (".protein_synthesis", "LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN"),
    "LN_TRANSLATION_EFFICIENCY_UNITS": (".protein_synthesis", "LN_TRANSLATION_EFFICIENCY_UNITS"),
    "LOG2_TRANSLATION_EFFICIENCY_COLUMN": (".protein_synthesis", "LOG2_TRANSLATION_EFFICIENCY_COLUMN"),
    "LOG2_TRANSLATION_EFFICIENCY_UNITS": (".protein_synthesis", "LOG2_TRANSLATION_EFFICIENCY_UNITS"),
    "NONCODING_TRANSCRIPT_BIOTYPES": (".protein_synthesis", "NONCODING_TRANSCRIPT_BIOTYPES"),
    "PEPTIDE_TPM_COLUMN": (".protein_synthesis", "PEPTIDE_TPM_COLUMN"),
    "PROTEIN_ABUNDANCE_COLUMN": (".protein_synthesis", "PROTEIN_ABUNDANCE_COLUMN"),
    "PROTEIN_SYNTHESIS_RATE_COLUMN": (".protein_synthesis", "PROTEIN_SYNTHESIS_RATE_COLUMN"),
    "RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN": (".protein_synthesis", "RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN"),
    "RELATIVE_TRANSLATION_WEIGHT_COLUMN": (".protein_synthesis", "RELATIVE_TRANSLATION_WEIGHT_COLUMN"),
    "RELATIVE_TRANSLATION_WEIGHT_UNITS": (".protein_synthesis", "RELATIVE_TRANSLATION_WEIGHT_UNITS"),
    "SUPPORTED_ORFDATA_TRANSLATION_UNITS": (".protein_synthesis", "SUPPORTED_ORFDATA_TRANSLATION_UNITS"),
    "SUPPORTED_TRANSLATION_UNITS": (".protein_synthesis", "SUPPORTED_TRANSLATION_UNITS"),
    "SYNTHESIS_SCORING_MODES": (".protein_synthesis", "SYNTHESIS_SCORING_MODES"),
    "TRANSLATION_RATE_COLUMN": (".protein_synthesis", "TRANSLATION_RATE_COLUMN"),
    "ChainedAnnotator": (".protein_synthesis", "ChainedAnnotator"),
    "ProteinSynthesisAnnotator": (".protein_synthesis", "ProteinSynthesisAnnotator"),
    "attach_protein_synthesis_rate": (".protein_synthesis", "attach_protein_synthesis_rate"),
    "chain_annotators": (".protein_synthesis", "chain_annotators"),
    "hla_c_locus_weight": (".protein_synthesis", "hla_c_locus_weight"),
    "inv_rank_synthesis_expression": (".protein_synthesis", "inv_rank_synthesis_expression"),
    "load_orfdata_translation_table": (".protein_synthesis", "load_orfdata_translation_table"),
    "load_peptide_abundance_table": (".protein_synthesis", "load_peptide_abundance_table"),
    "normalize_transcript_id": (".protein_synthesis", "normalize_transcript_id"),
    "odds_synthesis_expression": (".protein_synthesis", "odds_synthesis_expression"),
    "predict_orfdata_translation_weights": (".protein_synthesis", "predict_orfdata_translation_weights"),
    "predict_protein_synthesis_rate": (".protein_synthesis", "predict_protein_synthesis_rate"),
    "protein_synthesis_epitope_config": (".protein_synthesis", "protein_synthesis_epitope_config"),
    "protein_synthesis_vaccine_config": (".protein_synthesis", "protein_synthesis_vaccine_config"),
    "resolve_antigen_peptide_transcripts": (".protein_synthesis", "resolve_antigen_peptide_transcripts"),
    "PURITY_EVIDENCE_SCHEMA": (".purity_evidence", "PURITY_EVIDENCE_SCHEMA"),
    "ResolvedPurityEvidence": (".purity_evidence", "ResolvedPurityEvidence"),
    "load_purity_evidence_file": (".purity_evidence", "load_purity_evidence_file"),
    "resolve_purity_evidence": (".purity_evidence", "resolve_purity_evidence"),
    "RNAFeatureEvidence": (".rna_support", "RNAFeatureEvidence"),
    "rollup_transcript_tpm_to_gene": (".proxy_expression", "rollup_transcript_tpm_to_gene"),
    "FusionAdmissionPolicy": (".fusion_input", "FusionAdmissionPolicy"),
    "antigens_from_fusions": (".fusion_input", "antigens_from_fusions"),
    "evaluate_antigen_admission": (".fusion_input", "evaluate_antigen_admission"),
    "load_fusion_input": (".fusion_input", "load_fusion_input"),
    "separate_target_antigens": (".fusion_input", "separate_target_antigens"),
    "detect_external_input_format": (".external_rescoring", "detect_external_input_format"),
    "LigandSourceClassification": (".oncovirus", "LigandSourceClassification"),
    "OncovirusCatalog": (".oncovirus", "OncovirusCatalog"),
    "OncovirusMatch": (".oncovirus", "OncovirusMatch"),
    "OncovirusProtein": (".oncovirus", "OncovirusProtein"),
    "bundled_oncovirus_fasta_path": (".oncovirus", "bundled_oncovirus_fasta_path"),
    "bundled_oncovirus_metadata": (".oncovirus", "bundled_oncovirus_metadata"),
    "classify_ranked_ligands": (".oncovirus", "classify_ranked_ligands"),
    "ligand_source": (".oncovirus", "ligand_source"),
    "load_oncovirus_catalog": (".oncovirus", "load_oncovirus_catalog"),
    "parse_viral_fasta": (".oncovirus", "parse_viral_fasta"),
    "RankedRun": (".run_state", "RankedRun"),
    "RunState": (".run_state", "RunState"),
    "rank_inputs": (".run_state", "rank_inputs"),
    "replay_saved_design": (".run_state", "replay_saved_design"),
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
