"""Unified `BiomarkerClassifier` typeclass and classifier builders for `tme_response`."""

from .deconvolution import (
    DECONV_HYBRID_PREDICTOR_ID,
    DECONV_PREDICTOR_ID,
    META42_STATE_COLS,
    SHARED_SUPERVISED_C_GRID,
    DeconvClassifierResources,
    FittedDeconvMeta42Model,
    FittedDeconvPlatformStats,
    SingleCellReferenceMatrix,
    deconvolve_rows_instaprism_em,
    load_consensus_meta42_resources,
    make_consensus_meta42_classifier,
    make_consensus_meta42_hybrid_classifier,
)
from .protocol import (
    BiomarkerClassifier,
    CalibrationParams,
    ClassifierSpec,
    FittedClassifierArtifact,
    ModalityRequirement,
    apply_calibration_head,
    build_calibrated_prediction_result,
    filter_cohort_to_modality_coverage,
    fit_calibration_head,
)
from .published import (
    FittedPublishedModel,
    build_comparator_classifiers,
)
from .registry import (
    build_all_32_classifiers,
    build_all_47_classifiers,
    collect_required_genes,
    select_classifiers_by_name,
)
from .supervised_panels import (
    FittedSupervisedPanelModel,
    build_supervised_panel_classifiers,
    make_supervised_gene_panel_classifier,
)

__all__ = [
    "BiomarkerClassifier",
    "CalibrationParams",
    "ClassifierSpec",
    "DECONV_HYBRID_PREDICTOR_ID",
    "DECONV_PREDICTOR_ID",
    "DeconvClassifierResources",
    "FittedClassifierArtifact",
    "FittedDeconvMeta42Model",
    "FittedDeconvPlatformStats",
    "FittedPublishedModel",
    "FittedSupervisedPanelModel",
    "META42_STATE_COLS",
    "ModalityRequirement",
    "SHARED_SUPERVISED_C_GRID",
    "SingleCellReferenceMatrix",
    "apply_calibration_head",
    "build_all_32_classifiers",
    "build_all_47_classifiers",
    "build_calibrated_prediction_result",
    "build_comparator_classifiers",
    "build_supervised_panel_classifiers",
    "collect_required_genes",
    "deconvolve_rows_instaprism_em",
    "filter_cohort_to_modality_coverage",
    "fit_calibration_head",
    "load_consensus_meta42_resources",
    "make_consensus_meta42_classifier",
    "make_consensus_meta42_hybrid_classifier",
    "make_supervised_gene_panel_classifier",
    "select_classifiers_by_name",
]
