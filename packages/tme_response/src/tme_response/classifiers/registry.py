"""Declarative classifier registry and selection utilities for `tme_response`."""

from __future__ import annotations

from typing import Final, Literal, Sequence, assert_never, cast, get_args
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

from .deconvolution import (
    DECONV_HYBRID_PREDICTOR_ID,
    DECONV_PREDICTOR_ID,
    DeconvClassifierResources,
    make_consensus_meta42_classifier,
    make_consensus_meta42_hybrid_classifier,
)
from .example_classifier import make_example_pytorch_classifier
from .protocol import BiomarkerClassifier
from .published import build_comparator_classifiers
from .random_gene_ml import build_random_gene_ml_classifiers
from .supervised_panels import build_supervised_panel_classifiers
from .weighted_biomarkers import (
    ELASTICNET_DECONV_ID,
    RF_DECONV_ID,
    build_all_l2_panel_classifiers,
    build_elasticnet_panel_classifiers,
    build_rf_panel_classifiers,
    build_simple_weighted_panel_classifiers,
    expand_with_weighted_variant_names,
)

ClassifierPreset = Literal[
    "simple_competitors",
    "simple_with_weighted",
    "random_gene_ml",
    "comparators",
    "supervised_panels",
    "comparators_and_supervised",
    "l2_panels",
    "elasticnet_panels",
    "rf_panels",
    "all_weighted",
    "paired_weighted",
    "all_32",
    "all_47",
]

CLASSIFIER_PRESETS: Final[tuple[ClassifierPreset, ...]] = cast(
    tuple[ClassifierPreset, ...],
    get_args(ClassifierPreset),
)

DECONV_PREDICTOR_NAMES: Final[frozenset[str]] = frozenset({
    DECONV_PREDICTOR_ID,
    DECONV_HYBRID_PREDICTOR_ID,
    ELASTICNET_DECONV_ID,
    RF_DECONV_ID,
})

DECONV_PRESETS: Final[frozenset[ClassifierPreset]] = frozenset({
    "all_32",
    "all_47",
    "elasticnet_panels",
    "rf_panels",
    "all_weighted",
    "paired_weighted",
})

DEFAULT_SIMPLE_COMPETITORS: Final[tuple[str, ...]] = (
    "TMB_Genomic",
    "Gene_CD274",
    "Gene_PDCD1",
    "Gene_CD8A",
    "Gene_CXCL9",
    "CYT",
    "Ayers_IFNG_6",
    "Ayers_GEP",
)


def build_simple_competitor_classifiers() -> tuple[BiomarkerClassifier, ...]:
    """Construct the default 8-biomarker lightweight competitor group (TMB, single genes, CYT, IFNG-6, GEP)."""
    by_name = {c.predictor_name: c for c in build_comparator_classifiers()}
    return tuple(by_name[name] for name in DEFAULT_SIMPLE_COMPETITORS if name in by_name)


def build_all_32_classifiers(
    deconv_resources: DeconvClassifierResources,
) -> tuple[BiomarkerClassifier, ...]:
    """Construct all 32 canonical benchmark classifiers (31 comparators + `Deconvolution_Inference_Our`)."""
    return (
        *build_comparator_classifiers(),
        make_consensus_meta42_classifier(deconv_resources),
    )


def build_all_47_classifiers(
    deconv_resources: DeconvClassifierResources,
) -> tuple[BiomarkerClassifier, ...]:
    """Construct all 47 classifiers (31 fixed comparators + 15 supervised panels + `Deconvolution_Inference_Our`)."""
    return (
        *build_comparator_classifiers(),
        *build_supervised_panel_classifiers(),
        make_consensus_meta42_classifier(deconv_resources),
    )


def collect_required_genes(classifiers: Sequence[BiomarkerClassifier]) -> frozenset[str]:
    """Collect the exact union of gene expression columns needed across a classifier list."""
    acc: set[str] = set()
    for clf in classifiers:
        acc.update(clf.required_genes)
    return frozenset(acc)


def select_classifiers_by_name(
    classifiers: Sequence[BiomarkerClassifier],
    names: Sequence[str],
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    """Select an ordered subset of classifiers by `predictor_name`, failing cleanly on unknown IDs."""
    by_name = {c.predictor_name: c for c in classifiers}
    requested = [n.strip() for n in names if n.strip()]
    if not requested:
        return Failure("Empty classifier name list passed to select_classifiers_by_name.")
    missing = [n for n in requested if n not in by_name]
    if missing:
        return Failure(f"Unknown predictor_name(s): {missing}. Available: {sorted(by_name.keys())}")
    return Success(tuple(by_name[n] for n in requested))


def build_full_classifier_catalog(
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
) -> tuple[BiomarkerClassifier, ...]:
    """Construct the complete deduplicated catalog of published, L2, ElasticNet, RF, and Meta42 classifiers."""
    deconv_pair: tuple[BiomarkerClassifier, ...] = deconv_resources.map(
        lambda res: (
            make_consensus_meta42_classifier(res),
            make_consensus_meta42_hybrid_classifier(res),
        )
    ).value_or(())
    ordered_candidates: tuple[BiomarkerClassifier, ...] = (
        *build_comparator_classifiers(),
        *build_random_gene_ml_classifiers(),
        # [INTEGRATION STEP 7 — Catalog Registration (see classifiers/example_classifier.py)]:
        # Registering a new `ClassifierSpec` inside `build_full_classifier_catalog()` makes it
        # discoverable by `run_classifier_benchmark.py --list-classifiers` and selectable via
        # `--classifier Example_PyTorch_Classifier` (with optional `--vs-simple`), while leaving
        # locked manuscript presets (`all_32`, `all_47`) completely unchanged.
        make_example_pytorch_classifier(),
        *build_all_l2_panel_classifiers(),
        *build_elasticnet_panel_classifiers(deconv_resources),
        *build_rf_panel_classifiers(deconv_resources),
        *deconv_pair,
    )
    by_name: dict[str, BiomarkerClassifier] = {}
    for clf in ordered_candidates:
        if clf.predictor_name not in by_name:
            by_name[clf.predictor_name] = clf
    return tuple(by_name.values())


def resolve_classifier_selection(
    preset: ClassifierPreset = "comparators",
    target_names: Sequence[str] = (),
    include_simple_competitors: bool = False,
    include_weighted_variants: bool = False,
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
    extra_classifiers: Sequence[BiomarkerClassifier] = (),
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    """Resolve an explicit classifier tuple from a preset or specific target IDs (+ optional weighted/simple variants)."""
    cleaned_targets = tuple(dict.fromkeys(n.strip() for n in target_names if n.strip()))

    if cleaned_targets:
        catalog: tuple[BiomarkerClassifier, ...] = (
            *build_full_classifier_catalog(deconv_resources),
            *extra_classifiers,
        )
        known_ids = frozenset(c.predictor_name for c in catalog) | DECONV_PREDICTOR_NAMES
        expanded_targets = (
            expand_with_weighted_variant_names(cleaned_targets, known_predictor_names=known_ids)
            if include_weighted_variants
            else cleaned_targets
        )
        needs_deconv = [n for n in expanded_targets if n in DECONV_PREDICTOR_NAMES]
        if needs_deconv and deconv_resources == Nothing:
            return Failure(
                f"Classifier(s) {needs_deconv} require Consensus-Meta42 DeconvClassifierResources "
                "(set TME_DATA_DIR or pass --meta42-deconv-dir)."
            )
        ordered_names = (
            (*expanded_targets, *(c for c in DEFAULT_SIMPLE_COMPETITORS if c not in expanded_targets))
            if include_simple_competitors
            else expanded_targets
        )
        return select_classifiers_by_name(catalog, ordered_names)

    match preset:
        case "simple_competitors":
            base: tuple[BiomarkerClassifier, ...] = build_simple_competitor_classifiers()
        case "simple_with_weighted":
            base = (
                *build_simple_competitor_classifiers(),
                *build_simple_weighted_panel_classifiers(),
            )
        case "random_gene_ml":
            rg_base = build_random_gene_ml_classifiers()
            base = (*rg_base, *build_simple_competitor_classifiers()) if include_simple_competitors else rg_base
        case "comparators":
            base = build_comparator_classifiers()
        case "supervised_panels":
            base = (
                (*build_supervised_panel_classifiers(), *build_simple_competitor_classifiers())
                if include_simple_competitors
                else build_supervised_panel_classifiers()
            )
        case "comparators_and_supervised":
            base = (*build_comparator_classifiers(), *build_supervised_panel_classifiers())
        case "l2_panels":
            base = (
                (*build_all_l2_panel_classifiers(), *build_simple_competitor_classifiers())
                if include_simple_competitors
                else build_all_l2_panel_classifiers()
            )
        case "elasticnet_panels":
            en_base = build_elasticnet_panel_classifiers(deconv_resources)
            base = (*en_base, *build_simple_competitor_classifiers()) if include_simple_competitors else en_base
        case "rf_panels":
            rf_base = build_rf_panel_classifiers(deconv_resources)
            base = (*rf_base, *build_simple_competitor_classifiers()) if include_simple_competitors else rf_base
        case "all_weighted":
            deconv_l2: tuple[BiomarkerClassifier, ...] = deconv_resources.map(
                lambda res: (make_consensus_meta42_classifier(res),)
            ).value_or(())
            base = (
                *build_all_l2_panel_classifiers(),
                *deconv_l2,
                *build_elasticnet_panel_classifiers(deconv_resources),
                *build_rf_panel_classifiers(deconv_resources),
            )
        case "paired_weighted":
            deconv_pub: tuple[BiomarkerClassifier, ...] = deconv_resources.map(
                lambda res: (make_consensus_meta42_classifier(res),)
            ).value_or(())
            base = (
                *build_comparator_classifiers(),
                *deconv_pub,
                *build_all_l2_panel_classifiers(),
                *build_elasticnet_panel_classifiers(deconv_resources),
                *build_rf_panel_classifiers(deconv_resources),
            )
        case "all_32":
            match deconv_resources:
                case Some(res):
                    base = build_all_32_classifiers(res)
                case _:
                    return Failure(
                        "Preset 'all_32' requires Consensus-Meta42 DeconvClassifierResources "
                        "(set TME_DATA_DIR, pass --meta42-deconv-dir, or choose e.g. --preset comparators)."
                    )
        case "all_47":
            match deconv_resources:
                case Some(res):
                    base = build_all_47_classifiers(res)
                case _:
                    return Failure(
                        "Preset 'all_47' requires Consensus-Meta42 DeconvClassifierResources "
                        "(set TME_DATA_DIR, pass --meta42-deconv-dir, or choose e.g. --preset comparators_and_supervised)."
                    )
        case _ as unreachable:
            assert_never(unreachable)

    dedup_base: dict[str, BiomarkerClassifier] = {}
    for c in (*base, *extra_classifiers):
        if c.predictor_name not in dedup_base:
            dedup_base[c.predictor_name] = c
    return Success(tuple(dedup_base.values()))
