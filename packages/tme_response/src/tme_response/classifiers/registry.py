"""Declarative classifier registry and selection utilities for `tme_response`."""

from __future__ import annotations

from typing import Sequence
from returns.result import Failure, Result, Success

from .deconvolution import DeconvClassifierResources, make_consensus_meta42_classifier
from .protocol import BiomarkerClassifier
from .published import build_comparator_classifiers
from .supervised_panels import build_supervised_panel_classifiers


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
