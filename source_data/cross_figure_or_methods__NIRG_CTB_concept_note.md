# NIRG-CTB concept note

Generated: 2026-07-06 07:59:05

## Why the old logic still looked like ordinary pure bioinformatics

The existing HS NIRG project already has a complete nine-figure computational evidence system, but its narrative still resembles a familiar public-database pipeline if presented as bulk differential expression, machine-learning feature selection, immune analysis, TWAS, CellChat, virtual perturbation and spatial validation in sequence. That old logic is vulnerable because each module can be viewed as a separate candidate-gene layer rather than as one testable computational question. It also invites reviewers to ask for clinical diagnostic validation, causal perturbation experiments or protein-level tissue confirmation that the current public-data-only project cannot provide.

The current project should therefore not be upgraded by adding more plots or more drug-prediction tables. The stronger route is to turn the existing evidence layers into a benchmark framework with explicit transfer tasks, negative controls, scoring rules and failure-mode reporting.

## Definition of NIRG-CTB

NIRG-CTB, Neurogenic Inflammation Context Transferability Benchmark, is a computational benchmark/resource framework for testing whether a predefined neurogenic inflammation-related gene axis retains interpretable signal across disease, molecular-axis, cell-context, spatial, perturbation and genetic-transcriptomic evidence layers in hidradenitis suppurativa.

In this framing, the frozen NIRG gene set is not treated as a discovered biomarker panel. It is treated as a curated axis to be stress-tested. The output is not a statement that specific genes are causal or clinically diagnostic. The output is a structured map of where the NIRG axis transfers, where it fails, and which candidate genes or contexts deserve experimental follow-up.

## Central question

Can a predefined neurogenic inflammation-related gene axis in HS show disease-specific and context-transferable signal across bulk tissue, single-cell cell populations, spatial niches, virtual perturbation outputs and genetic-transcriptomic association layers, compared with matched control axes and explicit failure modes?

## Central hypothesis

The working hypothesis is that the NIRG axis will show partial but measurable transfer from tissue-level HS signal into selected single-cell and spatial contexts, while negative-control axes and cross-disease controls will expose which parts of the signal reflect general inflammation, platform effects or low-detection artifacts. This is a benchmark hypothesis, not a causal mechanism claim.

## Novelty statement

The novelty is the construction of a disease-axis context-transferability benchmark for HS neurogenic inflammation. Instead of reporting a conventional list of candidate genes, the revised manuscript would define seven measurable transfer and failure metrics: DSS, ASS, CTS, STS, PCS, GASS and FMS. The manuscript becomes a benchmark/resource paper that evaluates context transferability and evidence stability across multiple public-data layers.

## Why this is not a biomarker paper

The current data do not include prospective clinical samples, locked clinical thresholds, independent multi-platform external diagnostic validation, decision-curve assessment or clinical workflow validation. Therefore Figure 3 can support candidate signature screening and calibration-risk benchmarking, but it cannot establish a clinical diagnostic biomarker.

## Why this can be positioned as a computational benchmark/resource paper

The benchmark identity is supported by a frozen input axis, predefined public datasets, cross-disease controls, negative controls, standardized metrics, source-data linkage, failure-mode reporting and reproducible figure-source tables. These are the features that make the project more than a collection of database analyses. The benchmark value is in the evaluation framework and reusable evidence map, not in claiming that the computational candidates are already validated biology.

## What it still cannot prove

NIRG-CTB cannot prove causal genes, clinical biomarkers, therapeutic targets, protein localization, real knockout or overexpression effects, or drug efficacy. It can only support candidate prioritization, context-transfer patterns, computational concordance, genetic-transcriptomic association support and failure-mode-aware hypotheses for later validation.
