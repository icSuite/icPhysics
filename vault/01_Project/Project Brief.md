# Project Brief

Last reviewed: 2026-12-04

## Purpose

`icPhysics` provides one lightweight, tested implementation of the physical
calculations that must be identical in icBuilder's IMAGE production pipeline
and icAnalyzer's VAE and Monte-Carlo experiments.

It prevents shared equations from being copied between projects and prevents
icBuilder's heavy pipeline dependencies from propagating into icAnalyzer.

## Intended consumers

- `icBuilder`: prepares IMAGE observations and produces staged precipitation
  and conductance products.
- `icAnalyzer`: propagates sampled observations and energy through the same
  physical equations when constructing conductance ensembles.

## Proposed scope

- IMAGE camera-response and SI12 proton-correction calculations;
- WIC/SI13 ratio-based electron energy and flux;
- the published Zhang--Paxton (2008) model and coefficients, plus the
  IMAGE-specific collapsed estimate, lookup, and sampling definition;
- Robinson Hall/Pedersen conductance and uncertainty propagation;
- simple public array-based APIs and numerical reference tests.

## Out of scope

- reading, calibrating, background-correcting, binning, or plotting images;
- coordinate conversion, orbit processing, multiprocessing, and product I/O;
- downloading or assigning historical Kp to IMAGE frames;
- VAE architecture, training, reconstruction, covariance estimation, or data
  assimilation;
- general-purpose framework abstractions not required by current equations.

## Desired outcome

A small installable package that both consuming projects can use without
duplicating equations or importing each other's dependency stacks. Each public
calculation is documented by units and assumptions and verified against its
current icBuilder reference implementation before adoption.

## Repository position

The package now owns the shared scientific implementations used by icBuilder
and icAnalyzer, including the verified Zhang--Paxton transcription previously
maintained in the standalone `ZhangPaxton2008` repository.
