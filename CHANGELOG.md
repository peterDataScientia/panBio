# Changelog

## 0.3.1 — Figentra publication style
Use Figentra 0.2.0 for quantitative SVG plots, editable text, configurable canvas, font scale and data colour. Preserve native topology and sequence graphics with high-contrast DejaVu Sans typography.

## 0.3.0 — Backbone stereochemistry
Add separate phi, psi and incoming omega extraction, explicit TER boundary checks, cis/trans/twisted classification, six pinned and checksum-verified Top8000 reference grids, per-residue empirical scores, coverage reporting, and four-atom inspection in the 3D viewer. Preserve SVG/CSV export. Independent CCTBX equivalence, all-atom clashscore and rotamer validation remain outside this release.

## 0.2.1
Return escaped viewer HTML, avoid all-residue stick overlay in overview, verify topology atom count before protein slicing and compute mass-weighted radius of gyration about the true centre of mass. Add unequal-mass regression test.

## 0.2.0 — Integrated research and teaching preview
Add interactive DSSP-coloured 3D structure viewer, linked element and interaction selection, scientific topology and strand relationship SVGs, restricted beta-turn candidate classification, Ramachandran/ASA/B-factor geometry, and bounded MDTraj trajectory observables. Add regression tests for structural grouping, plots, templates, HTML and rigid-body translation. Not a validated thermodynamic or complete interaction platform.

## 0.1.2
Detect DSSP version and supported CLI options; avoid unsupported `--components` on older DSSP 4, try a private libcifpp resource directory, recover from unsupported output-format options, and report engine version and diagnostics. Add mocked regression coverage for legacy and modern invocations.

## 0.1.1
Fix missing chemical component dictionary on cloud hosts by installing libcifpp-data and retrieving input-specific official RCSB CCD definitions on dictionary failure. Add forced-fallback integration test.

## 0.1.0
Initial SVG-first implementation: PDB input, DSSP residue and beta-bridge analysis, geometric protein contact candidates, exports and CI tests. Real-structure validation pending CI.
