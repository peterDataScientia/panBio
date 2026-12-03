# Changelog

## 0.4.4 — Native-component MolProbity composite score
Replace the unavailable legacy full MolProbity command with a clearly labeled composite score, using the CCTBX 2025.11 published formula and native Ramalyze, Rotalyze and Clashscore2 results. Automatically execute any required components once. Report missing components rather than fabricate a score. Retain Cβ validation, publication figures and the existing runtime release. This score is not full MolProbity validation or measured crystallographic resolution.

## 0.4.3 — All-atom publication graphics
Add Figentra-styled 600 dpi PNG figures from native CCTBX reports: Ramachandran scatter, rotamer score distribution, clash-overlap rank plot, Cβ deviation profile, and six whole-model comparison plots. Export native metric summary, plotted CSV data, figure captions and a publication ZIP. Missing or inconsistent reports are flagged instead of fabricated. Native engine settings and the existing raw-report archive are unchanged. Native Ramachandran scatter does not imply reference-density contours.

## 0.4.2 — Batch native validation
Validate 1–20 independent single-model PDB files sequentially (60 MiB total input), isolate model failures, show batch progress, and export per-model reports plus a combined ZIP with execution-status CSV. Preserve native CCTBX runtime and engine settings.

## 0.4.1 — GitHub-hosted native runtime
Restore lightweight Streamlit pip deployment. Build CCTBX 2025.11 and reference libraries on GitHub Actions, pack and relocate the runtime, and publish checksum-verified release assets only after matching the native 1UBQ benchmark. All-atom validation installs the runtime on demand; model files remain on the application server. Live Streamlit resource compatibility is not yet verified.

## 0.4.0 — Comparative structure, functional pockets and all-atom validation
Add multi-model structural comparison, mapped active-site distances and torsions, local RMSD, bulk residue selection, DoGSite3 remote pocket prediction, functional residue ranking and comprehensive ZIP exports. Export quantitative Figentra PNG figures at 600 dpi. Add native CCTBX/MolProbity rotamer and Clashscore2 validation with version-matched Conda reference data and scientific report checks. Native 1UBQ Docker and Conda benchmarks passed; production Streamlit execution remains to be confirmed. Pocket predictions and geometric contacts are not experimental binding evidence.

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
