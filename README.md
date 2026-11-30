# PanBio — Molecular Structure Intelligence

Version **0.3.1** | SVG-first scientific web application.

PanBio connects coordinate-derived protein annotations with explanations for computational chemists. PanBio accepts PDB uploads or RCSB PDB identifiers, runs the installed DSSP engine, displays residue assignments, identifies beta-bridge orientation, and exports SVG and CSV. It also screens protein atom coordinates for selected geometric contacts. The integrated research and teaching preview now includes a linked 3Dmol viewer, structural element tables, topology and strand-relationship SVG, geometric beta-turn candidates, Ramachandran and ASA plots, interaction inspection, and bounded trajectory analysis.

## Run
Linux/macOS with Python 3.11+ and DSSP installed (4 recommended):
```sh
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
mkdssp --version
streamlit run app.py
```
Windows: use WSL2 or Docker.
```sh
docker build -t panbio .
docker run --rm -p 8501:8501 panbio
```
Open http://localhost:8501. Choose a PDB ID (e.g. 1HCK), or upload a PDB file.

## Scientific methods
DSSP assignments are calculated from the supplied coordinates, not predicted from sequence. Classic DSSP bridge partner labels distinguish parallel (lowercase) and antiparallel (uppercase) relationships; a strand may participate in both. Unassigned residues are not automatically proven flexible. DSSP T indicates a hydrogen-bonded turn, not a full classification of beta-turn types. Chain breaks are preserved. DSSP hydrogen-bond candidates are backbone estimates using its empirical energy model, not experimental interaction energies.

Geometric screening reports candidate salt bridges (charged side-chain N/O ≤ 4 Å), nonpolar side-chain carbon contacts (≤ 4.5 Å), and cysteine S–S contacts (≤ 2.3 Å). These are screening rules, not free energies or proof of bonds. Protonation, burial, alternate conformers, and solvent are not fully resolved. Only standard protein residues and the first model are used for geometric screening. The legacy PDB format and classic DSSP limit the supported input size/chain identifiers; mmCIF, biological-assembly reconstruction, full ligand chemistry, side-chain hydrogen-bond analysis, full beta-turn library and thermodynamic stability are not implemented. The restricted geometric beta-turn candidate rules are described in the app.

References:
- Kabsch & Sander (1983), https://doi.org/10.1002/bip.360221211
- DSSP: https://github.com/PDB-REDO/dssp
- RCSB PDB: https://www.rcsb.org/

## Verification
Run `python -m unittest discover -s tests -v`. Unit fixtures check the classic DSSP parser, orientation, candidate H-bonds and SVG. CI additionally runs a downloaded experimental structure through mkdssp. The new tests exercise SVGs, grouped bridge evidence, turn templates, safe viewer HTML and rigid-translation MD invariance. Deployment and real-trajectory verification remain separate validation steps.

## Streamlit Community Cloud
`packages.txt` installs DSSP and libcifpp-data. If the system Chemical Component Dictionary is unavailable, PanBio retrieves official RCSB CCD entries for the input's residue and ligand codes and retries DSSP with an explicit `--components` file when supported, otherwise using a temporary `LIBCIFPP_DATA_DIR` and working directory. PanBio probes `--version` and `--help`, uses classic `.dssp` output, and displays the detected engine version. DSSP 2/3 use legacy input/output flags and do not support this CCD recovery. If dictionary recovery fails, PanBio reports the engine diagnostics rather than inventing annotations. No guessed chemical definitions are used. Network access to RCSB is required for this fallback; unknown custom residue codes may require an externally prepared dictionary. Reboot the app after updating dependencies.

## Integrated modules
- **Structure explorer:** 3Dmol.js WebGL cartoon, sticks and C-alpha trace; DSSP colouring, linked element selection, non-water hetero atoms and PNG screenshot. CDN access required; static SVG remains available without WebGL.
- **Secondary structure and sheets:** sequence topology, structural elements with actual residue ranges, N→C strand arrows, grouped and individual DSSP bridge relationships, SVG/CSV exports.
- **Loops and turns:** four-residue, peptide-connected geometric candidates, central non-helical geometry, C-alpha end distance <7 Å, five classical templates (I/II/I'/II'/VIII); cis peptides and other geometries remain unclassified. See https://pmc.ncbi.nlm.nih.gov/articles/PMC3357447/.
- **Interactions:** inspect actual residue/atom pairs from DSSP backbone candidates and distance-based geometric screens. No inferred binding energies.
- **Geometry:** coordinate-derived phi/psi, absolute DSSP ASA, C-alpha B-factors, Ramachandran SVG plus separate empirical Top8000 assessment; no independently validated numerical equivalence or free-energy model.
- **MD trajectories:** matching PDB/GRO topology and XTC/TRR/DCD; protein-only, C-alpha alignment to first sampled frame, RMSD, RMSF, mass-weighted Rg about the centre of mass and optional simplified DSSP with CSV and SVG exports. Distances in nm. PBC corrections must be performed externally. Limits: 15 MB topology, 200 MB trajectory, 100,000 total atoms, 20,000 protein atoms, 500 sampled frames. See https://mdtraj.readthedocs.io/en/stable/analysis.html.
- **Learning:** explanations and scope limitations in each module.

## Phase 1 structural verification
Run `python -m validation.benchmark` to benchmark seven experimental PDB structures, compare raw DSSP extraction against Biopython, cross-check cysteine distances and preserve all diagnostics. See [validation protocol](validation/README.md) and [workflow results](https://github.com/peterDataScientia/panBio/actions/workflows/validation.yml). This is implementation verification, not independent scientific validation.

## Backbone stereochemistry (experimental assessment)
The Structural geometry page adds a first-model canonical-residue coordinate audit independent of DSSP, with separate phi, psi and incoming omega, cis/trans/twisted flags, and assessment coverage. Missing/disordered defining backbone atoms are conservatively skipped; peptide connectivity is screened by explicit first-model TER boundaries and C–N distance (0.9–1.8 Å) between adjacent parsed canonical residues. Reused residue identifiers across TER are excluded from torsion calculation. Noncanonical/alternate conformer reconstruction is not supported. The torsion inspector highlights four defining atoms in the 3D viewer. Boundary values ±30 and ±150 are treated as twisted. This is not an all-atom clashscore implementation.

Enabled-by-default, optional Top8000 assessment retrieves the six unmodified Richardson Lab reference grids at pinned commit 7b0c33dd2885380f44c49ede639d84d5e87abad9, verifies Git blob digests and uses periodic bilinear interpolation. Sparse grid bins are zero-filled as in CCTBX. Category precedence: Gly, Pro (incoming omega cis-like if |omega|<90), pre-Pro, Ile/Val, general. Favored score >=0.02; allowed lower limits: general 0.0005, cis-Pro 0.002, others 0.001. The plotted SVG shows grid-cell regions, not exact interpolated contour lines. If retrieval or verification fails, no assessment is generated. The reference scores are empirical contour values, not probabilities of a model being correct or free energies.

References: Williams et al. (2018), https://doi.org/10.1002/pro.3330; CCTBX implementation https://github.com/cctbx/cctbx_project/blob/master/mmtbx/validation/ramalyze.py; reference data © Richardson Laboratory and contributors, CC BY 4.0, https://github.com/rlabduke/reference_data. Independent comparison against CCTBX/wwPDB and real-structure tests are required before claiming validated numerical equivalence. No full MolProbity score, hydrogen placement, clashscore, or rotamer validation is implemented by this change.

## Figentra figure styling
Quantitative plots use Figentra 0.2.0 directly: 130 × 100 mm, DejaVu Sans, 15 pt bold axis labels, 12 pt bold ticks, 2 pt spines/ticks, 6 pt outward ticks, no grid, white background, editable SVG text. Sidebar controls adjust quantitative plot dimensions, font scale and data colour. Native sequence/topology diagrams use the same font and bold high-contrast text while retaining semantic dimensions. Plot titles and methods remain in the surrounding app; reference grid regions are rendered as vector polygons. Scientific calculations are unchanged.
