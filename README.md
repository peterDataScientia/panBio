# PanBio — Molecular Structure Intelligence

Version **0.1.2** | SVG-first scientific web application.

PanBio connects coordinate-derived protein annotations with explanations for computational chemists. This first release accepts PDB uploads or RCSB PDB identifiers, runs the installed DSSP engine, displays residue assignments, identifies beta-bridge orientation, and exports SVG and CSV. It also screens protein atom coordinates for selected geometric contacts.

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

Geometric screening reports candidate salt bridges (charged side-chain N/O ≤ 4 Å), nonpolar side-chain carbon contacts (≤ 4.5 Å), and cysteine S–S contacts (≤ 2.3 Å). These are screening rules, not free energies or proof of bonds. Protonation, burial, alternate conformers, and solvent are not fully resolved. Only standard protein residues and the first model are used for geometric screening. The legacy PDB format and classic DSSP limit the supported input size/chain identifiers; mmCIF, biological-assembly reconstruction, 3D viewer, general ligand interactions, MD trajectories and beta-turn subtype classification are future work.

References:
- Kabsch & Sander (1983), https://doi.org/10.1002/bip.360221211
- DSSP: https://github.com/PDB-REDO/dssp
- RCSB PDB: https://www.rcsb.org/

## Verification
Run `python -m unittest discover -s tests -v`. Unit fixtures check the classic DSSP parser, orientation, candidate H-bonds and SVG. CI additionally runs a downloaded experimental structure through mkdssp. A successful deployment or real-structure validation is not implied by this commit.

## Streamlit Community Cloud
`packages.txt` installs DSSP and libcifpp-data. If the system Chemical Component Dictionary is unavailable, PanBio retrieves official RCSB CCD entries for the input's residue and ligand codes and retries DSSP with an explicit `--components` file when supported, otherwise using a temporary `LIBCIFPP_DATA_DIR` and working directory. PanBio probes `--version` and `--help`, uses classic `.dssp` output, and displays the detected engine version. DSSP 2/3 use legacy input/output flags and do not support this CCD recovery. If dictionary recovery fails, PanBio reports the engine diagnostics rather than inventing annotations. No guessed chemical definitions are used. Network access to RCSB is required for this fallback; unknown custom residue codes may require an externally prepared dictionary. Reboot the app after updating dependencies.
