# PanBio Phase 1 verification

Run from the repository root with the dependencies and mkdssp installed:

    python -m validation.benchmark --output validation/results

Seven experimental PDB entries were chosen for their expected contrasting features. These are predefined qualitative smoke checks, not numerical ground truth. Each downloaded PDB is retained with SHA-256, raw DSSP output, all extracted CSVs, vector figures, structured diagnostics and a summary report. A structure is marked PASS only when all predefined checks pass; errors and mismatches are retained, not excluded.

## Evidence levels

1. Parser implementation verification: Biopython independently parses the same DSSP output. Residue keys, amino acid, DSSP code, absolute ASA, and donor-side hydrogen-bond candidates must agree exactly.
2. Structural consistency: every residue belongs to one element; bridge and hydrogen-bond endpoints exist; grouped bridge counts are conserved; geometric turn candidates meet the declared distance rule. SVGs parse as XML; generated viewer HTML is checked, not rendered.
3. Coordinate cross-check: disulfide distances are independently enumerated over all cysteine SG pairs and compared against the neighbour search. Deposited PDB SSBOND entries are reported separately; they can include symmetry mates or other differences.
4. Descriptive cross-check: circular angular deviations between Bio.PDB peptide torsions and raw DSSP phi/psi are reported without a post-hoc acceptance cutoff.
5. Pending independent scientific validation: PROMOTIF or other curated beta-turn and strand references; ChimeraX/VMD interaction comparison with matched definitions; MolProbity Ramachandran classifications; GROMACS RMSD/RMSF/Rg using identical selection and PBC processing; browser testing.

No claim of thermodynamic stability, accuracy of the DSSP algorithm itself, or full scientific validation is made. The validation workflow provides downloadable artifacts even on failure. No generated benchmark results are committed until actual execution.
