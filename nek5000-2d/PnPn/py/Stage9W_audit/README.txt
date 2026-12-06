Stage9W root-cause audit (read-only, NOT a new CFD formulation)
Dependencies: Python 3.9+ / NumPy / SciPy; all existing NekPhysalis modules bundled.
Run from the main research directory, after unzip -n:
python3 Stage9W_audit/Stage9W_rootcause_audit.py --baseline ORIGINAL_PHYSALIS_9R_COMBINED_32_FULL --out ORIGINAL_PHYSALIS_9W_READONLY_AUDIT

Optional --field LABEL=path/to/set0.f00004 (repeatable) adds wall diagnostics for an archived field.
E.g. --field U2=ORIGINAL_PHYSALIS_9U_FOUR_32_FULL/P8_U_GLOBAL_2/set0.f00004
No case is modified. Existing output directory is rejected.
The supplied verified JSON includes the actual 9R t=0.4 and 0.8, 9U final fields, and 9M, 9N, 9S comparisons.
BF radial derivative is extrapolated from stored BF shell samples (not re-interpolated from the original BF binary).
Wall momentum compatibility is a necessary exact no-slip identity, not an assembled weak solver residual.
Spatial momentum residual omits time derivative. Direct feedback matrix holds free nodes fixed and anchors cage pressure mean.
Frozen target and streamfunction candidates are NOT full CFD results.
Tested with actual 9R archive restored, 166 input hashes verified. No MPI compilation or runtime required.
