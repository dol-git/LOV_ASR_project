# Historical GENESIS inputs and post-run checks

These files record selected methods as of 2026-12-15. They retain the original run-relative paths. To reuse them, reconstruct the run layout with the corresponding PSF, PDB, CHARMM parameters, FMC streams and prior equilibration state. The working copies of trajectories, restarts, run logs and several analysis arrays were removed without a new backup. Existing checksum lists describe the earlier datasets. Exact frame analysis requires independent copies. New simulations can produce different frames.

| Directory | Order and settings | Output and use |
| --- | --- | --- |
| conventional | Ancestral eq3_A restart followed by INP1 through INP5 at 2.5 fs | Each segment writes the restart for the next. INP3 specifies 240,000 steps (600 ps) despite a 200 ps comment. These are configured durations only. |
| hmr | WT and ancestral eq3 to HMR equilibration, then INP_hmr production | HMR restart to production DCD and restart. WT production specifies 2,500,000 steps at 4 fs. The WT launcher omits the account and takes GENESIS_BIN from the environment. |
| grest | HMR equilibration restart to replica equilibration and four-replica production | The 50 ns inputs write replica DCD, REM, logs and restart files. The 1 ns examples require earlier pilot restarts. See the [exchange review](../../docs/grest_analysis.md). |
| mutant | eq2 restart to eq3 to prod10ns | All nine production input files matched byte for byte. All nine SPDYN logs reported GENESIS 2.2.0 and step 2,500,000 at 4 fs per step. The active fields specify system_normal.psf and hydrogen_mr = YES despite the preparation comments. Verify masses before reuse. |
| shared/scripts | Separate preparation workflow with runtime QC, PSF utilities and restart reader | runtime_qc.py expects system_hmr.psf and matching run files. Do not apply that assumption to the mutant input pair above. |

Other production builds remain unconfirmed. See [software records](../../docs/software_environment.md) and [analysis methods](../README.md). The checksums cover only this snapshot.
