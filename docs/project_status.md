# Project Status

Updated December 31, 2026.

| Area | Documented progress | Remaining work |
|---|---|---|
| ASR | Four MAFFT strategies, phylogenetic comparison and indel-aware reconstruction completed | Consolidate source accessions, filtering counts and database releases |
| Construct design | Six extant/ancestral constructs prepared across AsLOV2, YtvA and EL222 | Maintain construct-to-tree and reference-boundary correspondence |
| AsLOV2 experiments | Temperature-dependent dark recovery measured for both parents and their reciprocal mutants | Check repeatability and the sensitivity of fitted parameters to the temperature range |
| Historical HMR | WT and Anc production trajectories analyzed | Independent repeats and mapping validation |
| WT157 and mutant MD | Rebuilt WT157 reference documented. Production complete for all nine mutant systems | Assess reproducibility |
| gREST | Four-replica 50 ns exchange set per system and earlier 10 ns pilot reviewed | Structural convergence assessment |

## AsLOV2 dark recovery

The two [parent constructs](../README.md#selected-constructs) are wild-type
AsLOV2 and its reconstructed ancestral counterpart. Each reciprocal mutant
carries the other parent's amino acid at the same position. Comparing each
mutant with its own parent tests how the sequence background influences
the effect of that substitution.

As of December 24, 2026, both mutants had been expressed and purified.
The initial UV–Vis measurements cover multiple temperatures for each mutant.
Fits to the recovery traces provide rate estimates for Arrhenius and Eyring
analyses. The current review checks agreement between repeat measurements
and how the choice of temperature range affects the fitted parameters.

## Mutant MD record

Production records available by November 4, 2026 confirm completion of all
nine mutant MD simulations (10 ns each, 90 ns total). Each system has one
production run. Independent repeats under matched conditions are still needed
to assess reproducibility.

## Interpretation and evidence

The MD simulations keep the light-state adduct intact. They can identify
contacts to investigate, but they cannot directly measure dark recovery
or establish which contacts control its rate. The
[HMR methods](hmr_analysis.md#mutant-md-and-wt157-reference) document
differences in simulation protocols. The [gREST review](grest_analysis.md)
explains why replica exchange alone cannot establish structural convergence.

Raw spectra, fitted values and mutation-specific comparisons remain outside
this repository under the [public release scope](public_release_scope.md).
