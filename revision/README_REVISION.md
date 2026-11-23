# Revision R1: IEEE Access manuscript Access-2026-49798

This folder holds the revision in reply to the reviews of 2026. No new hardware
experiments were run. Every new number comes from the archived files in `twin/`
and `twinq/`.

## Files to upload (IEEE Author Portal)

| Portal item | File |
|---|---|
| Author's Response Files | `response/Response_to_Reviewers_Access-2026-49798.docx` (PDF copy alongside) |
| Highlighted PDF | Compile `highlighted/T2n_Manuscript_MAIN_HIGHLIGHTED.tex` and `highlighted/T2n_Manuscript_SUPPLEMENTARY_HIGHLIGHTED.tex` with the **official** IEEE Access template. Added text is highlighted yellow; deleted text is red and struck through. |
| Main Manuscript (LaTeX + PDF) | `manuscript/T2n_Manuscript_MAIN.tex`, `manuscript/T2n_Manuscript_SUPPLEMENTARY.tex`, plus `media/` and `figures/`, compiled with the official template |

`preview_pdf/` holds the four PDFs compiled with the official IEEE Access class
(template ACCESS_latex_template_20260513): main 20 pages, supplement 26 pages,
plus the two highlighted versions. To rebuild them, copy the official template
files (`ieeeaccess.cls`, fonts, logos) into `manuscript/` and `highlighted/` and
run `pdflatex` three times on each `.tex` file.

Title of the revision: "Twinned Dynamical Decoupling in Active Trotterized Ising
Circuits on IBM Heron Processors: Compilation, Observable-Dependent Effects, and the
Limits of Higher-Order Sequences". The earlier claim of rotation-angle sensitivity
is withdrawn: a 0.1% offset gives nearly the same step as a 20% offset.

References: only peer-reviewed or official sources are cited (42 entries, numbered
by first citation). Two preprints without a verifiable published version were
removed; the surface-code study is cited in its Nature Communications version.
Please open each DOI once before submission (the build environment could not
reach doi.org).

The highlighted diff treats tables, algorithms, section titles and captions as
whole blocks, because the manuscript was restructured.

To rebuild the highlighted `.tex` after you edit the clean files, run:
`python3 tools/make_highlighted.py manuscript highlighted tools/latexdiff_highlight_preamble.tex`
(this needs `latexdiff`).

## New analyses (all run offline from the archive)

| Script | Reviewer items | Output |
|---|---|---|
| `analysis/a1_compiled_window_table.py` | R1.2, R1.3, R2.1, R2.2 | `outputs/compiled_window_table.*` gives the executed gates in each window (Table 1a) |
| `analysis/a2_sequence_algebra.py` | R1.1, R1.8 | `outputs/sequence_algebra.*` covers the phase rule, the palindrome and twin properties, self-inversion of designed vs compiled windows, and detuning weights |
| `analysis/a3_window_error_model_sim.py`, `a3b_eps_scan.py` | R1.7, R1.9, R3.4, R3.5 | Simulation of the archived k=40 circuits (validated against the ideal reference to 7e-14) for Table 20c and Supp. Table 32 |
| `analysis/a5_t6_rep09_rep10.py` | R3.7, R1.7 | Audit of the compiled T6 window (residual 3πε about a 60° axis), simulation of the Rep09 circuits (Supp. T34), Rep09/Rep10 hardware table |
| `analysis/a4_cross_execution_stats.py` | R1.4–1.6, R2.3, R2.4, R3.2, R3.3 | Per-run intervals (Supp. T31), cross-execution table (T20a), two-group separation (Supp. T33), energy sector decomposition (T20b), fairness table (T2b) |

Python requirements are in `requirements.txt`.

## Key new finding

The transpiler applied exact-π simplifications. These keep the ideal unitary of
every DD window, but they change how pulse-area errors add up:

* **T4 at δ = 0** is executed as RX(π)×4. Its residual is RX(4πε) per window, so it is not self-inverting.
* **T8**: the Y pulses were rewritten as X pulses plus π frame changes. Its residual is also RX(4πε), so it is not self-inverting. The previous manuscript claimed T8 kept its axis structure; that claim is withdrawn.
* **XY4** (executed as ±X pairs with frame changes) and **every fractional T4** (including δ = ±0.001) are exactly self-inverting.

This two-group split predicts the result that reproduces in all eight executions:
T4(0) and T8 raise Mz/Cij RMSE, while XY4 and fractional T4 lower Mz RMSE. A
simulation with a pulse-area error of about 0.25% reproduces the split. It does
**not** reproduce the energy. T6, whose compiled window is only partly protected, lands in between on hardware, as the model predicts, but its excess is two to three times smaller than simulated.

## Items the authors must complete before resubmission

1. ~~Add the Rep09/Rep10 (T6) files~~ Done (commit e0fd6c1). Table 20 was re-derived from them, which corrected the Rep09 Bare row and one T6 sentence; Rep09/Rep10 are now executions 7 and 8 in Table 20a.
2. **Make the repository public** and **mint a DOI** (e.g. a GitHub release archived on Zenodo). Section IX promises a DOI-backed release. Add the DOI to Section IX once you have it.
3. **Compile with the official IEEE Access template** and check the table placement.
4. **Proof-read the scientific claims.** In particular, check the withdrawn T8 statement and the new interpretation of the δ-sweep.
5. **Do not upload** the backup copies `manuscript/*_v19_original.tex` and `manuscript/*_pre_restructure.tex`; they exist only to build the highlighted diff.

## Protected-twin hardware test (Rep11 + Rep12), done

Job `dbm2mp674qds73drf6g0`, run on 2026-11-05 and billed 219 s, with pre-registered predictions. 7 of 8 passed.

* Restoring the twin structure lowered the Mz RMSE of T4(0) from 0.379 to 0.185 and of T8 from 0.358 to 0.187. XY4 is 0.163.
* Pulse trains measured pulse-area errors of −1.5%, +0.9% and −0.4% on q0–q2. The twin trains stayed flat on every qubit.
* The energy advantage of compiled T4 disappears when the twin is protected.
* The readout calibration shows correlated readout error of at most 1.1%.
* The one failed test: the Cij of protected T6 did not drop below that of compiled T6.

The results are in the manuscript as Section 5.16 (Tables 20e, 20f). The scripts are `twinq/hardware_t2n_protected_twin_v1.py`, `twinq/t2n_protected_twin_analysis_v1.py` and `revision/analysis/a6_rep11_measured_eps_sim.py`.

**Rep12** (job `dbm34e674qds73drg71g`, 219 s) reproduced every outcome of Rep11, including the one failed test. Total QPU time for the two runs is 438 s.

## Second device (Rep13, ibm_marrakesh), done

Job `dbmvuel8ft8s738vkks0` ran on chain 52–55 and was billed 85 s. Restoring the twin removed the Mz excess: T4 went from 0.297 to 0.112 and T8 from 0.291 to 0.101, against 0.101 for XY4. The energy reversal reproduced, and the twin trains were flat. The Cij excess did **not** reproduce: on this chain compiled T4 and T8 are below Bare. The results are in Section 5.17 (Table 20g).

QPU time for Rep11–Rep13: 219 + 219 + 85 = 523 s. A job submitted to ibm_kingston was cancelled before it ran and was not charged.

## Student-account experiments (Rep14, Rep15), done

Both ran on ibm_fez, about 4 minutes apart.

* **Rep14** (`dbn1ao8ou4as73b3ne5g`, 153 s): error injection, optimization level 0 and a 6-qubit chain. All 11 pre-registered tests passed. The injected error gave a monotonic dose–response, and the twin windows cancelled it. Level 0 protected T4 and T8. The 6-qubit chain reproduced the effect. Section 5.18, Table 20h.
* **Rep15** (`dbn1ckk4148s73905pv0`, 91 s): programmed detuning plus Ramsey. Three tests passed and one was inconclusive. Bare's X-sector bias follows the detuning, and XY4 is 5× less sensitive. Ramsey measured offsets of 4–20 kHz. q0's Ramsey contrast was too low for the zero-crossing test. Section 5.19, Table 20i.

Revision QPU time in total: 767 s. Overall billed record: 1,525 s (a lower bound). About 356 s remain on the student account.

## Gap-filling and replication (Rep16–Rep21), done

Six executions on two devices, 765 s billed:

| Run | Device | Design | Result |
|---|---|---|---|
| Rep16, Rep18 | ibm_marrakesh | Gap-fill: N=4 and N=6 (chain 32,33,39,53,54,55); T4/T6/T8 compiled and protected; T8 with injected error; readout | 8 of 9 tests passed in each (different narrow band failures) |
| Rep17, Rep19 | ibm_marrakesh | Detuning, Ramsey 0–16 µs | 4 of 4 tests passed in each, including the zero-crossing test |
| Rep20 | ibm_fez | Replicate of Rep14 | 9 of 11 tests passed (dose saturation; N=6 compiled T4 excess small in Mz but large in Y) |
| Rep21 | ibm_fez | Replicate of Rep15 | 3 of 4 tests passed; zero-crossing inconclusive (q0 contrast) |

Main conclusions:

* Across all 24 compiled T4/T8 cases, the compiled window raised the Z- or Y-sector error above XY4.
* The Cij reversal on ibm_marrakesh reproduced, and it is not a readout effect.
* Over all of Rep11–Rep21 there were 76 pre-registered tests: 66 passed, 8 failed and 2 were inconclusive.
* QPU time: 1,532 s for the revision runs and 2,290 s for the overall billed record.

The results are in Section 5.20 and Table 20j.


## IEEE TQE preparation: Reviewer 2 (Access-2026-57965) points

Branch `tqe-revision`. No new hardware runs; all changes come from archived files.

| R2 point | Change | Script / output |
|---|---|---|
| 1. Separate $M_z$ and $C_{ij}$; name the baseline | Abstract, recommendation (2), Conclusion: magnetization result (both devices; protection baseline XY4) stated apart from the pair-correlation excess over Bare (ibm_fez only, reversed on ibm_marrakesh) | — |
| 2. Qualify the frequency-offset attribution; explain sector cancellation | Energy section: new paragraph and Table 8 (energy RMSE vs sector sum, Rep05/06/09/10); detuning conclusion, Discussion and Conclusion now say "supported explanation, not a measured cause" for the earlier runs | `a16_energy_cancellation.py` → `outputs/energy_cancellation.csv`, `outputs/table_energy_cancellation.tex` |
| 3. Fixed archive, dated predictions, regenerable items | Data and Code Availability rewritten (Zenodo version DOI 10.5281/zenodo.24454819), Table 11 maps every main table/figure to its offline script; Methods defines pre-registration and lists the three amendments; Supplementary Table S43 is the dated record | `a14_figures2to5_table4.py` (Table 4: 21/21 entries match; Figs 2–5 now regenerated as PDF), `a15_preregistration_record.py` → `outputs/preregistration_record.csv`, `outputs/table_preregistration_record.tex` |

Disclosed in S43 and Methods: after Rep15, the Ramsey grid was shortened for Rep17/19/21 and the P4 echo delays moved from 16/32 µs to 8/16 µs (committed 18:23 UTC, before those jobs; pass condition unchanged). The previous manuscript did not state this.

Zenodo archive of release `v1.0-tqe`: [![DOI](https://zenodo.org/badge/1446481412.svg)](https://doi.org/10.5281/zenodo.24454818) Version DOI 10.5281/zenodo.24454819 (release `v1.0-tqe`, cited as the fixed archive); concept DOI 10.5281/zenodo.24454818 (all versions).
