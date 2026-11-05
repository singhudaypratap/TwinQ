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

`preview_pdf/` holds PDFs compiled with `tools/ieeeaccess_PREVIEW_SHIM.cls`. That is
a small stand-in class built on IEEEtran and is **not** the IEEE class. These PDFs
are only for checking content. Fonts, the header and table numbering style (Roman
vs Arabic) will differ from the official template. To build the files you submit:

1. Copy the official IEEE Access template files (`ieeeaccess.cls`, fonts, logos)
   into `manuscript/` and `highlighted/`.
2. Run `pdflatex` three times on each `.tex` file.

To rebuild the highlighted `.tex` after you edit the clean files, run:
`python3 tools/make_highlighted.py manuscript highlighted tools/latexdiff_highlight_preamble.tex`
(this needs `latexdiff`).

## New analyses (all run offline from the archive)

| Script | Reviewer items | Output |
|---|---|---|
| `analysis/a1_compiled_window_table.py` | R1.2, R1.3, R2.1, R2.2 | `outputs/compiled_window_table.*` gives the executed gates in each window (Table 2a) |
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
2. **Make the repository public** and **mint a DOI** (e.g. a GitHub release archived on Zenodo). Section 9 promises a DOI-backed release. Add the DOI to Section 9 once you have it.
3. **Compile with the official IEEE Access template** and check the table placement.
4. **Proof-read the scientific claims.** In particular, check the withdrawn T8 statement and the new interpretation of the δ-sweep.

## Recommended (optional) hardware experiment

The manuscript as revised does **not** depend on new data, because every claim is
labelled as measured, supported or hypothesis (Table 20d). The resubmission is
final, though, so one confirmatory run would greatly strengthen it:

**Protected-twin test.** Re-run Bare, XY4, T4(δ=0), T8 and T4(±0.001) in one
interleaved batch with 18 observables (same protocol as Rep05/Rep06). Add two
extra conditions in which the twin signs of T4(0) and T8 are kept, for example by
preventing the RX(−π)→RX(π) and Y→X+RZ rewrites with a lower optimization level or
explicit pulse phases. Check in the QPY that they survive.
*Prediction:* the protected T4(0) and T8 join the self-inverting group and their Z-type excess disappears.
*Cost:* about 100 circuits, comparable to Rep05 (~3 min QPU).

Optional additions:

* A full 2⁴ readout assignment-matrix calibration in the same job (answers R3.5 on correlated readout).
* Interleaved Ramsey/echo circuits on qubits 0–3 (tests the phase hypothesis for the energy).
