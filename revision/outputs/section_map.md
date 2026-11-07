# Old → new numbering map (restructured manuscript)

Numbers as compiled with the official IEEE Access class (read from the `.aux` files). Main-text sections use IEEE Roman numbering (e.g. V-C = Section V, subsection C); main-text tables, figures and equations are Arabic. Supplementary sections, tables and figures carry the prefix S. "Old" numbers are those of `T2n_Manuscript_MAIN_pre_restructure.tex` / `T2n_Manuscript_SUPPLEMENTARY_pre_restructure.tex`, as cited in `revision/tools/responses.py`.

New additions without an old counterpart: Table 3 (experimental program), Algorithm 1 (compiled-window audit and protection), Fig. 1 (study design), Eq. (8) (window residual $R_X(4\pi\epsilon)$), Section III-D (error models and predictions P-A, P-B, P-C), Table 7 (condensed Rep14).

## Sections

| Old | Old title | New location |
|---|---|---|
| 1 | Introduction | Section I (Introduction) |
| 2 | Related Work and Research Gap | Section II |
| 3 | Model and Theoretical Formulation | Section III (Theory) |
| 3.1 | Transverse-field Ising workload | Section III-A |
| 3.2 | Fixed first-order Lie–Trotter evolution | Section III-A |
| 3.3 | Twinned dynamical decoupling (phases, Table 1, derivation Eqs. 5a/5b, detuning weights) | Section III-B |
| 3.4 | Fractional rotation-angle perturbation | Section III-B (paragraph "Fractional rotation-angle perturbation") |
| 3.5 | Observables and error metrics | Section IV-E |
| 4 | Experimental Methodology | Section IV (Methods) |
| 4.1 | Hardware, software and execution settings | Section IV-A |
| 4.2 | Window construction and schedule verification | Section IV-B |
| 4.3 | Experimental conditions | Section IV-C (Study A); full original text in Supplementary Section S20 |
| 4.4 | Classical validation stack | Section IV-G; full original text in Supplementary Section S20 |
| 4.5 | Replication, resource accounting and statistics (incl. terminology, bootstrap assumptions, sample size) | Section IV-F; full original text in Supplementary Section S20 |
| 4.6 | Executed sequences after compilation (Tables 1a, 1b) | Section III-C (audit procedure: Section IV-D, Algorithm 1); transpiler-audit details in Supplementary Section S9 |
| 4.7 | Fairness of the sequence comparison (Table 1c) | Section VI-B; Table 1c in Supplementary Section S10 |
| 5 | Results | Section V |
| 5.1 | Classical validation (Trotter convergence, zero-noise test) | Supplementary Section S1; key numbers in Section IV-G and Section III-C |
| 5.2 | RQ1: nominal comparison | Section V-A |
| 5.3 | Time-resolved behaviour, bias and signal retention | Section V-A (Fig. 4); bias/retention table in Supplementary Section S2 |
| 5.4 | RQ2: response to fractional rotation-angle offsets | Section V-B (paragraph "Response to the angle offset"); tables in Supplementary Section S3 |
| 5.5 | Earlier run in the discrete basis | Supplementary Section S4 |
| 5.6 | Comparison with the synthetic-noise simulation (Fig. 6) | Supplementary Section S1 |
| 5.7 | RQ3: provider-reported QPU usage | Section V-F; provenance table in Supplementary Section S19 |
| 5.8 | Run 4 | Supplementary Section S5; summary in Section V-B |
| 5.9 | Term-resolved 12-circuit diagnostic | Supplementary Section S6; summary in Section V-D |
| 5.10 | Cross-condition common-mode analysis | Supplementary Section S7; summary in Section V-B |
| 5.11 | Later interleaved mechanism diagnostics (Rep05/Rep06 confound analysis, Table 19) | Supplementary Section S8; summary in Section VI-A |
| 5.12 | RQ4: T6 | Section V-E |
| 5.13 | Cross-execution reproducibility (Table 20a) | Section V-B; per-execution table in Supplementary Section S11 |
| 5.14 | Pauli-term decomposition (Eq. 14, Table 20b) | Section V-D; full table and text in Supplementary Section S12 |
| 5.15 | Simulation of the executed circuits (Table 20c) | Section V-C (paragraph "Simulation of the executed circuits"); full text and tables in Supplementary Section S13; T6 part in Section V-E |
| 5.16 | Protected-twin test (Rep11, Rep12) | Section V-C; full tables in Supplementary Section S14 |
| 5.17 | Protected-twin test on ibm_marrakesh (Rep13) | Section V-C; full table in Supplementary Section S14 |
| 5.18 | Error injection, optimization level 0, six-qubit chain (Rep14) | Section V-C (Table 7); full table in Supplementary Section S15 |
| 5.19 | Detuning test (Rep15) | Section V-D (paragraph "Detuning test (P-C)"); full table in Supplementary Section S16 |
| 5.20 | Replication and gap-filling (Rep16–Rep21) | Section V-C (paragraphs "Replication and gap-filling" and "The compiled-window signature"); full text and table in Supplementary Section S17 |
| 6 | Discussion | Section VI |
| 6.1 | What reproduces and what does not | Section VI-A; phase-hypothesis paragraph in Supplementary Section S18 |
| 6.2 | XY4 has no stable energy effect | Section VI-A |
| 6.3 | Interpreting the angle sweep (incl. withdrawn T8 statement) | Sections V-B and VI-A (withdrawn T8 statement in VI-A); full original text in Supplementary Section S18 |
| 6.4 | Practical implications and recommendations | Section VI-D |
| 6.5 | Relation to prior work | Section VI-C |
| 6.6 | Axis diversity, pulse count and hardware infidelity | Section VI-C (and Section V-E); full original text in Supplementary Section S18 |
| 6.7 | Evidence levels (Table 20d) and alternative explanations | Section VI-A (condensed Table 9); full table and text in Supplementary Section S18 |
| 7 | Limitations | Section VII; full original text in Supplementary Section S18 |
| 8 | Conclusions | Section VIII (Conclusion) |
| 9 | Data and Code Availability | Section IX; full file inventory in Supplementary Section S19 |

## Tables

| Old | Content | New location |
|---|---|---|
| 1 | Designed pulse phases | Table 1 |
| 1a | Designed vs executed window operations | Table 2 |
| 1b | Transpiler-only audit across targets | Supplementary Table S27 |
| 1c | Window composition and exposure (fairness) | Supplementary Table S28 (key facts in Section VI-B) |
| 2 | Trotter convergence | Supplementary Table S1 |
| 3 | RQ1 RMSE, mean ± SD | Table 4 (merged with old Table 5) |
| 4 | RQ1 MAE | Supplementary Table S3 |
| 5 | RQ1 relative change vs Bare with [95% t] | Table 4 (merged with old Table 3) |
| 6 | RQ1 per-run RMSE | Supplementary Table S4 |
| 7 | RQ1 RMSE [95% shot] | Supplementary Table S5 |
| 8 | RQ1 pairwise RMSE difference vs Bare | Supplementary Table S6 |
| 9 | RQ1 pairwise MAE difference vs Bare | Supplementary Table S7 |
| 10 | Bias and signal retention | Supplementary Table S8 |
| 11 | RQ2 RMSE vs δ | Supplementary Table S10 (plotted in Fig. 5) |
| 12 | RQ2 MAE vs δ | Supplementary Table S11 |
| 13 | RQ2 pairwise difference vs Bare | Supplementary Table S12 |
| 14 | Discrete-basis RMSE | Supplementary Table S14 |
| 15 | Discrete-basis MAE | Supplementary Table S15 |
| 16 | Discrete-basis pairwise differences | Supplementary Table S16 |
| 17 | Transpiled depth at k = 40, discrete vs fractional basis | Supplementary Table S17 |
| 18 | Job provenance and QPU charges | Supplementary Table S42 (billed per execution also in Table 3) |
| 19 | Rep05 qubit-resolved residual (confound analysis) | Supplementary Table S26 |
| 20 | RQ4 T6 (Rep09/Rep10) | Table 8 |
| 20a | Cross-execution RMSE change, eight executions | Table 5 (condensed ranges); full: Supplementary Table S29 |
| 20b | Energy sector decomposition | Supplementary Table S31 (key numbers in Section V-D) |
| 20c | Executed-circuit simulation, ε scan | Supplementary Table S32 (key numbers in Section V-C) |
| 20d | Evidence levels | Table 9 (condensed); full: Supplementary Table S41 |
| 20e | Protected-twin RMSE, Rep11/Rep12 | Table 6 (condensed with old 20g); full: Supplementary Table S35 |
| 20f | Pulse-train pulse-area errors | Supplementary Table S36 (key numbers in Section V-C) |
| 20g | Rep13 ibm_marrakesh | Table 6 (marrakesh columns); full: Supplementary Table S37 |
| 20h | Rep14 injection / opt. level 0 / N=6 | Table 7 ($M_z$ columns); full: Supplementary Table S38 |
| 20i | Rep15 detuning | Supplementary Table S39 (key numbers in Section V-D, Fig. 7(c)) |
| 20j | Rep16–Rep21 pre-registered outcomes | Supplementary Table S40 |
| S21 (old supp. Table 21) | Replicate-level RQ2 | Supplementary Table S13 |
| S22 | Layer 2 synthetic-noise simulation | Supplementary Table S2 |
| S23 | Term-resolved diagnostic sectors | Supplementary Table S23 |
| S24 | Run 4 RMSE and change | Supplementary Table S18 |
| S25 | Run 4 MAE | Supplementary Table S19 |
| S26 | Mean signed energy error, runs 1–4 | Supplementary Table S20 |
| S27 | Run 4 RMSE [95% shot] | Supplementary Table S21 |
| S28 | Run 4 pairwise difference | Supplementary Table S22 |
| S29 | Common-mode shares | Supplementary Table S24 |
| S30 | Amplitude loss 1−ρ | Supplementary Table S25 |
| S31 | Per-run intervals, runs 1–4 | Supplementary Table S9 |
| S32 | Executed-circuit simulation scenarios | Supplementary Table S33 |
| S33 | Two-group separation per execution | Supplementary Table S30 |
| S34 | T6 in executed-circuit simulation | Supplementary Table S34 |

## Figures

| Old | Content | New location |
|---|---|---|
| Fig. 1 | Workflow (old figure1_workflow.png) | Replaced by new study-design Fig. 1 (figure1_study_design.pdf) |
| Fig. 2 | RQ1 RMSE | Fig. 2 |
| Fig. 3 | Within-run change | Fig. 3 |
| Fig. 4 | Time-resolved | Fig. 4 |
| Fig. 5 | RQ2 sweep | Fig. 5 |
| Fig. 6 | Classical validation / Layer 2 | Supplementary Fig. S1 |
| Fig. 7 | Protected-twin test | Fig. 6 |
| Fig. 8 | Mechanism tests | Fig. 7 |

## Equations

| Old | New |
|---|---|
| (1) | (1) |
| (2) | inline, unnumbered (Section III-A) |
| (3) | (2) |
| (4) | (3) |
| (5) | (4) |
| (5a) | (5) |
| (5b) | (6) |
| (6) | (7) |
| (7) | (10) |
| (8) | (11) |
| (9) | (12) |
| (10) | (13) |
| (11) | (14) |
| (12) | (15) |
| (13) | (9) |
| (14) | (16) |

## Appendices of the old supplement

| Old | New |
|---|---|
| Appendix A (Replicate-level RQ2) | Supplementary Section S3 |
| Appendix B (Layer 2 synthetic-noise) | Supplementary Section S1 |
| Appendix C (Reproducibility record) | Supplementary Section S19 |
| Appendix D (Term-resolved diagnostic) | Supplementary Section S6 |
| Appendix E (Run 4) | Supplementary Section S5 |
| Appendix F (Per-run intervals) | Supplementary Section S2 |
| Appendix G (Executed-circuit simulation) | Supplementary Section S13 |
| Appendix H (Two-group separation) | Supplementary Section S11 |
| Appendix I (T6 simulation) | Supplementary Section S13 |

## Multi-section references used in responses.py

Ranges such as "Sections 5.16–5.20" now point to Section V-C (protected twin, injection, gap-filling) and Section V-D (detuning, Rep15/17/19/21); "Sections 5.8, 5.9 and 5.13" to Supplementary Sections S5, S6 and main Section V-B; "Tables 20e–20i" to Tables 6 and 7 (main) and Supplementary Tables S35–S39.
