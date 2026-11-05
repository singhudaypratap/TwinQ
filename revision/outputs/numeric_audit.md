# Independent numeric audit of the revised manuscript (task D)

Script: `revision/analysis/a8_numeric_audit.py` (stdout saved to `revision/outputs/a8_numeric_audit_stdout.txt`).

Recomputation sources (lowest level available, no reuse of earlier summary CSVs):

* **Runs 1–4:** per-point `*_hw − *_ref` from the result CSVs.
* **Rep05/Rep06:** raw `evs` from the recovered job JSON, mapped to conditions through the recorded interleave order and compared with the target ideal reference.
* **Rep09/Rep10:** raw `*_hw` and `*_target_ideal` columns of the result CSVs.
* **Rep11/Rep12:** raw main, eps and readout CSVs.
* **QPU seconds:** job audit files.

The audit was run against `T2n_Manuscript_MAIN.tex` as of this check. Another worker was adding Table 2c (transpiler audit) at the same time, so the numbers in Table 2c were not audited.

## Verified (no action needed)

The following were all reproduced exactly or to the stated rounding:

* Tables 3, 4/5 (means ± SD and relative changes), 6 and 11; Run 4 values (Section 5.8, Table 24); energy biases (Table 26).
* Table 20a: every cell and every lower/higher count.
* Statement (1) ranges: +28.1 to +58.2 % for Mz, +18.2 to +37.6 % for Cij. Statement (2): 40/40. Statement (3): group separation for Mz and Cij in 8/8 executions.
* Energy step in 7/8 executions; group-B energy below group A in 6/8 (all except Run 4 and Rep06).
* Bare energy range 0.153–0.613.
* Table 20, including the corrected Rep09 Bare row (0.1290 / 0.1964 / 0.2284 / 0.2896 / 0.6133).
* Table 20b and every Section 5.14 number: sector RMS, cross shares (−5.47 / −3.90), X-, Z- and ZZ-sector biases, and the Rep09/10 values (0.28/0.22, 0.19/0.16, 0.36/0.32, 0.52/0.43, cross −0.59 to −1.98).
* Table 20c, from `eps_scan.csv`.
* Table 20e (all 50 cells) and the Rep12 band [0.133, 0.210].
* Table 20f: per-qubit rad/pulse and ε for both replicates; twin trains |slope| < 3×10⁻⁴.
* Readout fidelities 0.980 / 0.980 / 0.997 / 0.958 and 0.981 / 0.979 / 0.996 / 0.959; max |A − product of marginals| 0.0110 / 0.0086.
* QPU time 219 + 219 = 438 s; Rep12 created 07:37:28 (29 min after Rep11); different seeds (20261116 / 20261117).
* Rep05 RX errors (mean 7.46×10⁻⁴; exposure 0.12 / 0.18 / 0.24); T1 52.6 / 228.7 / 283.8 / 245.6 µs.
* Section 3.3 algebra values; measured-ε simulation numbers (0.28 / 0.28 against 0.22 / 0.20).

---

## A. Errors (change before submission)

### A1. Supplementary Tables 33 and 34 are swapped relative to the main-text citations

* **Where:** `T2n_Manuscript_SUPPLEMENTARY.tex`. `\label{tab:34}` (the T6 simulation table) sits before `\label{tab:33}` (the two-group separation table). Floats are numbered in order of appearance, so the T6 simulation prints as Table 33 and the two-group table as Table 34. Confirmed in the preview PDF: the tables print as XXXI, XXXII, XXXIII (T6 simulation) and XXXIV (two-group).
* **Main text cites:** "(Supplementary Table 33)" for the two-group separation (Section 5.13) and "(Supplementary Table 34)" for T6 (Section 5.15).
* **Fix (recommended):** move the whole block that starts "The T6 comparison uses the archived Rep09 circuits" and ends with the `tab:34` `\end{table*}` so it follows the two-group table, i.e. place it after the Two-group separation section.
* **Alternative fix:** keep the order and swap the two numbers in the main text and in `revision/tools/responses.py`. Response R1.4 currently says "Supplementary Tables 31 and 33" for the two-group table.

### A2. Abstract: the energy range for later executions omits Rep11/Rep12

* **Text:** "Energy effects were execution-dependent (T4: $-$45.0 $\pm$ 4.7\% in three primary runs, $-$63\% to +2\% later)"
* **Recomputed:** the later executions of compiled T4(δ=0) against Bare are −29.7 (Run 4), −25.1 (Rep05), +1.6 (Rep06), −54.6 (Rep09), −63.0 (Rep10), +27.5 (Rep11) and +63.6 % (Rep12). The full range is −63 % to +64 %.
* **Replacement:** "Energy effects were execution-dependent (T4: $-$45.0 $\pm$ 4.7\% in three primary runs, $-$63\% to +64\% later)"

### A3. Section 5.12: T6 energy difference from Bare is misstated

* **Text:** "is within 0.02--0.09 of Bare (0.613, 0.542)"
* **Recomputed:** 0.613 − 0.601 = 0.012 and 0.542 − 0.525 = 0.016.
* **Replacement:** "is within 0.012--0.017 of Bare (0.613, 0.542)"
* This sentence was carried over from v19, so the error is in the submitted version too.

### A4. Section 5.12: range of the other DD X-sector RMSEs

* **Text:** "(0.113 and 0.096, against 0.047--0.091)"
* **Recomputed:** across Rep09/Rep10, X RMSE is 0.070 / 0.054 for T4, 0.047 / 0.040 for T8 and 0.091 / 0.080 for XY4, so the range is 0.040–0.091.
* **Replacement:** "(0.113 and 0.096, against 0.040--0.091)"

### A5. Section 6.4, recommendation (4): stale factor

* **Text:** "The Bare baseline varied by a factor of three between executions"
* **Recomputed:** 0.153 to 0.613 is a factor of 4.0. Section 5.13 already says "a factor of four".
* **Replacement:** "The Bare baseline varied by a factor of four between executions"

---

## B. Minor / rounding

### B1. Section 5.15 (v): hardware T6 ratio

* **Text:** "whereas the hardware ratio is 19\% (Rep09) and 11\% (Rep10)"
* **Recomputed:** (0.2070 − 0.1695) / (0.3613 − 0.1695) = 0.196, and (0.2046 − 0.1861) / (0.3649 − 0.1861) = 0.103.
* **Replacement:** "whereas the hardware ratio is 20\% (Rep09) and 10\% (Rep10)"

### B2. Section 5.4: lower end of the nonzero-δ energy RMSE

* **Text:** "against 0.29--0.54 at every nonzero $\delta$"
* **Recomputed:** the minimum is 0.295 (Rep05, δ = +0.2), which rounds to 0.30.
* **Replacement:** "against 0.30--0.54 at every nonzero $\delta$"
* Optional: 0.29 is also defensible as truncation.

### B3. Section 5.14 (d): excess of the Y-sector error over XY4

* **Text:** "an absolute excess of 0.11 to 0.14 over XY4"
* **Recomputed:** T4 0.136 / 0.106; T8 0.145 / 0.108 (Rep05 / Rep06).
* **Replacement:** "an absolute excess of 0.11 to 0.15 over XY4"

### B4. Table 20d, row "Step between δ = 0 and δ = ±0.001 in Z-type errors"

* **Text:** "Measured, 4/4 executions"
* **Recomputed:** Rep11 and Rep12 also contain T4(+0.001) and compiled T4(0). Mz is 0.166 against 0.379 and 0.180 against 0.356, so the step also holds there.
* **Replacement:** "Measured, 6/6 executions"

### B5. Table 20d, row "T4/T8 lower energy RMSE than Bare"

* **Text:** "Measured in 7/8 and 6/8 executions; size not stable"
* **Recomputed:** including Rep11/Rep12, where compiled T4 is +27.5 / +63.6 % and T8 +114 / +162 %, the counts are 7/10 and 6/10.
* **Replacement:** "Measured in 7/10 and 6/10 executions (7/8 and 6/8 in the eight-condition batch); size not stable"

---

## C. Stale wording

### C1. Section 5.16 heading names only Rep11

* **Text:** `\subsection{Protected-twin hardware test of the compilation hypothesis (Rep11)}`
* **Replacement:** `\subsection{Protected-twin hardware test of the compilation hypothesis (Rep11, Rep12)}`

### C2. Section 5.14: unclear pointer to a data file

* **Text:** "(Supplementary output \texttt{energy\_sector\_decomposition.csv})"
* **Issue:** this refers to a repository file, not a supplementary table.
* **Replacement:** "(repository file \texttt{revision/outputs/energy\_sector\_decomposition.csv})"

### C3. Table-numbering order

Tables 2a and 2b, and the new 2c (Sections 4.6–4.7), appear in the document before Table 2 (Section 5.1, Trotter convergence). A reader would see "Table 2a" before "Table 2".

* **Suggested fix:** rename them 1a, 1b and 1c, since they follow Table 1 in Section 3.3. Change the labels, the `\renewcommand{\thetable}{..}` lines, and every in-text "Table 2a/2b/2c", including the responses.

### C4. Checked and acceptable

* "single execution": the remaining uses refer correctly to Run 4, the Section 5.9 diagnostic, Rep05/Rep06 (each a single execution) and the discrete-basis run.
* "decisive test": now "two executions of the decisive test in one session". Correct.
* "not in the archive" (Section 9): the remaining list (Section 5.9 circuits and calibration, Runs 1–4 calibrations, pilot record, job-info exports) is consistent with the repository contents.
* No leftover uses were found of "six executions", "all six executions", "30 cases", "supported, not proven", "files not in the archive" or "could not be re-derived". The two remaining "all six" are "all six pairs" and "all six pairwise ZZ", which are correct.

### C5. Cross-references

* Every `Section x.y` cited (3.3–6.7) exists.
* Every main-text `Table` cited exists, including 2c, 20a–20f and Supplementary 21–34 (but see A1).
* Every new table (2a, 2b, 2c, 20a–20f; Supplementary 31–34) is cited in the text.
