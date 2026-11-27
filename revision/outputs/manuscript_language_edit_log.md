# Change log: MAIN_edited.tex and SUPP_edited.tex

## Build and checks
- Built in `build/` (supplement first, then main, three pdflatex passes each). 0 errors, 0 undefined references, 0 undefined citations. Main: 22 pages. Supplement: 27 pages.
- Overfull boxes are the same as in the unedited build: the 505pt `\output` warnings come from the ieeeaccess header, and the 9.27pt title-block box was already there. No new overfull hbox.
- Leftover grep (previous version, withdrawn, reviewer, earlier version, em dash): none in either file. "revision" now appears only in the archived repository paths (`revision/`, `revision/analysis`, `revision/requirements.txt`, `revision/outputs`). Those are the real folder names in the Zenodo release, so they stay. The script name `a15_preregistration_record.py` is also an archived filename and stays.
- Number check: `scratchpad/tools/numcheck.py MAIN_in.tex MAIN_edited.tex` counts every number token before the bibliography. Exit 0. The deliberate removals are:
  - "+28% and +64% in two mechanism runs" (abstract, cut for the word limit; the 28 still appears elsewhere, but 64 no longer appears anywhere);
  - "1.5%" in the abstract (it is still in the Conclusion);
  - "September 2026" as the literature-search date, now "last updated in November 2026", which is the date of the positioning search;
  - two `T\textsubscript{8}` tokens in the deleted "previous version ... withdrawn" sentence.

## Abstract and keywords
- Rewritten as one self-contained paragraph of 249 words (math tokens counted as words; "45.0 ± 4.7%" counts as three). It has no citations and no abbreviations other than XY4, T4, T8 and the device names. "DD", "RMSE" and "Bare" are spelled out or replaced.
- The device and observable qualifications are kept. Magnetization holds on both devices. The pair-correlation excess is ibm_fez only. The energy result depends on the execution. The frequency-offset account is "supported, not measured" for the primary runs.
- "Pre-registered" is replaced by "tests specified before each job".
- Keywords cut from 10 to 5: dynamical decoupling, quantum circuit compilation, coherent errors, superconducting qubits, quantum simulation.

## I. Introduction
- The structure is now: context (paragraphs 1–2), twinned DD (paragraph 3), problem and why the study is needed (new paragraph 4), prior compilation results and what is new (new paragraph 5), research questions, a contributions list, an evidence note and the outline.
- Paragraph 3 is rewritten following refs_report §2 (b16). It now says "single-qubit", "ibm_torino and IQM Garnet", "population plateaus ... than CPMG, UDD, KDD and XY4", and "fitted coherence times than CPMG, XY4 and UR10". UDD now cites b46.
- New "why needed" paragraph. It cites b4 (DD gave no significant noise reduction for Trotterized TFIM on ibm_fez and ibm_marrakesh) and b53 (IBM pulse-migration guide; deprecation with removal in early 2025). It explains that the OpenPulse route recommended by b8 is therefore closed. It also covers the fractional-gate limits from b18, now worded as "Pauli twirling, probabilistic error cancellation or zero-noise extrapolation based on probabilistic error amplification" per the b18 finding.
- New novelty paragraph. It acknowledges b8 (Appendix B) and b45, then states (a)–(d) as specified. The near-zero δ = ±0.001 control is kept separate from the interventions whose pass conditions were fixed in advance, because it was run in Study A before the audit.
- The paragraph on the "decisive" compiled-sequence point is merged into the new paragraph and cites b8 and b45.
- Contributions are shortened and worded as a list. "Pre-registered" becomes "pre-specified".
- Paragraph 2 now cites b47 and b48 for "DD as part of the algorithm-plus-hardware system".

## II. Related Work and Research Gap
- A: adds Uhrig (b46) and Rahman et al. (b49). A new paragraph on DD in application circuits covers b20 (the corrected claim: "helped only some algorithm classes"), b47, b48 and b50 (observable dependence and detuning cancellation).
- B: states that the T2n hardware tests are single-qubit and idle and used the same fractional-RX/virtual-RZ route. It notes neutrally that their transpiler settings are not reported.
- C: adds Ezzell App. B (b8), Vezvaee 2025 (b45) and Seif (b41). It also adds two facts that matter on Heron: no twirling on the fractional path (b18) and no pulse-level control (b53).
- D: the b31 claim is fixed ("127-qubit IBM Eagle processor ... Pauli twirling and zero-noise extrapolation"; DD removed). The b3 sentence now names twirling and DD, which b3 does use. The b4 DD result is added.
- E (Research gap): now says plainly that compilation effects on DD are known (b8, b45). The gap is narrowed to T2n beyond a single idle qubit, multi-observable scoring, the specific rewrite with its observable-level consequences, and causal tests with pass conditions fixed in advance. The search date is updated (see numbers).

## III. Theory
- III-C: the b35-only citation is replaced by "the preset pass manager of Qiskit 2.5.0 at optimization level 1 [b35, b52] ... (as read from the archived transpiled circuits)". The precedent sentence now follows the refs_report wording (b8, b45, b41).
- "CPMG-like train ... [b22]" becomes "Carr–Purcell-like train of four identical-phase pulses [b22, b23]" (refs_report, minor wording).
- III-D: "tested with pre-registered hardware experiments" becomes "tested in hardware experiments with pass conditions fixed before each job".

## IV. Methods
- IV-C: the b38 sentence is rewritten. Predictions and pass conditions were committed to the repository before each job. This "follows the logic of preregistration [b38], but the record is a dated commit history, not an entry in a public registry". "Pre-registered band" becomes "pre-specified band".
- IV-F: title changed to "Statistics, uncertainty notation and pre-specified tests" (the label is unchanged). The definition now says the repository was private at the time and is archived publicly on Zenodo, with the dated record in Table S43.
- Fig. 1 caption: "pre-registered predictions" becomes "pre-specified predictions".
- One term is used throughout: "pre-specified test(s)".

## V. Results
- Every "pre-registered" becomes "pre-specified", including the Table 6 and Fig. 6 captions.
- V-D: the claim on b43/b44 is fixed. They now support relaxation-time fluctuations, b51 supports frequency fluctuations and b50 supports DD cancelling detuning (frame) errors. "This energy result was not pre-registered" becomes "This energy comparison was not among the pre-specified tests". "The hardware test confirmed this" becomes "supported this".
- V-E: the "(The previous version stated ... incorrect and is corrected here ...)" sentence is replaced by a plain statement: T6 has lower Y, Z and NN-ZZ errors than T4(δ=0) and T8 in both replicates (checked against Table 9). The Table 9 caption no longer says "corrected in this revision"; it now cites the archived analysis output (script a5).
- V-F: "original work" and "revision experiments" become "Study A, the discrete-basis run and the term-resolved diagnostic" and "Studies B and C (Rep11–Rep21)". The numbers are unchanged.

## VI. Discussion
- VI-A: the "previous version argued ... incorrect ... is withdrawn" passage now plainly states the designed-versus-executed T8 point. A double colon is fixed, "now established" becomes "established", and "had already shown" becomes "also showed".
- VI-C: adds one paragraph that places the compiler effect relative to b8 and b45. It notes, as an open point rather than a criticism, that the b16 IBM runs used the same route without reported transpiler settings. The b20 claim is fixed. b21 now reads "on a Rigetti device".

## VII–VIII. Limitations, Conclusion
- "The full list of limitations of the previous version is retained in S18" becomes "An extended list of limitations is given in S18". "Pre-registered" becomes "pre-specified".
- Conclusion: "A pre-registered hardware test" becomes "A hardware test with pass conditions fixed in advance". "What the earlier version called the rotation-angle sensitivity" becomes "The apparent rotation-angle sensitivity".

## Data and Code Availability
- "A fixed archive of this version" becomes "A fixed archive of the data and code". The DOIs, release tag, repository URL and folder names are unchanged. The `---` cell in Table 11 becomes "n/a".

## References
- **Metadata fixed:** b20 now includes pages 1–10.
- **Claims fixed or re-cited:** b16, b18, b20, b21 (wording), b31, b35 (now with b52), b43/b44 (now with b51 and b50), b38 (wording around "preregistration"), b22 (now b22, b23).
- **Added:** b45 Vezvaee 2025 (Intro, II-C, III-C, VI-C); b46 Uhrig (Intro, II-A); b47 ADAPT (Intro, II-A); b48 Mundada (Intro, II-A); b49 Rahman (II-A); b50 Shirizly (II-A, V-D); b51 Burnett (V-D); b52 Qiskit paper (III-C); b53 IBM, "Migrate from Qiskit Pulse to fractional gates". I confirmed the b53 title on the live page today (H1 and HTML title). The page says pulse-level control "has been deprecated and will be removed in early 2025", and the manuscript wording follows that.
- **Removed:** none. All 51 entries are cited.
- **Reordered:** the `\bibitem` list now follows the order of first citation (keys unchanged): b1–b14, b47, b48, b46, b16, b45, b53, b18, b22, b23, b40, b24, b25, b26, b27, b49, b42, b20, b50, b28, b41, b29, b30, b31, b32, b35, b52, b38, b34, b36, b37, b33, b39, b43, b44, b51, b19, b21.
- **Supplement bracketed citations** were renumbered to the new main-text list: [34], [35] become [43], [44]; [32] becomes [41] (the sentence was rewritten and now points to Table S43 instead); [16] becomes [21]; [36] becomes [45]; [33] becomes [42]; [40] becomes [50]; [41] becomes [31]; [42] becomes [51]; [12] stays. The "[15]" in "About this supplement" is only a format example and was left alone.

## Supplement (light pass)
- Revision framing is removed from S18 (introduction, the phase-hypothesis paragraph, the T8 "withdrawn" sentence, "explanations considered in the previous version") and from S19 (the "for this revision (the previous version ...)" note; the table rows "Original work"/"Revision experiments" become "Study A and diagnostics"/"Studies B and C"; "revision analyses" becomes "analysis scripts"; "original work" becomes "hardware and simulation work").
- S19 data inventory: "will be made public ... before publication" is replaced by the Zenodo DOI and release tag that the main text already states.
- S20 is retitled "Additional methods details", and its intro sentence is neutral. The main text cites S20 only for the bootstrap details, so its wording still fits.
- The S18 pointer "condensed in Table 9" now reads Table 10, which is the evidence table's actual number (this was already wrong in the input).
- "Pre-registered" becomes "pre-specified" throughout. The Table S43 caption and its paragraph heading now read "record of the pre-specified tests". "---" cells in Table S43 become "none".
- The b20 and b21 claim fixes are applied to the S18 axis-diversity paragraph.

## Numbers that may be wrong (not changed)
1. Abstract of MAIN_in, "+28% and +64%" for T4 versus Bare energy in Rep11/Rep12. From Table 6, 0.199/0.156 = +27.6% and 0.197/0.121 = +62.8%, so 64 is right only if the unrounded values support it. This number is no longer in the abstract. It is worth checking if it is reused.
2. Conclusion: cancellation "changed its energy RMSE relative to the sector errors by a factor of about 1.7 between execution groups". V-D gives 3.4/1.9 ≈ 1.8 from the rounded group means. This may be a rounding issue; please confirm against a16 output.
3. Supplement S18 extended limitations opens with "four qubits on one connected chain of one Heron backend", which conflicts with the two-device mechanism tests described right after. This was not changed (light pass).

## Left unresolved
- The exact Qiskit pass that does the exact-π simplification is not named (refs_report §2, b35). Please add the pass name and its Qiskit 2.5 API page from the archived pass-manager log or transpiled circuits.
- The IEEE Access class, `\doi`, `\history` and biography macros are left as instructed for the later TQE template conversion.
- The optional Hashim et al. 2021 randomized-compiling reference is not added, because it has not been verified.
