# Literature support for general claims (task L)

Scope: `revision/manuscript/T2n_Manuscript_MAIN.tex`, Sections 1, 2, 3.3, 3.4, 4.1, 4.5, 4.6, 4.7, 5.13–5.17 and 6.x.

Every claim here is a general physics or engineering statement, not one of our measured results. Each one was either uncited, or its citation did not support it.

Each "quoted text" below occurs exactly once in the file, so it can be replaced as a drop-in edit. Line breaks are as they appear in the file.

Claims that were already adequately cited were left alone:
- virtual Z: b28
- CPMG, Meiboom–Gill: b22, b23
- XY4, XY8: b24, b25
- toggling frame: b27
- randomized compiling: b29
- DD against crosstalk: b30
- syncopated DD (ZZ not refocused by simultaneous pulses): b12
- Trotter error: b32
- correlated readout: b33
- bootstrap: b34
- fractional gates: b18

## 1. Insertions

| # | Location and quoted text (unique) | Claim | Citation | Replacement text |
|---|---|---|---|---|
| 1 | §2, Related work: `Carr--Purcell trains of identical $\pi$ pulses accumulate pulse-area\nerror, the Meiboom--Gill phase choice preserves the component along the\npulse axis \cite{b22,b23}` | Identical-π trains accumulate pulse-area error, while phase choice or alternation compensates it. The robust-DD review covers this explicitly. | b22, b23, **b40** | `Carr--Purcell trains of identical $\pi$ pulses accumulate pulse-area\nerror, the Meiboom--Gill phase choice preserves the component along the\npulse axis \cite{b22,b23,b40}` |
| 2 | §4.1: `versions were Python 3.12.3, Qiskit 2.5.0, qiskit-ibm-runtime 0.49.0 and` | The software used should be cited. | **b35** | `versions were Python 3.12.3, Qiskit 2.5.0 \cite{b35}, qiskit-ibm-runtime 0.49.0 and` |
| 3 | §4.6: `same, because the preset transpiler simplifies exact-$\pi$ rotations\nusing identities that are exact for ideal gates, and because RZ is a` | The preset transpiler re-synthesises single-qubit runs up to a global phase. Documented in the Qiskit architecture and transpiler description. | **b35** | `same, because the preset transpiler simplifies exact-$\pi$ rotations\nusing identities that are exact for ideal gates \cite{b35}, and because RZ is a` |
| 4 | §5.15 (ii): `10\textsuperscript{-3}), so such a miscalibration would not be visible\nin the reported calibration data.` | Average-fidelity and RB-type gate errors understate coherent (unitary) errors, which build up coherently under repetition. | **b36, b37** | `10\textsuperscript{-3}), so such a miscalibration would not be visible\nin the reported calibration data, because average-fidelity (randomized-benchmarking) error rates understate coherent errors, which add up coherently when a gate is repeated \cite{b36,b37}.` |
| 5 | §5.16: `The pulse trains measure the error directly (Table 20f). The same-sign` | Repeating a gate amplifies a coherent error so it can be measured. This is the basis of iterative/interleaved repetition methods. | **b37** | `The pulse trains measure the error directly (Table 20f), by the same principle as error-amplifying gate repetitions \cite{b37}. The same-sign` |
| 6 | §5.16: `the predictions fixed in the analysis script before the first job was` | Fixing predictions before data collection is the standard pre-registration practice that separates confirmatory from exploratory tests. | **b38** | `the predictions fixed in the analysis script before the first job was` → append the citation after "submitted". Exact unique replacement: `the predictions fixed in the analysis script before the first job was\nsubmitted;` → `the predictions fixed in the analysis script before the first job was\nsubmitted, as in a pre-registered test \cite{b38};` |
| 7 | §5.17: `Section 5.13 is therefore specific to the ibm\_fez chain, whereas the` | Residual ZZ (always-on) coupling and crosstalk depend on the device design and the qubit pair, which makes a ZZ-sector effect plausibly chain- or device-specific. | b30, **b39** | `Section 5.13 is therefore specific to the ibm\_fez chain, whereas the` → `Section 5.13 is therefore specific to the ibm\_fez chain (residual ZZ coupling and crosstalk depend on the device design and the qubit pair \cite{b30,b39}), whereas the` |

That is seven insertions using six new references (b35–b40). The quoted text in row 6 is the two-line string shown in the replacement column.

## 2. New bibliography entries

The bibliography currently ends at b34. Add these after it, in the same style:

```latex
\bibitem{b35} A. Javadi-Abhari \emph{et al.}, ``Quantum computing with Qiskit,'' arXiv:2405.08810 (2024).
\bibitem{b36} Y. R. Sanders, J. J. Wallman and B. C. Sanders, ``Bounding quantum gate error rate based on reported average fidelity,'' \emph{New Journal of Physics} {\bfseries 18}, 012002 (2016). doi:10.1088/1367-2630/18/1/012002.
\bibitem{b37} S. Sheldon, L. S. Bishop, E. Magesan, S. Filipp, J. M. Chow and J. M. Gambetta, ``Characterizing errors on qubit operations via iterative randomized benchmarking,'' \emph{Physical Review A} {\bfseries 93}, 012301 (2016). doi:10.1103/PhysRevA.93.012301.
\bibitem{b38} B. A. Nosek, C. R. Ebersole, A. C. DeHaven and D. T. Mellor, ``The preregistration revolution,'' \emph{Proceedings of the National Academy of Sciences} {\bfseries 115}, 2600--2606 (2018). doi:10.1073/pnas.1708274114.
\bibitem{b39} A. Kandala \emph{et al.}, ``Demonstration of a high-fidelity CNOT gate for fixed-frequency transmons with engineered ZZ suppression,'' \emph{Physical Review Letters} {\bfseries 127}, 130501 (2021). doi:10.1103/PhysRevLett.127.130501.
\bibitem{b40} A. M. Souza, G. A. \'{A}lvarez and D. Suter, ``Robust dynamical decoupling,'' \emph{Philosophical Transactions of the Royal Society A} {\bfseries 370}, 4748--4769 (2012). doi:10.1098/rsta.2011.0355.
```

### Sources used for verification

- **b35:** https://arxiv.org/abs/2405.08810. Javadi-Abhari and 11 co-authors, submitted May 2024.
- **b36:** https://arxiv.org/abs/1501.04932 and https://opus.lib.uts.edu.au/handle/10453/160079. New J. Phys. 18, 012002 (2016).
  - The DOI follows the IOP pattern for NJP 18/012002 but was not shown verbatim in the search results. Please check it on the IOP page before submission.
- **b37:** https://link.aps.org/accepted/10.1103/PhysRevA.93.012301. PRA 93, 012301 (2016), six authors, DOI confirmed.
- **b38:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5856500. PNAS 115(11), 2600–2606 (2018), DOI confirmed.
- **b39:** https://arxiv.org/abs/2011.07050 and https://ui.adsabs.harvard.edu/abs/2021PhRvL.127m0501K/abstract. PRL 127, 130501 (2021), DOI confirmed.
  - The published title capitalises "CNOT" as "cnot" in some records. The APS title is "Demonstration of a High-Fidelity CNOT Gate for Fixed-Frequency Transmons with Engineered ZZ Suppression".
- **b40:** https://arxiv.org/pdf/1110.6334 and the bibliographic listing in the search results. Phil. Trans. R. Soc. A 370 (1976), 4748–4769, DOI 10.1098/rsta.2011.0355.

### Considered and not proposed

- **Sheldon et al., PRA 93, 060302 (2016)**, on cross-resonance tune-up. It exists, but no search result confirmed that it uses error-amplification trains, so b37 is used instead.
- **A specific Heron tunable-coupler paper.** None could be confirmed by search, so b39 plus the existing b30 carry the device-dependence statement.
