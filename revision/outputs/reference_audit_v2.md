# Reference audit v2 (b1–b40) and recent supporting literature

Source file audited: `revision/manuscript/T2n_Manuscript_MAIN_pre_restructure.tex` (thebibliography b1–b40).
Date of audit: 2026-11-07. No `.tex` file was edited.

**Verification channel and its limit.** Only web search was available. `api.crossref.org` and
`doi.org` were blocked by the session proxy (HTTP 403 on CONNECT), so **no DOI was resolved
directly**. "DOI confirmed" below means the exact DOI string was seen on a publisher, repository,
DOAJ/library or arXiv journal-ref record for that paper. Before submission, resolve every DOI once
at https://doi.org (a 5-minute manual check).

Status legend:
* **OK**: all fields and the DOI were seen verbatim on at least one independent record.
* **OK\***: the entry matches the standard record for this well-known paper, but it was not
  re-searched in this session. Low risk, but resolve the DOI before submission.
* **CORRECT**: a field should change. A corrected `\bibitem` is given.
* **UNVERIFIED**: at least one field could not be confirmed. Do not change it silently. The user must check it.

## Part 1. b1–b40

| key | status | issue / note | corrected `\bibitem` (only where needed) | source URL |
|---|---|---|---|---|
| b1 | OK\* | Fauseweh, Nat. Commun. 15, 2123 (2024) | — | — |
| b2 | OK\* | Lloyd, Science 273, 1073 (1996) | — | — |
| b3 | OK | Nat. Commun. 16, 5014 (2025); DOI confirmed | — | https://www.nature.com/nature-index/article/10.1038/s41467-025-59716-z ; arXiv:2407.14431 |
| b4 | OK | npj QI 12, 47 (2026); DOI confirmed | — | https://paperity.org/p/370780698/digitized-counterdiabatic-quantum-critical-dynamics ; arXiv:2502.15100 |
| b5 | OK\* | Viola, Knill, Lloyd PRL 82, 2417 (1999) | — | — |
| b6 | UNVERIFIED (DOI only) | Adv. Chem. Phys. **154**, 295–453 (2014) confirmed. The chapter DOI `10.1002/9781118742631.ch11` was **not** seen on any record. | Safe form if the DOI cannot be resolved: `\bibitem{b6} D. A. Lidar, ``Review of decoherence-free subspaces, noiseless subsystems, and dynamical decoupling,'' in \emph{Advances in Chemical Physics}, vol. 154, pp. 295--453 (Wiley, 2014). arXiv:1208.5791.` | https://qserver.usc.edu/?p=3995 ; https://arxiv.org/abs/1208.5791 |
| b7 | OK\* | Souza, Álvarez, Suter PRL 106, 240501 (2011) | — | — |
| b8 | OK\* | Ezzell et al. PRApplied 20, 064027 (2023) | — | — |
| b9 | OK | URL is live (also mirrored at eu-de). The page covers DD (default "XX", option "XpXm"), twirling, TREX and ZNE. "Accessed September 2026" is acceptable. Update it to the month of final submission if you re-check. | — | https://quantum.cloud.ibm.com/docs/en/guides/error-mitigation-and-suppression-techniques |
| b10 | UNVERIFIED (vol./article) | Authors, title, PRX Quantum, 2025-08-01 and DOI `10.1103/h7pq-s159` confirmed (DOAJ library record). Volume 6 is consistent with an Aug-2025 date, but **article number 030319 was not seen**. | Keep as is if the APS page shows 030319; otherwise `\bibitem{b10} C. Tong, H. Zhang and B. Pokharel, ``Empirical learning of dynamical decoupling on quantum processors,'' \emph{PRX Quantum} {\bfseries 6} (2025). doi:10.1103/h7pq-s159.` | https://library.kab.ac.ug/Record/doaj-art-325e1bde4e8441d6883bc67450f4d51e ; https://arxiv.org/abs/2403.02294 |
| b11 | OK | Journal ref PRA 111, 022621 (2025) on arXiv; authors match. DOI follows the APS pattern (not resolved). | — | https://arxiv.org/abs/2310.10991v4 |
| b12 | OK | Title, PRApplied 24, 044025 (8 Oct 2025) and DOI confirmed | — | https://journals.aps.org/prapplied/abstract/10.1103/8lxc-lvv1 |
| b13 | OK (article no. unconfirmed) | Sci. Rep. 15 (2025), DOI `10.1038/s41598-025-02370-8` confirmed, published 2025-05-28. Article number 18698 was not seen; the DOI is authoritative. | — | https://library.kab.ac.ug/Record/doaj-art-7a324d9d1236457086ac2b623d5ca828 |
| b14 | **UNVERIFIED** | The search found **no record** of DOI `10.1038/s41467-026-76090-6`, volume 17 or article 9201. Only arXiv:2510.18847 and secondary mentions were found. **This is the highest-risk entry.** | Unless the Nature page confirms the entry: `\bibitem{b14} A. Vezvaee, C. Benito, M. Morford-Oberst, A. Bermudez and D. A. Lidar, ``Surface code scaling on heavy-hex superconducting quantum processors,'' arXiv:2510.18847 (2025).` | https://arxiv.org/abs/2510.18847 |
| b15 | OK | arXiv:2605.05256, Shirgure & Niu (v2 14 May 2026) | — | https://arxiv.org/abs/2605.05256 |
| b16 | OK | PRL 137, 170803, published 22 Oct 2026, DOI confirmed; arXiv:2510.17692 v1 title "Topological dynamical decoupling with complete pulse error cancellation" confirmed | — | https://journals.aps.org/prl/abstract/10.1103/m4dt-9rkf ; https://arxiv.org/abs/2510.17692 |
| b17 | CORRECT (initial) | The arXiv record lists "Tihomir Tenev". The middle initial "G." could not be confirmed. Title and ID confirmed. | `\bibitem{b17} T. Tenev, N. P. Nedev and N. V. Vitanov, ``Improvement of performance of Grover's algorithm on three generations of Heron family IBM QPUs without and with topological dynamical decoupling,'' arXiv:2604.23228 (2026).` (Keep "N. P. Nedev" only if the arXiv page shows the middle initial; b16 uses the same form.) | https://arxiv.org/abs/2604.23228 |
| b18 | OK | URL is live. The page says fractional RX (any angle) and RZZ (0, π/2) are available on Heron, with `use_fractional_gates=True`, and marks the feature as experimental. "Accessed September 2026" is acceptable. | — | https://quantum.cloud.ibm.com/docs/en/guides/fractional-gates |
| b19 | OK\* | Pokharel et al. PRL 121, 220502 (2018). Add `\emph{}`/bold formatting so it matches the other entries (cosmetic). | `\bibitem{b19} B. Pokharel, N. Anand, B. Fortman and D. A. Lidar, ``Demonstration of fidelity improvement using dynamical decoupling with superconducting qubits,'' \emph{Physical Review Letters} {\bfseries 121}, 220502 (2018). doi:10.1103/PhysRevLett.121.220502.` | — |
| b20 | OK (volume omitted) | DOI `10.1109/TQE.2022.3203153` confirmed (DOAJ); HAL hal-03645284. The volume/article number was not seen, so the current omission is correct. | — | https://doaj.org/article/5f2b46f903ab4c5598df81cdbd8ed54a ; https://hal.archives-ouvertes.fr/hal-03645284 |
| b21 | OK | QIP 20, 237 (2021), DOI `10.1007/s11128-021-03176-z` confirmed via the arXiv journal-ref. Note that the arXiv title differs slightly ("…in Superconducting Qubits"); the published title is the one in the manuscript. | — | https://arxiv.org/abs/2006.10585 |
| b22 | OK\* | Carr & Purcell Phys. Rev. 94, 630 (1954) | — | — |
| b23 | OK\* | Meiboom & Gill RSI 29, 688 (1958) | — | — |
| b24 | OK\* | Maudsley JMR 69, 488 (1986) | — | — |
| b25 | OK\* | Gullion, Baker, Conradi JMR 89, 479 (1990) | — | — |
| b26 | OK\* | Genov et al. PRL 118, 133202 (2017) | — | — |
| b27 | OK\* | Haeberlen & Waugh Phys. Rev. 175, 453 (1968) | — | — |
| b28 | OK\* | McKay et al. PRA 96, 022330 (2017) | — | — |
| b29 | OK\* | Wallman & Emerson PRA 94, 052325 (2016) | — | — |
| b30 | OK\* | Tripathi et al. PRApplied 18, 024068 (2022) (arXiv:2108.04530 seen in results) | — | — |
| b31 | OK\* | Kim et al. Nature 618, 500 (2023) | — | — |
| b32 | OK\* | Childs et al. PRX 11, 011020 (2021) | — | — |
| b33 | OK\* | Bravyi et al. PRA 103, 042605 (2021) | — | — |
| b34 | OK | Book, no DOI needed | — | — |
| b35 | OK\* | Javadi-Abhari et al. arXiv:2405.08810 (2024) | — | — |
| b36 | OK | NJP 18, 012002 (2016), DOI confirmed | — | https://opus.lib.uts.edu.au/handle/10453/160079 ; arXiv:1501.04932 |
| b37 | OK\* | Sheldon et al. PRA 93, 012301 (2016) | — | — |
| b38 | OK | PNAS 115, 2600–2606 (2018), DOI confirmed (PMC5856500) | — | https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5856500/ |
| b39 | OK\* | Kandala et al. PRL 127, 130501 (2021) | — | — |
| b40 | OK\* | Souza, Álvarez, Suter Phil. Trans. R. Soc. A 370, 4748 (2012) | — | — |

**Must-do before submission:** (1) b14: confirm it on nature.com or switch to the arXiv form;
(2) b6: resolve the chapter DOI or drop it; (3) b10: confirm article 030319 on journals.aps.org;
(4) b17: change the initial; (5) resolve all OK\* DOIs once at doi.org.

## Part 2. Recent and supporting works (verified; optional)

Add only what the restructured text actually cites. The anchor quotes are from the pre-restructure text.

**b41: compiler-aware DD (2024).** Supports the Section 4.6 claim that compilation changes how DD
works in practice. Anchor (l. 740): "the preset transpiler simplifies exact-$\pi$ rotations".
It fits because it shows, on IBM hardware, that the circuit context and compiler choices determine
whether DD suppresses correlated errors, which matches our finding that compilation reorganises error accumulation.
```
\bibitem{b41} A. Seif, H. Liao, V. Tripathi, K. Krsulich, M. Malekakhlagh, M. Amico, P. Jurcevic and A. Javadi-Abhari, ``Suppressing correlated noise in quantum computers via context-aware compiling,'' in \emph{Proc. 2024 ACM/IEEE 51st Annu. Int. Symp. Computer Architecture (ISCA)}, 2024, pp. 310--324. doi:10.1109/ISCA59077.2024.00031 (arXiv:2403.06852).
```
Source: https://arxiv.org/abs/2403.06852 (journal-ref and DOI listed there); https://research.ibm.com/publications/suppressing-correlated-noise-in-quantum-computers-via-context-aware-compiling

**b42: multi-qubit DD and crosstalk on IBM devices (2025).** Place it in Related Work next to
b12/b13/b30. Anchor (l. 249): "simultaneous pulses do not remove ZZ coupling". It fits because it is
a recent, peer-reviewed DD scheme for ZZ crosstalk on superconducting QPUs with IBM-hardware tests.
```
\bibitem{b42} A. F. Brown and D. A. Lidar, ``Efficient chromatic-number-based multiqubit decoherence and crosstalk suppression,'' \emph{PRX Quantum} {\bfseries 6} (2025). doi:10.1103/1d4l-73x6 (arXiv:2406.13901).
```
The article number was not seen, so add it from the APS page. Source: https://library.kab.ac.ug/Record/doaj-art-acff7bbc011548689626b669a60da457/Description ; https://arxiv.org/abs/2406.13901

**b43: qubit-parameter fluctuations on IBM devices (2022; just before the 2023 window but directly on point).**
Anchor (l. 2443): "a qubit-frequency drift of this size would explain both the sign changes".
It fits because it is an IBM Quantum measurement of temporal fluctuations of qubit parameters (T1, linked to TLS) over about 9 months.
Cite it **only** for "qubit parameters fluctuate between calibrations", **not** for kHz frequency drift specifically.
```
\bibitem{b43} M. Carroll, S. Rosenblatt, P. Jurcevic, I. Lauer and A. Kandala, ``Dynamics of superconducting qubit relaxation times,'' \emph{npj Quantum Information} {\bfseries 8} (2022). doi:10.1038/s41534-022-00643-y (arXiv:2105.15201).
```
The article number was not seen, so add it from nature.com. Source: https://doaj.org/article/012c1adc112e4f1c94034f341c1c5a93 ; https://arxiv.org/abs/2105.15201

**b44: TLS-induced fluctuations (2018, foundational; optional).** Use it with b43 for the same sentence.
It fits because it gives direct evidence that individual TLS defects cause the largest temporal and spectral fluctuations.
```
\bibitem{b44} P. V. Klimov \emph{et al.}, ``Fluctuations of energy-relaxation times in superconducting qubits,'' \emph{Physical Review Letters} {\bfseries 121}, 090502 (2018). doi:10.1103/PhysRevLett.121.090502.
```
Source: https://link.aps.org/accepted/10.1103/PhysRevLett.121.090502 ; https://arxiv.org/abs/1809.01043

**Considered and rejected:**
* Burnett et al., npj QI 5 (2019), DOI 10.1038/s41534-019-0168-5. Sources disagree on the article number (9 vs 54), and it adds nothing beyond b43/b44.
* No peer-reviewed 2023–2026 paper was found that measures kHz-level qubit-frequency drift on IBM Heron. Do **not** claim literature support for the specific 4–20 kHz figure; it is our own measurement (Sections 5.19/5.20).
* No further Vitanov-group T2n follow-up was found beyond b16/b17.
