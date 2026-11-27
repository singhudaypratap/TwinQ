# Reference check: MAIN_in.tex (T2n / IBM Heron manuscript)

Checked 27 Nov 2026. Metadata was checked against the Crossref record for every DOI (api.crossref.org/works/<DOI>, fetched one at a time), and against publisher, arXiv or IBM pages where needed. Claim support was checked against the abstract or full text of each source.

## 0. General notes

- **Count and keys.** There are 42 `\bibitem` entries: b1–b14, b16, b18–b44. Keys b15 and b17 do not exist, and **b43 and b44 are already used** (Carroll; Klimov). New references therefore start at **b45** (see literature_positioning.md).
- **Numbering order.** With `thebibliography`, numbers follow list order. I traced the order of first citation and it is already sequential in IEEE style: b1…b14, b16, b18, b22, b23, b40, b24…b27, b42, b28–b32, b35, b41, b38, b34, b36, b37, b33, b39, b43, b44, b19–b21. Any new entries must go into the list at the place where they are first cited.
- **Template.** The file still uses `\documentclass{ieeeaccess}` with `\doi{10.1109/ACCESS.2026.0000000}` and an IEEE Access history line. For TQE these must be replaced with the TQE template. This is not a reference problem, but a reviewer will see it at once.
- **Format.** Entries use APS-like style ("*Journal* **vol**, art (year). doi:"), not IEEE style (`vol. X, no. Y, Art. no. Z, Year`). TQE production will convert it, but making it consistent first is cleaner. The corrected texts below keep the manuscript's current style, as requested.

## 1. Status table

| Key | Reference (short) | Metadata | Citation support | Status |
|---|---|---|---|---|
| b1 | Fauseweh, Nat. Commun. 15, 2123 (2024) | Matches Crossref | OK (L119) | OK |
| b2 | Lloyd, Science 273, 1073–1078 (1996) | Matches | OK (L119) | OK |
| b3 | Yoshioka et al., Nat. Commun. 16, 5014 (2025) | Matches (19 authors) | OK: ibm_montecarlo, a 133-qubit Heron r1; Trotterized evolutions; Pauli twirling + DD + PEA + TREX (L122, L279) | OK |
| b4 | Visuri et al., npj QI 12, 47 (2026) | Matches (9 authors) | OK (L122, L281). Note: this paper also tested DD (XpXm) on ibm_fez/ibm_marrakesh and found it "did not reduce the noise significantly". That is directly relevant and should be mentioned (see §3) | OK (use more of it) |
| b5 | Viola, Knill, Lloyd, PRL 82, 2417 (1999) | Matches | OK | OK |
| b6 | Lidar, Adv. Chem. Phys. 154, 295–354 (2014) | Matches (Crossref: pp. 295–354, 2014) | OK | OK |
| b7 | Souza, Álvarez, Suter, PRL 106, 240501 (2011) | Matches | OK | OK |
| b8 | Ezzell et al., PR Applied 20, 064027 (2023) | Matches | OK as cited. But see §3: its Appendix B already reports that gate-level (Qiskit) compilation changes DD sequences, and this is not cited | OK (under-used) |
| b9 | IBM docs, "Error mitigation and suppression techniques" | URL works, access date given | OK: the page says DD "is mainly useful for circuits containing gaps", "might not improve performance" for densely packed circuits, and "could even worsen performance due to imperfections in the pulses" | OK |
| b10 | Tong, Zhang, Pokharel, PRX Quantum 6, 030319 (2025) | Matches | OK | OK |
| b11 | Zhao, Chen, Liu, Gong, PRA 111, 022621 (2025) | Matches | OK | OK |
| b12 | Evert et al., PR Applied 24, 044025 (2025) | Matches (8 authors) | OK | OK |
| b13 | Jeong et al., Sci. Rep. 15, 18698 (2025) | Matches (8 authors) | OK, matches the title | OK |
| b14 | Vezvaee, Benito, Morford-Oberst, Bermudez, Lidar, Nat. Commun. 17, 9201 (2026) | Matches (arXiv:2510.18847) | OK: the abstract uses "robust, gap-aware dynamical decoupling" (UR family) on 156-qubit Heron | OK |
| b16 | Nedev & Vitanov, PRL 137, 170803 (2026) | Matches (issue 17, published 22 Oct 2026; arXiv:2510.17692; v1 was titled "Topological Dynamical Decoupling with Complete Pulse Error Cancellation") | **Partly not supported** (L142–147) | Claim fix |
| b18 | IBM docs, "Fractional gates" | URL works, access date given | **Partly overstated** (L156–158) | Claim fix |
| b19 | Pokharel et al., PRL 121, 220502 (2018) | Matches | OK (L1784) | OK |
| b20 | Niu & Todri-Sanial, IEEE TQE 3 (2022) | Pages missing. Crossref: pp. 1–10. IEEE Xplore document 9872062 | **Partly overstated** (L1785) | Fix metadata + claim |
| b21 | Souza, QIP 20, 237 (2021) | Matches (issue 7; arXiv:2006.10585) | OK. The abstract says DD performance "on the Rigetti's qubits is limited by pulse imperfections" and is improved by robust DD. Suggest saying "Rigetti device" | OK (minor wording) |
| b22 | Carr & Purcell, Phys. Rev. 94, 630–638 (1954) | Matches | OK | OK |
| b23 | Meiboom & Gill, RSI 29, 688–691 (1958) | Matches | OK | OK |
| b24 | Maudsley, J. Magn. Reson. 69, 488–491 (1986) | Matches | OK (the usual origin citation for XY-4) | OK |
| b25 | Gullion, Baker, Conradi, J. Magn. Reson. 89, 479–484 (1990) | Matches | OK (XY-8/XY-16) | OK |
| b26 | Genov, Schraft, Vitanov, Halfmann, PRL 118, 133202 (2017) | Matches | OK | OK |
| b27 | Haeberlen & Waugh, Phys. Rev. 175, 453–467 (1968) | Matches | OK | OK |
| b28 | McKay et al., PRA 96, 022330 (2017) | Matches | OK | OK |
| b29 | Wallman & Emerson, PRA 94, 052325 (2016) | Matches | OK | OK |
| b30 | Tripathi et al., PR Applied 18, 024068 (2022) | Matches | OK | OK |
| b31 | Kim et al., Nature 618, 500–505 (2023) | Matches (11 authors) | **Not supported** (L283–284): DD is not mentioned, and the device is a 127-qubit Eagle, not Heron | Claim fix |
| b32 | Childs et al., PRX 11, 011020 (2021) | Matches | OK | OK |
| b33 | Bravyi et al., PRA 103, 042605 (2021) | Matches | OK (correlated readout error, L1289, Table) | OK |
| b34 | Efron & Tibshirani, Bootstrap, Chapman & Hall 1993 | Book exists. No DOI given; the CRC reissue has DOI 10.1201/9780429246593 (Crossref dates it 1994). 1993 is correct for the first edition | OK (DOI optional) | OK |
| b35 | Qiskit SDK v2.5.0, GitHub | v2.5.0 exists (released 2 Jul 2026; latest 2.5.x is 2.5.2). URL and access date present | Weak for L467 (see §2) | OK (suggest an addition) |
| b36 | Sanders, Wallman, Sanders, NJP 18, 012002 (2016) | Matches (online Dec 2015, vol. 18 = 2016) | OK | OK |
| b37 | Sheldon et al., PRA 93, 012301 (2016) | Matches | OK (iterative RB: repeated gates expose coherent error) | OK |
| b38 | Nosek et al., PNAS 115, 2600–2606 (2018) | Matches (issue 11) | OK. See §2 on the word "pre-registered" | OK (wording) |
| b39 | Kandala et al., PRL 127, 130501 (2021) | Matches (Crossref title: "…High-Fidelity CNOT Gate…") | OK | OK |
| b40 | Souza, Álvarez, Suter, Phil. Trans. R. Soc. A 370, 4748–4769 (2012) | Matches | OK | OK |
| b41 | Seif et al., ISCA 2024, pp. 310–324 | Matches | OK but incomplete (L469–470, see §2) | OK |
| b42 | Brown & Lidar, PRX Quantum 6, 020354 (2025) | Matches | OK | OK |
| b43 | Carroll et al., npj QI 8, 132 (2022) | Matches | **Partial** (L1456): about T1 fluctuations, while the claim is about frequency | Claim fix (add a ref) |
| b44 | Klimov et al., PRL 121, 090502 (2018) | Matches (33 authors) | **Partial** (L1456): same as b43 | Claim fix (add a ref) |

Summary: no reference is fabricated. Every DOI resolves to the stated work, and metadata is correct apart from the missing pages in b20. Six entries need changes to the claim they support: b16, b18, b20, b31, and b43/b44 together. Two more (b8, b41) are cited correctly but leave out the most relevant prior result (see §3).

## 2. Citation-support findings (with the exact manuscript text)

### b16 (Nedev & Vitanov), Introduction L142–147
> "Their transmon experiments (ibm\_torino and an IQM device) reported longer measured coherence times than CPMG, UDD and XY-family sequences \cite{b16}. … In that study the figure of merit is a preserved population on idle qubits."

What the paper reports: the experiments ran on one qubit of ibm_torino (Heron r1, fractional RX(θ), 32 ns) and one qubit of IQM Garnet. The supplement compares T2 for CPMG, XY4, UR10 and T10 only (IBM: 312.6, 274.0, 318.4, 344.6 µs; IQM: 27.4, 34.0, 34.0, 43.9 µs). UDD, KDD and QDD appear only in the population-versus-detuning or pulse-area robustness comparison, not in the coherence-time comparison. The figures of merit are population plateaus and fitted T2.

Suggested text: "Their single-qubit transmon experiments (ibm\_torino and IQM Garnet) showed wider population plateaus under pulse-area and detuning errors than CPMG, UDD, KDD and XY4, and longer fitted coherence times than CPMG, XY4 and UR10 \cite{b16}. … In that study the figures of merit are the preserved population and the fitted coherence time of a single idle qubit."

Also note that their IBM runs used the same fractional-RX, virtual-RZ route as this study (R_Z(−φ)R_X(θ)R_Z(φ)). The paper does not describe its transpiler settings. This is worth one careful sentence in the Discussion, as an open point and not as a criticism.

### b18 (IBM fractional gates), Introduction L155–158
> "IBM documents this as an experimental feature that cannot currently be combined with Pauli twirling, probabilistic error cancellation or zero-noise extrapolation \cite{b18}"

The page lists Pauli twirling, PEC, and **zero-noise extrapolation using probabilistic error amplification (PEA)**, and says TREX measurement twirling *is* supported. It does not rule out ZNE in general (for example by gate folding). Fix: "…Pauli twirling, probabilistic error cancellation or PEA-based zero-noise extrapolation \cite{b18}". The same applies to L1883–1885 ("cannot be combined with several standard mitigation methods"), which is fine as written. The other b18 claims (RZZ angle range 0 to π/2, L637; error values copied from the non-fractional gate, L1760) match the page.

### b20 (Niu & Todri-Sanial), Discussion L1784–1785
> "Niu and Todri-Sanial found that DD benefit on IBM hardware is circuit- and pulse-count-dependent \cite{b20}"

The abstract says "DD can be a benefit for only certain types of quantum algorithms" and that combining DD with pulse-level optimization gives consistent gains. I found no headline "pulse-count-dependent" result. Fix: "Niu and Todri-Sanial found that DD benefited only some algorithm classes on IBM hardware \cite{b20}". Only keep "pulse-count" if you can point to the specific figure in the paper.

Corrected bibitem:
```
\bibitem{b20} S. Niu and A. Todri-Sanial, ``Effects of dynamical decoupling and pulse-level optimizations on IBM Quantum Computers,'' \emph{IEEE Transactions on Quantum Engineering} {\bfseries 3}, 1--10 (2022). doi:10.1109/TQE.2022.3203153.
```

### b31 (Kim et al. 2023), Related work L283–284
> "Large-scale Trotterized Ising dynamics on IBM hardware have also been combined with DD and zero-noise extrapolation \cite{b31}"

The paper (Trotterized 2D TFIM, 127-qubit **Eagle** ibm_kyiv) uses Pauli twirling and ZNE with probabilistic error amplification. In the text I could read, DD is not mentioned. The sentence also sits under the heading "Trotterized dynamics on Heron-class hardware". Fix: "Large-scale Trotterized Ising dynamics on a 127-qubit IBM Eagle processor have been combined with Pauli twirling and zero-noise extrapolation \cite{b31}". Alternatively, replace "DD" with a source that actually used DD, such as b3 (Yoshioka: twirling + DD + PEA + TREX on Heron). If the authors know of a DD statement in Kim et al.'s Methods or SI, they should check it before keeping the current wording; I could not find one.

### b43, b44 (Carroll; Klimov), Discussion L1454–1456
> "This is consistent with the known fluctuation of superconducting-qubit parameters on time scales of minutes to hours, which a once-per-calibration report cannot capture \cite{b43,b44}."

Both papers are about **T1** fluctuations (TLS defects). The argument here is about **qubit-frequency (detuning)** offsets at the kHz level. Klimov does link T1 fluctuations to TLS frequency diffusion, but neither paper shows that qubit frequency itself drifts by kHz. Fix: keep b43/b44 for "relaxation times", and add a frequency-stability source: Burnett et al. 2019 (npj QI 5, 54; studies the temporal stability of T1, T2 and qubit frequency, proposed b51). Shirizly et al. 2024 (PRL 132, 010601; detuning/frame errors and charge-parity splitting on IBM qubits are cancelled by standard DD, proposed b50) supports the "DD suppresses it" part. Suggested wording: "…consistent with known fluctuations of superconducting-qubit relaxation times \cite{b43,b44} and transition frequencies \cite{b51} on time scales of minutes to hours, and with detuning (frame) errors on IBM devices that standard DD cancels \cite{b50}."

### b35 (Qiskit), Section III L466–467
> "because the preset transpiler simplifies exact-$\pi$ rotations using identities that are exact for ideal gates \cite{b35}"

Citing the whole repository does not support a specific behaviour. Name the pass(es) responsible, as identified in your audit (for example the 1q-optimization pass that merged or rewrote the RX/RZ runs at level 1), and cite the Qiskit API documentation page for that pass in Qiskit 2.5 with an access date. Add the Qiskit paper (Javadi-Abhari et al., arXiv:2405.08810, proposed b52) as the standard software citation. I did not confirm which pass is responsible; that has to come from your archived transpiled circuits or pass-manager log.

### b41 (Seif et al.), Section III L468–470
> "That compilation choices change how coherent errors in DD accumulate is known from context-aware compiling \cite{b41}"

This is supported, but it leaves out the two closest precedents:
1. Ezzell et al. (b8), Appendix B: Y compiled as virtual-Z + X "does not behave like Y". The Qiskit transpiler "sometimes combines a Z_v into a global phase", so "two circuits can be logically equivalent while implementing different DD sequences". UR20 at circuit level was "substantially worse" than at pulse level.
2. Vezvaee et al., PRX Quantum 6, 020348 (2025) (proposed b45): "improper gate decomposition can result in … the implementation of the wrong sequence" in DD, and incorrect virtual-Z use can amplify coherent pulse errors even in robust sequences.

Suggested text: "That gate-level compilation can execute a different DD sequence from the designed one, and so change how coherent pulse errors accumulate, has been shown for virtual-Z decompositions of robust sequences \cite{b8,b45} and for context-aware DD insertion \cite{b41}; here the effect is traced to individual exact-$\pi$ rewrites of the twin structure." See literature_positioning.md for what this means for the novelty claims.

### b38 (Nosek), Methods L739–740
> "For every job of Studies B and C the predictions were fixed in the analysis script before the first job was submitted, as in a pre-registered test \cite{b38}"

The citation fits, and the wording "as in" is careful. The Abstract and Contributions use "Pre-registered hardware tests" without qualification, though. Nosek et al. define preregistration as a time-stamped, public or third-party record made before data are seen. If the predictions exist only in a local script, a reviewer may object. Fix one of two ways: (a) deposit the scripts with a timestamp (OSF, Zenodo, or a git commit hash with date) and cite it, or (b) write "predictions fixed before data collection (internally pre-specified)" in the Abstract and Contributions.

### Minor wording
- b21 (L1786–1788): "Souza attributed the limited benefit of decoupling on his device" → "on a Rigetti device". This is supported.
- b9 (L133–135): supported, and the quotes match the current page.
- b22 (L517–518): "a CPMG-like train of four identical pulses \cite{b22}". Strictly, identical-phase π pulses with the axis along the drive are the Meiboom–Gill (CPMG) case when the axis is parallel to the state, and the Carr–Purcell case otherwise. "CP-like (identical-phase) train" with \cite{b22,b23} is more precise. Optional.

## 3. Missing citations a reviewer is likely to ask for

- **Ezzell et al. Appendix B (b8)** and **Vezvaee et al. 2025 (new b45)**. These come first: they are the direct precedents for "compilation changes the executed DD sequence and its robustness". See §2 (b41) and the positioning file.
- **Uhrig 2007 (new b46).** UDD is named in the Introduction (L145) but has no source.
- **Visuri et al. (b4)** already reports that DD did not help Trotterized TFIM circuits on the same two devices (ibm_fez, ibm_marrakesh). One sentence in Related Work would strengthen the motivation.
- **IBM's removal of pulse-level access (February 2025).** This explains why a gate-level audit is the only option on Heron today, whereas Ezzell et al. recommended OpenPulse. The IBM page `https://quantum.cloud.ibm.com/docs/en/guides/pulse-migration` states that pulse-level control "has been deprecated and will be removed in early 2025" and that `qiskit.pulse` "will be removed in Qiskit SDK v2.0.0". A May 2026 preprint (Malarchick, arXiv:2605.15233) gives the removal date as 3 February 2025. Cite it as an IBM documentation entry with an access date. Check the exact page title on the live page before citing; I saw only the content.
