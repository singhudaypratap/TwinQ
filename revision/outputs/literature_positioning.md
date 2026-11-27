# Literature positioning and gap analysis (T2n in Trotterized Ising circuits on IBM Heron)

Search date: 27 November 2026 (web search, arXiv, Crossref, publisher pages). The search was targeted, not systematic, so the "not found" statements below come with that caveat.

## 1. What has been done

**DD on IBM and other superconducting hardware.** Pokharel et al. (2018, b19) showed fidelity gains on IBM and Rigetti devices that depended on the sequence and on the pulse spacing. Ezzell et al. (2023, b8) compared many sequence families at pulse level on IBM devices and found that robust sequences (UR, KDD, Uhrig-type spacing) usually do best, with strong dependence on device and state. Souza (2021, b21) ran process tomography of robust DD on Rigetti and found the limit was pulse imperfection. Tripathi et al. (2022, b30) and Brown & Lidar (2025, b42) treated ZZ crosstalk, and Evert et al. (2025, b12) introduced syncopated DD for crosstalk inside circuits. Tong et al. (2025, b10) and Rahman, Egger & Arenz (2024, new) learn or optimize sequences on the device instead of fixing them in advance.

**DD in active circuits, not only idle qubits.** Niu & Todri-Sanial (2022, b20) found that DD helps only some algorithm classes on IBM. ADAPT (Das et al. 2021, new) chooses which qubits to decouple in application circuits. Q-CTRL's deterministic error-suppression workflow (Mundada et al. 2023, new) combines DD with compilation for algorithms. Seif et al. (2024, b41) use context-aware DD insertion in a compiler. DD is a standard layer in IBM utility-scale experiments (Yoshioka et al. 2025, b3) and in surface-code memory on Heron (Vezvaee et al. 2026, b14). Shirizly et al. (2024, new) showed on IBM devices that standard DD cancels detuning (frame) errors and charge-parity oscillations, while staggered DD handles ZZ.

**DD in Trotter or Hamiltonian simulation on hardware.** It is used as an ingredient (b3). Visuri et al. (2026, b4), on the same devices as this study (ibm_fez, ibm_marrakesh), tested XpXm DD for Trotterized TFIM and found it "did not reduce the noise significantly". **I found no study that compares several DD families inside the post-step windows of a Trotter circuit across several observables.**

**Robust and higher-order sequences.** The sources are CPMG/CP (b22, b23), XY4/XY8 (b24, b25), KDD (b7, b40), UR (b26) and UDD (Uhrig 2007, new, not yet cited). Twinned DD (Nedev & Vitanov, PRL 137, 170803, 2026, b16) is very recent, published 22 Oct 2026. **I found no independent hardware test of T2n and no follow-up paper.** The original tests are single-qubit and idle (ibm_torino Heron r1 and IQM Garnet). They used fractional RX(θ) with virtual RZ, the same route as this study, and do not describe their transpiler settings.

**Compiler and transpiler effects on DD and coherent-error cancellation.** This is the important overlap.
- Ezzell et al. 2023 (b8), Appendix B: on IBM, Y is compiled into virtual-Z + X, which "does not behave like Y". The Qiskit transpiler "sometimes combines a Z_v into a global phase", so "two circuits can be logically equivalent while implementing different DD sequences". Circuit-level UR20 was "substantially worse" than pulse-level UR20. Their recommendation was OpenPulse.
- Vezvaee, Tripathi, Kowsari, Levenson-Falk & Lidar, PRX Quantum 6, 020348 (2025): non-symmetric virtual-Z compilation can implement "the wrong sequence" in DD and can amplify coherent pulse errors *even in sequences designed to be robust against systematic control errors*.
- Seif et al. 2024 (b41): context-aware compilation of DD changes the accumulation of correlated coherent errors.
- Randomized compiling and twirling (b29) are the standard remedy, but they are unavailable on the fractional-gate path (b18).
- IBM removed pulse-level access on all QPUs in early 2025 (IBM pulse-migration guide). The OpenPulse workaround recommended by Ezzell et al. is therefore no longer available on Heron. Gate-level DD, with fractional RX in this study, is now the only user-level route, and it is exposed to transpiler rewrites.

**Fractional gates on Heron.** The IBM documentation (b18) and the T2n paper (b16) use them. Visuri et al. (b4) evaluated transpilation options that include them. I found no study of how fractional gates interact with DD compilation.

**Observable dependence and pre-registration.** Shirizly et al. (2024) show that different stabilizers decay differently under the same DD because of edge-specific ZZ. Energy-only scoring hiding sector cancellation is a known concern in VQE and Trotter benchmarking, but I found no DD-specific study of it. Pre-registration is essentially absent from quantum-hardware papers. b38 is the general reference. I found no quantum-hardware precedent worth citing, so present it as a methodological choice and do not claim it as a contribution in itself.

## 2. What has not been done (the gap, stated narrowly)

1. No hardware test of T2n anywhere other than a single idle qubit, and in particular none inside an active, entangling Trotter circuit.
2. No report of the specific mechanism found here: an exact-π simplification at optimization level 1 turns the T4(δ=0) twin into four identical-sign RX(π) pulses and rewrites T8's Y-type pulses so that the **pulse-area self-inversion**, the defining property of T2n, is lost while the ideal window unitary is kept. Prior work (b8, Vezvaee 2025) shows that compilation *can* change DD sequences. It does not show this mechanism for this family, or how it affects observables.
3. No test of this kind of compiler effect with predictions fixed in advance and a causal intervention on hardware: restoring the twin, switching to optimization level 0, injecting pulse-area error, and the near-zero offset δ = ±0.001 control.
4. No study showing that, in a DD comparison for Trotter dynamics, the sign of the energy effect can be set by cancellation between Hamiltonian sectors and can depend on the execution (linked to kHz detuning).

## 3. What this study adds (draft statement, 4 sentences)

Twinned DD was introduced and tested on single idle qubits, and earlier work had already shown that gate-level compilation of virtual-Z-based sequences can execute a different DD sequence from the one designed. This study tests T2n inside the recurring post-step windows of a Trotterized Ising circuit on two IBM Heron r2 devices and scores it on three observables. It identifies a concrete transpiler rewrite, exact-π simplification at the default optimization level, that keeps the ideal unitary of every window but removes the twin's pulse-area self-inversion for T4 at δ = 0 and for T8. With predictions fixed before the runs, restoring the twin or compiling at optimization level 0 brought the magnetization excess down to the XY4 level on both devices, while the pair-correlation and energy effects proved device- and execution-dependent.

## 4. Prior work that overlaps with the main finding (must be acknowledged)

| Work | Overlap | How to position |
|---|---|---|
| Ezzell et al., PR Applied 20, 064027 (2023) (b8), App. B | Shows that Qiskit circuit-level compilation (virtual-Z + X for Y, Z_v absorbed into a global phase) executes a different DD sequence and degrades robust UR20 relative to pulse level | Closest precedent. This study differs in the specific rewrite (exact-π simplification flipping RX(−π) to RX(+π) and collapsing the twin), in the sequence family (T2n), and in the setting (active Trotter circuit, fractional gates, no pulse access). It also uses intervention tests, not only a circuit-versus-pulse comparison. The manuscript must cite this appendix explicitly in Sec. III-C/"executed sequences" and in Related Work §C. |
| Vezvaee et al., PRX Quantum 6, 020348 (2025) (new b45) | Shows that non-symmetric virtual-Z compilation can implement the wrong DD sequence and amplify coherent pulse errors in robust sequences | Same principle. This study is a concrete transpiler instance of it for T2n, with observable-level consequences. The claim "we are not aware of … what the compiler does to its designed robustness" (L291–296) should be reworded to "for T2n" and should cite b8 and b45. |
| Seif et al., ISCA 2024 (b41) | Compiler-level DD choices change coherent error accumulation | Already cited. Keep it. |
| Visuri et al., npj QI 12, 47 (2026) (b4) | DD (XpXm) gave no significant gain for Trotterized TFIM on ibm_fez and ibm_marrakesh | Supports the motivation. Add one sentence. |
| Nedev & Vitanov, PRL 137, 170803 (2026) (b16) | Same fractional-RX route on ibm_torino | Note neutrally that their transpiler settings are not reported, so whether exact-π rewrites affected their θ = π points is not known from the paper. Do not suggest that their result is wrong. |

**Specific rewording needed in the manuscript:**
- Contribution 2 (L185–191) and the Research gap (L291–296): change "what the compiler does to its designed robustness" to "which compiler rewrite removes the T2n pulse-area self-inversion, and with what observable-level consequences", and add "Compilation-induced changes to executed DD sequences have been reported before \cite{b8,b45}".
- Introduction L162–164 ("A further point turned out to be decisive…"): add \cite{b8,b45} after "may legally rewrite the designed pulses".
- Related Work §C: add the pulse-access removal (IBM doc) and the Ezzell App. B / Vezvaee results.

## 5. Proposed additional references (verified; keys start at b45 because b43 and b44 are taken)

Each entry was checked on Crossref (metadata as shown) or arXiv.

```
\bibitem{b45} A. Vezvaee, V. Tripathi, D. Kowsari, E. Levenson-Falk and D. A. Lidar, ``Virtual-Z gates and symmetric gate compilation,'' \emph{PRX Quantum} {\bfseries 6}, 020348 (2025). doi:10.1103/PRXQuantum.6.020348.
```
Verified on Crossref (published 10 Jun 2025; arXiv:2407.14782). This is the direct precedent for compilation through virtual Z breaking robust DD, and is essential for the Introduction, Related Work §C and Sec. III-C.

```
\bibitem{b46} G. S. Uhrig, ``Keeping a quantum bit alive by optimized $\pi$-pulse sequences,'' \emph{Physical Review Letters} {\bfseries 98}, 100504 (2007). doi:10.1103/PhysRevLett.98.100504.
```
Verified on Crossref. UDD is named in the Introduction but not cited. Goes in Related Work §A.

```
\bibitem{b47} P. Das, S. Tannu, S. Dangwal and M. Qureshi, ``ADAPT: Mitigating idling errors in qubits via adaptive dynamical decoupling,'' in \emph{Proc. 54th Annu. IEEE/ACM Int. Symp. Microarchitecture (MICRO-54)}, 2021, pp. 950--962. doi:10.1145/3466752.3480059.
```
Verified on Crossref. This is DD in application circuits on IBM, chosen per circuit, and supports "DD as part of the algorithm-plus-hardware system" (L136–137).

```
\bibitem{b48} P. S. Mundada \emph{et al.}, ``Experimental benchmarking of an automated deterministic error-suppression workflow for quantum algorithms,'' \emph{Physical Review Applied} {\bfseries 20}, 024034 (2023). doi:10.1103/PhysRevApplied.20.024034.
```
Verified on Crossref (11 authors). DD is combined with compilation in algorithm benchmarks on IBM hardware. It is an active-circuit precedent.

```
\bibitem{b49} A. Rahman, D. J. Egger and C. Arenz, ``Learning how to dynamically decouple by optimizing rotational gates,'' \emph{Physical Review Applied} {\bfseries 22}, 054074 (2024). doi:10.1103/PhysRevApplied.22.054074.
```
Verified on Crossref (arXiv:2405.08689). Gate-level, device-optimized DD on superconducting qubits that beats CPMG, XY4 and UR6. It sits next to b10 and is relevant because it also works at the gate, not pulse, level.

```
\bibitem{b50} L. Shirizly, G. Misguich and H. Landa, ``Dissipative dynamics of graph-state stabilizers with superconducting qubits,'' \emph{Physical Review Letters} {\bfseries 132}, 010601 (2024). doi:10.1103/PhysRevLett.132.010601.
```
Verified on Crossref. On IBM devices, standard DD cancels detuning (frame) errors and parity oscillations, staggered DD handles ZZ, and stabilizers sharing a strongly coupled edge behave differently. It supports the kHz-detuning explanation (Sec. energy) and observable dependence.

```
\bibitem{b51} J. J. Burnett, A. Bengtsson, M. Scigliuzzo, D. Niepce, M. Kudra, P. Delsing and J. Bylander, ``Decoherence benchmarking of superconducting qubits,'' \emph{npj Quantum Information} {\bfseries 5}, 54 (2019). doi:10.1038/s41534-019-0168-5.
```
Verified on Crossref. It studies the temporal stability of T1, T2 and qubit frequency, and supplies the frequency-fluctuation support that b43/b44 lack (L1456).

```
\bibitem{b52} A. Javadi-Abhari \emph{et al.}, ``Quantum computing with Qiskit,'' arXiv:2405.08810 (2024).
```
Verified on arXiv (12 authors; v3 19 Jun 2024). I found no journal version on the arXiv page. This is the standard Qiskit citation, to add next to b35 for the transpiler behaviour.

```
\bibitem{b53} IBM Quantum, ``Pulse migration guide'' [check exact page title on the live page], IBM Quantum Documentation (accessed November 2026). https://quantum.cloud.ibm.com/docs/en/guides/pulse-migration
```
The URL was verified and the content says pulse-level control "has been deprecated and will be removed in early 2025", with fractional gates as the replacement on Heron. **I did not see the page title, so confirm it before use.** It explains why a gate-level audit is necessary on Heron.

Optional, not added: Hashim et al., "Randomized compiling for scalable quantum computing on a noisy superconducting quantum processor," PRX 11, 041039 (2021). It is relevant to b29, but I did not check its Crossref record in this session, so verify it before use.
