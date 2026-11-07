#!/usr/bin/env python3
"""Fill the IEEE Access response-to-reviewers template with the point-by-point
responses in responses.py. usage: make_response_docx.py <template.docx> <out.docx>"""
import sys, re, copy
from pathlib import Path
import docx
from docx.shared import Pt, RGBColor
sys.path.insert(0, str(Path(__file__).parent))
from responses import R

def pretty(t):
    t = t.replace("+/-", "±").replace("2^4", "2⁴").replace("Delta E", "ΔE").replace("1e-14", "10⁻¹⁴")
    t = t.replace("3e-15", "3×10⁻¹⁵").replace("7.0e-4", "7.0×10⁻⁴").replace("1.5e-5", "1.5×10⁻⁵").replace("7e-14", "7×10⁻¹⁴")
    t = re.sub(r"(\d) us\b", r"\1 µs", t)
    t = re.sub(r"\bphi_\{k\+n\}", "φ_{k+n}", t); t = re.sub(r"\bphi_\{n\+1-k\}", "φ_{n+1−k}", t)
    t = re.sub(r"\bphi_k\b", "φ_k", t); t = re.sub(r"\bphi\b", "φ", t); t = re.sub(r"\bR_\{phi\+pi\}", "R_{φ+π}", t)
    t = re.sub(r"\bR_phi\b", "R_φ", t)
    t = re.sub(r"\btheta\b", "θ", t); t = re.sub(r"\bdelta\b", "δ", t); t = re.sub(r"\beps\b", "ε", t)
    t = re.sub(r"\bpi\b", "π", t); t = t.replace("RX(4 π ε)", "RX(4πε)")
    t = t.replace("hx = 1", "hₓ = 1")
    return t

doc = docx.Document(sys.argv[1])
P = doc.paragraphs
def set_text(p, runs):
    for r in p.runs[1:]: r._element.getparent().remove(r._element)
    first = p.runs[0] if p.runs else p.add_run("")
    first.text = ""
    for i, (txt, bold, color) in enumerate(runs):
        r = first if i == 0 else p.add_run()
        r.text = txt; r.bold = bold; r.font.name = "Calibri"; r.font.size = Pt(11)
        if color: r.font.color.rgb = color
set_text(P[0], [("Original Manuscript ID: ", True, None), ("Access-2026-49798", False, None)])
set_text(P[1], [("Original Article Title: ", True, None), ("“Twinned Dynamical Decoupling in an Active Trotterized Ising Circuit on an IBM Heron Processor: Observable-Dependent Effects, Rotation-Angle Sensitivity, and the Limits of Higher-Order Sequences”", False, None)])
set_text(P[15], [("Uday Pratap Singh et al.", False, None)])
# extra paragraph after P[11]: summary of the revision
summary = ("Summary of the main changes. (1) We audited the archived transpiled circuits and found that exact-π simplification removes the "
  "twin pulse-area robustness of T4 at δ = 0 and also of the executed T8, while XY4 and all fractional-angle T4 remain self-inverting (new Section 4.6, Table 1a). "
  "(2) This compiled property predicts the result that reproduces in all eight executions of the eight-condition batch: the magnetization and pair-correlation errors "
  "(new Section 5.13, Table 20a); a simulation of the archived circuits reproduces it and predicts the intermediate position of T6 (Section 5.15). (3) An exact Pauli-sector decomposition shows that low energy RMSE can "
  "arise from cancellation between Hamiltonian sectors (Section 5.14), and the energy claims have been withdrawn as general statements. (4) We added a derivation of the T2n cancellation, "
  "a table of executed angles, a fairness/exposure table, an evidence-level table, explicit statistical assumptions and consistent uncertainty labels, and restricted all conclusions "
  "to the tested circuit, backend and protocol. (5) All data and scripts, including the new analyses, are in a public repository; missing files are listed. "
  "Two transcription errors found while re-deriving the tables from the archive (Table 20, Rep09 Bare row; a sentence on T6) are corrected. One new, pre-registered hardware experiment was performed for this revision, in two executions on ibm_fez (Rep11 and Rep12, 219 s each) and a reduced repeat on a second device, ibm_marrakesh (Rep13, 85 s), followed by two further experiments (Rep14, Rep15). On ibm_fez both executions gave the same outcome: restoring the designed twin structure removed the Z-type excess of T4 and T8, pulse trains measured the uncancelled pulse-area error, and a full readout calibration excluded correlated readout error as a cause (new Section 5.16); on ibm_marrakesh the magnetization result and the energy reversal were reproduced, while the pair-correlation excess was not (new Section 5.17). Two further pre-registered jobs on ibm_fez (153 s and 91 s) showed that a deliberately injected pulse-area error behaves like the compiled one and is cancelled by twin windows, that transpiling at optimization level 0 protects T4 and T8, that the result holds on a six-qubit chain (new Section 5.18), and that the execution dependence of the energy follows kHz-level qubit-frequency offsets measured by Ramsey (new Section 5.19). Six final executions on both devices (new Section 5.20) replicated every new test and filled the remaining gaps (T6 and T8 on six qubits, T8 with injected error, the pair-correlation behaviour of ibm_marrakesh, and the detuning zero-crossing test); all outcomes, including eight failed and two inconclusive pre-registered tests out of 76, are reported. Remaining open points are labelled as hypotheses together with the required test. We also added a transpiler audit across eight device targets, three chains and 6- and 8-qubit registers (Table 1b), a new Fig. 7, a justification of the four-qubit design (Section 4.1), and verified every reference online (five entries corrected). To reflect the main finding, the title now reads: “Twinned Dynamical Decoupling in an Active Trotterized Ising Circuit on an IBM Heron Processor: Compilation, Observable-Dependent Effects, and the Limits of Higher-Order Sequences”.")
new_p = copy.deepcopy(P[11]._element); P[11]._element.addnext(new_p)
sp = docx.text.paragraph.Paragraph(new_p, P[11]._parent); set_text(sp, [(summary, False, None)])
# remove template concern block (from 'Reviewer#1, Concern # 1' to end)
body = doc.element.body
P = doc.paragraphs
start = next(i for i, p in enumerate(P) if p.text.startswith("Reviewer#1, Concern"))
for p in P[start - 2:]:
    p._element.getparent().remove(p._element)
GREEN = RGBColor(0x00, 0x80, 0x00)
def para(runs):
    p = doc.add_paragraph(); set_text(p, runs); return p
for rv, n, c, r, a in R:
    para([(f"Reviewer#{rv}, Concern # {n}: ", True, GREEN), (pretty(c), False, GREEN)])
    para([("Author response: ", True, None), (pretty(r), False, None)])
    para([("Author action: ", True, None), (pretty(a), False, None)])
    para([("", False, None)])
para([("References. ", True, None), ("No references were suggested by the reviewers. In response to Reviewer 1 (question 4, 'Partially') and Reviewer 2 (question 4, 'No'), we added the references that the revision relies on: Carr-Purcell and Meiboom-Gill echo trains; XY4 (Maudsley) and XY8 (Gullion); universally robust DD (Genov et al.) and the robust-DD review (Souza, Alvarez and Suter); average-Hamiltonian theory (Haeberlen and Waugh); virtual Z gates (McKay et al.); randomized compiling (Wallman and Emerson); DD for crosstalk suppression (Tripathi et al.); chromatic-number-based crosstalk suppression (Brown and Lidar, PRX Quantum 2025); context-aware compiling of DD (Seif et al., ISCA 2024); Trotterized Ising dynamics with DD on IBM hardware (Kim et al.); Trotter error theory (Childs et al.); correlated readout mitigation (Bravyi et al.); the bootstrap (Efron and Tibshirani); coherent errors and reported average fidelity (Sanders, Wallman and Sanders); iterative randomized benchmarking (Sheldon et al.); pre-registration (Nosek et al.); device-dependent ZZ coupling (Kandala et al.); and fluctuations of superconducting-qubit parameters (Klimov et al., PRL 2018; Carroll et al., npj Quantum Inf. 2022). Every reference was checked against publisher records, and only peer-reviewed or official sources are cited: the surface-code study is now cited in its published form (Nature Communications 17, 9201, 2026); two preprints with no verifiable published version (a dynamic-circuit error-mitigation study and a Grover-circuit study with T2n) were removed together with the sentences that relied on them; Qiskit is cited as the software release used (version 2.5.0); arXiv notes were removed from published entries; and the reference list is numbered in order of first citation (42 entries).", False, None)])
doc.save(sys.argv[2])
print("saved", sys.argv[2], "items", len(R))
