# TwinQ: twinned dynamical decoupling in Trotterized Ising circuits on IBM Heron

Data, transpiled circuits and analysis code for the article

> U. P. Singh, B. Kumari, E. A. Siddiqui and R. Jain, "Twinned Dynamical Decoupling in Active
> Trotterized Ising Circuits on IBM Heron Processors: Compilation, Observable-Dependent Effects,
> and the Limits of Higher-Order Sequences."

Archived on Zenodo: release v1.1-tqe [doi:10.5281/zenodo.24614904](https://doi.org/10.5281/zenodo.24614904); all versions [doi:10.5281/zenodo.24454818](https://doi.org/10.5281/zenodo.24454818).

## Layout

| Folder | Contents |
|---|---|
| `twin/` | Primary characterization runs 1–3 and the discrete-basis run on ibm_fez (generating scripts, transpiled circuits as QPY, ideal references, manifests, schedule checks, results), and the classical simulation layers (GPU scripts, logs, results) |
| `twinq/` | Later hardware executions: run 4, Rep05–Rep06 and Rep09–Rep10 (interleaved mechanism diagnostics, T6), Rep11–Rep13 (protected-twin tests), Rep14–Rep21 (error injection, optimization level 0, six-qubit chains, detuning and Ramsey), with their generating scripts, analysis scripts and the pre-specified tests (`prediction_tests.csv`) |
| `analysis/` | Offline analysis scripts `a1`–`a17`; none of them connects to IBM Quantum |
| `outputs/` | Outputs of the analysis scripts (CSV, TXT, LaTeX tables) |
| `manuscript/` | LaTeX sources of the article and supplement, figures (`media/`) and author photos (`figures/`) |

## Reproducing the tables and figures

```
pip install -r requirements.txt
python3 analysis/a14_figures2to5_table4.py      # Table IV and Figs. 2-5 from runs 1-3
python3 analysis/a16_energy_cancellation.py     # Table VIII (energy sector cancellation)
python3 analysis/a15_preregistration_record.py  # dated record of the pre-specified tests (needs the git history)
```

The mapping from every main-text table and figure to its script is given in the Data and Code
Availability section of the article (Table XI). Hardware execution used Python 3.12.3, Qiskit 2.5.0,
qiskit-ibm-runtime 0.49.0 and mthree 3.0.0; the classical simulations used qiskit-aer-gpu 0.17.2.

## Pre-specified tests

For Rep11–Rep21 the test statements and pass thresholds were committed to this repository before
each provider job was created. `analysis/a15_preregistration_record.py` checks this from the commit
history and the provider job times, and writes `outputs/preregistration_record.csv`.

## Credentials

No IBM Quantum credentials are stored here. The hardware scripts read them from the environment
variables `IBM_QUANTUM_TOKEN` and `IBM_QUANTUM_INSTANCE` or from a private file outside the repository.

## License

Code and data: CC BY 4.0 (as on the Zenodo record).
