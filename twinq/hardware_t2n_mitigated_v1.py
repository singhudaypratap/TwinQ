#!/usr/bin/env python3
"""
hardware_t2n_mitigated_v1.py

Does the compiled-window effect survive (i) standard gates instead of fractional gates and
(ii) Runtime error mitigation? Four-qubit chain, same Trotterized Ising model and 800-ns windows,
but the backend is used WITHOUT fractional gates (RZZ -> CZ + 1q gates, DD pulses -> X gates with
virtual-Z frames), which allows gate twirling and zero-noise extrapolation.

The same prepared circuits are run twice (separate jobs):
  --mode raw : EstimatorV2 resilience_level 0, no twirling (unmitigated reference)
  --mode zne : EstimatorV2 resilience_level 2 (TREX measurement mitigation + gate twirling + ZNE
               by gate folding, Runtime defaults), Runtime DD off
Conditions: bare | xy4 compiled | t4 compiled | t4 PROTECTED | t8 compiled | t8 PROTECTED,
steps 4, 8, 12, 16, 20 (shorter than the fractional runs because every RZZ costs two CZ).
'protected' = after transpilation every X pulse inside a window is replaced by rz(phi) x rz(-phi)
with the designed phase (pulse count and delays unchanged). Each window is audited: compiled T4/T8
must be identity but not self-inverting under a common pulse-area error, protected windows
self-inverting.

Pass conditions (written to the predictions file by --prepare; commit before --submit):
  M1  raw:  Mz_RMSE(t4 compiled) - Mz_RMSE(xy4 compiled) >= 0.05   (standard-gate compilation)
  M2  zne:  Mz_RMSE(t4 compiled) - Mz_RMSE(xy4 compiled) >= 0.05   (survives mitigation)
  M3  zne:  |Mz_RMSE(t4 protected) - Mz_RMSE(xy4 compiled)| <= 0.03
  M4  zne:  Mz_RMSE(t8 compiled) - Mz_RMSE(t8 protected) >= 0.05

USAGE (from twinq/):
  python hardware_t2n_mitigated_v1.py --prepare --replicate 23 --backend ibm_fez
  git add ... && git commit
  python hardware_t2n_mitigated_v1.py --submit --mode raw --replicate 23 --backend ibm_fez
  python hardware_t2n_mitigated_v1.py --submit --mode zne --replicate 23 --backend ibm_fez
  python hardware_t2n_mitigated_v1.py --recover <JOB_ID> --mode zne --replicate 23 --backend ibm_fez
  python hardware_t2n_mitigated_v1.py --prepare --fake-backend --replicate 98      # offline dry run
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
from pathlib import Path

import numpy as np

PROTOCOL = "mitigated_v1"
NQ = 4
STEPS = [4, 8, 12, 16, 20]
DEFAULT_SEED = 20261202
CONDITIONS = [
    {"method": "bare", "variant": "compiled", "delta": 0.0},
    {"method": "xy4", "variant": "compiled", "delta": 0.0},
    {"method": "t4", "variant": "compiled", "delta": 0.0},
    {"method": "t4", "variant": "protected", "delta": 0.0},
    {"method": "t8", "variant": "compiled", "delta": 0.0},
    {"method": "t8", "variant": "protected", "delta": 0.0},
]
PREDICTIONS = {
    "M1": "raw: Mz_RMSE(t4 compiled) - Mz_RMSE(xy4 compiled) >= 0.05",
    "M2": "zne: Mz_RMSE(t4 compiled) - Mz_RMSE(xy4 compiled) >= 0.05",
    "M3": "zne: |Mz_RMSE(t4 protected) - Mz_RMSE(xy4 compiled)| <= 0.03",
    "M4": "zne: Mz_RMSE(t8 compiled) - Mz_RMSE(t8 protected) >= 0.05",
}

X = np.array([[0, 1], [1, 0]], complex)


def RX(t): return math.cos(t / 2) * np.eye(2) - 1j * math.sin(t / 2) * X
def RZ(t): return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])


def win_U(ops, eps):
    U = np.eye(2, dtype=complex)
    for n, a in ops:
        G = {"rz": lambda: RZ(a), "x": lambda: RX(math.pi * (1 + eps)),
             "sx": lambda: RX(math.pi / 2 * (1 + eps)), "rx": lambda: RX(a * (1 + eps))}[n]()
        U = G @ U
    return U


def dev(U):
    tr = np.trace(U); ph = tr / abs(tr) if abs(tr) > 1e-12 else 1
    return float(np.linalg.norm(U / ph - np.eye(2)))


def load(path, name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def setup(args):
    here = Path(__file__).resolve().parent
    M = load(here / "hardware_rq1_rq2_fractional_v2.py", "drv")
    PT = load(here / "hardware_t2n_protected_twin_v1.py", "pt")
    W = load(here / "hardware_t2n_width_v1.py", "w")
    M.NQ = NQ; PT.NQ = NQ
    W.STEPS = STEPS
    return M, PT, W


def names(backend, rep, shots, mode=None):
    tag = f"rep{rep}_{backend}_{shots}shots_{PROTOCOL}"
    d = {k: Path(f"hardware_t2n_{tag}_{v}") for k, v in {
        "manifest": "manifest.json", "qpy": "circuits.qpy", "target_ref": "target_ideal_reference.json",
        "window_audit": "window_audit.csv", "order": "interleave_order.json",
        "predictions": "PREDICTIONS.json", "calibration": "calibration_snapshot.json"}.items()}
    if mode:
        for k, v in {"result_csv": "results.csv", "result_json": "results.json", "job_id": "job_id.txt",
                     "audit": "audit.txt"}.items():
            d[k] = Path(f"hardware_t2n_{tag}_{mode}_{v}")
    return d


def get_backend(args, M, PT):
    if args.fake_backend:
        import qiskit_ibm_runtime.fake_provider as fp
        print(f"*** FAKE BACKEND {args.fake_name} (offline dry run) ***")
        return getattr(fp, args.fake_name)(), None
    tok, inst = PT.load_credentials(args, M)
    from qiskit_ibm_runtime import QiskitRuntimeService
    svc = QiskitRuntimeService(channel="ibm_quantum_platform", token=tok, instance=inst)
    return svc.backend(args.backend, use_fractional_gates=False), svc


def window_ops(circ, chain):
    out, cur, nb = [], None, 0
    for it in circ.data:
        nm = it.operation.name
        if nm == "barrier":
            nb += 1
            if nb % 2 == 1:
                cur = {p: [] for p in chain}
            else:
                out.append(cur); cur = None
            continue
        if cur is None:
            continue
        q = circ.find_bit(it.qubits[0]).index
        if q in cur and nm != "delay":
            if nm not in ("x", "sx", "rz", "rx"):
                raise RuntimeError(f"{circ.name}: unexpected {nm} in window")
            cur[q].append((nm, float(it.operation.params[0]) if it.operation.params else 0.0))
    return out


def protect(isa, chain, phases):
    new = isa.copy_empty_like()
    nb, k = 0, {p: 0 for p in chain}
    for it in isa.data:
        nm = it.operation.name
        q = [isa.find_bit(x).index for x in it.qubits]
        if nm == "barrier":
            nb += 1
            if nb % 2 == 1:
                k = {p: 0 for p in chain}
            elif any(v != len(phases) for v in k.values()):
                raise RuntimeError(f"{isa.name}: pulse count mismatch {k}")
            new.append(it.operation, it.qubits, it.clbits); continue
        if nb % 2 == 1 and q and q[0] in k and nm in ("x", "rz", "sx", "rx"):
            if nm == "rz":
                continue
            if nm != "x":
                raise RuntimeError(f"{isa.name}: window pulse is {nm}, expected x")
            phi = phases[k[q[0]]]; qb = it.qubits[0]
            if abs(phi) > 1e-12: new.rz(phi, qb)
            new.x(qb)
            if abs(phi) > 1e-12: new.rz(-phi, qb)
            k[q[0]] += 1; continue
        new.append(it.operation, it.qubits, it.clbits)
    return new


def x_duration_dt(backend, chain):
    t = backend.target
    return int(round(max(t["x"][(q,)].duration for q in chain) / t.dt))


def prepare(args):
    M, PT, W = setup(args)
    backend, _ = get_backend(args, M, PT)
    from qiskit import QuantumCircuit, qpy
    from qiskit.transpiler import generate_preset_pass_manager
    chain = [int(x) for x in args.chain.split(",")] if args.chain else W.best_chain(backend, NQ)[0]
    xdt = x_duration_dt(backend, chain)
    step_c = M.build_trotter_step()
    pm = generate_preset_pass_manager(optimization_level=1, backend=backend, initial_layout=chain,
                                      scheduling_method="alap", seed_transpiler=M.SEED_TRANSPILER)
    rng = random.Random(args.seed)
    order, circuits, audit, idx = [], [], [], 0
    for step in STEPS:
        local = [dict(c) for c in CONDITIONS]; rng.shuffle(local); order.append({"step": step, "conditions": local})
        for cond in local:
            m, var = cond["method"], cond["variant"]
            qc = QuantumCircuit(NQ, name=f"m_{m}_{var}_k{step}")
            for _ in range(step):
                qc.compose(step_c, qubits=range(NQ), inplace=True)
                if m == "bare":
                    M.append_bare_window(qc, backend)
                else:
                    M.append_dd_window(qc, backend, xdt, m, 0.0)
            qc.metadata = {**cond, "kind": "main", "step": step, "time": step * 0.25}
            isa = pm.run(qc); isa.metadata = dict(qc.metadata)
            if var == "protected":
                isa2 = PT.reschedule(protect(isa, chain, M.dd_phases(m)), backend, isa.layout)
                isa2.metadata = dict(qc.metadata); isa = isa2
            wins = M.verify_schedule(isa, backend)
            err = max(abs(float(w["error_ns"])) for w in wins)
            if len(wins) != step or err > 6.0:
                raise RuntimeError(f"{isa.name}: schedule check failed")
            for wi, wv in enumerate(window_ops(isa, chain)):
                ops0 = wv[chain[0]]
                for p in chain:
                    if wv[p] != ops0:
                        raise RuntimeError(f"{isa.name}: windows differ between qubits")
                d0, d5 = dev(win_U(ops0, 0)), dev(win_U(ops0, 0.05))
                if m != "bare" and d0 > 1e-9:
                    raise RuntimeError(f"{isa.name}: window not identity")
                if var == "protected" and d5 > 1e-9:
                    raise RuntimeError(f"{isa.name}: protected window not self-inverting")
                if wi == 0:
                    audit.append({"circuit": isa.name, "condition": PT.ckey(cond),
                                  "ops_q0": " ".join(f"{n}({a / math.pi:+.3f}pi)" if n == "rz" else n for n, a in ops0),
                                  "dev_ideal": d0, "dev_eps0p05": d5, "self_inverting": d5 < 1e-9})
            isa.metadata.update({"interleave_index": idx, "physical_chain": chain,
                                 "transpiled_ops": dict(isa.count_ops())})
            circuits.append(isa); idx += 1
    nm = names(backend.name, args.replicate, args.shots)
    with nm["qpy"].open("wb") as f:
        qpy.dump(circuits, f)
    with nm["window_audit"].open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit[0])); w.writeheader(); w.writerows(audit)
    W.NQ = NQ
    PT.dump(nm["target_ref"], W.ideal_reference(M, NQ))
    PT.dump(nm["order"], order)
    PT.dump(nm["predictions"], {"protocol": PROTOCOL, "written_utc": PT.utc_now(),
                                "rule": "commit before --submit", "predictions": PREDICTIONS})
    man = {"experiment": "T2n compiled-window effect with standard gates and Runtime mitigation",
           "protocol_version": PROTOCOL, "backend": backend.name, "fake_backend": bool(args.fake_backend),
           "physical_chain": chain, "x_duration_dt": xdt, "steps": STEPS, "conditions": CONDITIONS,
           "n_total": len(circuits), "interleave_seed": args.seed, "shots": args.shots,
           "provenance": {"prepared_utc": PT.utc_now(), "script_sha256": PT.sha256_file(Path(__file__).resolve()),
                          "qpy_sha256": PT.sha256_file(nm["qpy"]),
                          "predictions_sha256": PT.sha256_file(nm["predictions"])}}
    PT.dump(nm["manifest"], man)
    print("=" * 78)
    print(f"MITIGATED-ARM PREPARATION  backend {backend.name}  chain {chain}  X {xdt} dt  circuits {len(circuits)}")
    seen = set()
    for r in audit:
        if r["condition"] not in seen:
            seen.add(r["condition"])
            print(f"  {r['condition']:30s} self-inv={str(r['self_inverting']):5s} dev={r['dev_eps0p05']:.3f}  {r['ops_q0']}")
    print("Commit", nm["predictions"], "before --submit")
    print("=" * 78)


def submit(args, recover_id=None):
    M, PT, W = setup(args)
    nm = names(args.backend, args.replicate, args.shots, args.mode)
    man = json.loads(nm["manifest"].read_text())
    if man.get("fake_backend"):
        raise RuntimeError("prepared on a fake backend")
    if hashlib.sha256(nm["qpy"].read_bytes()).hexdigest() != man["provenance"]["qpy_sha256"]:
        raise RuntimeError("QPY changed")
    if hashlib.sha256(nm["predictions"].read_bytes()).hexdigest() != man["provenance"]["predictions_sha256"]:
        raise RuntimeError("predictions changed")
    from qiskit import qpy
    with nm["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))
    backend, svc = get_backend(args, M, PT)
    W.NQ = NQ
    pubs, obsn = W.make_pubs(circuits, NQ)
    # Runtime ran out of memory with all 30 PUBs in one resilience-level-2 job (error 1336), so
    # every mode is executed as chunks of --chunk PUBs (one job each); results are concatenated
    # in the original PUB order. Options are unchanged.
    chunks = [list(range(i, min(i + args.chunk, len(pubs)))) for i in range(0, len(pubs), args.chunk)]
    if recover_id:
        ids = [x for x in recover_id.split(",") if x]
        if len(ids) != len(chunks):
            raise SystemExit(f"--recover needs {len(chunks)} comma-separated job ids (chunk {args.chunk})")
        jobs = [svc.job(x) for x in ids]
    else:
        from qiskit_ibm_runtime import EstimatorV2
        est = EstimatorV2(mode=backend)
        est.options.default_shots = args.shots
        est.options.dynamical_decoupling.enable = False
        if args.mode == "raw":
            est.options.resilience_level = 0
            est.options.twirling.enable_gates = False
            est.options.twirling.enable_measure = False
        else:
            est.options.resilience_level = 2
        jobs = []
        for ch in chunks:
            j = est.run([pubs[i] for i in ch]); jobs.append(j)
            print(f"chunk PUBs {ch[0]}-{ch[-1]}: JOB ID {j.job_id()}", flush=True)
        nm["job_id"].write_text(",".join(j.job_id() for j in jobs) + "\n")
        print(f"Submitted {len(pubs)} PUBs in {len(jobs)} jobs, mode {args.mode}; waiting ...", flush=True)
    results = []
    for j in jobs:
        results += list(j.result())

    class _Combined:
        def __init__(self, js): self.js = js
        def status(self): return ",".join(str(j.status()) for j in self.js)
        def usage(self): return [j.usage() for j in self.js]
        def metrics(self): return [j.metrics() for j in self.js]

    W.write_results(PT, nm, man, circuits, obsn, results, _Combined(jobs), man["backend"],
                    ",".join(j.job_id() for j in jobs))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prepare", action="store_true")
    g.add_argument("--submit", action="store_true")
    g.add_argument("--recover", metavar="JOB_ID")
    ap.add_argument("--mode", choices=["raw", "zne"], default=None)
    ap.add_argument("--chunk", type=int, default=6, help="PUBs per Runtime job (6 = one trajectory step)")
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--chain", default=None)
    ap.add_argument("--fake-backend", action="store_true")
    ap.add_argument("--fake-name", default="FakeFez")
    ap.add_argument("--env-file", default="~/.twinq_ibm.env")
    args = ap.parse_args()
    if args.seed is None:
        args.seed = DEFAULT_SEED + int(args.replicate)
    if args.fake_backend:
        import qiskit_ibm_runtime.fake_provider as fp
        args.backend = getattr(fp, args.fake_name)().name
    if args.prepare:
        prepare(args)
    else:
        if args.mode is None:
            raise SystemExit("--mode raw|zne is required with --submit/--recover")
        submit(args, recover_id=args.recover)


if __name__ == "__main__":
    main()
