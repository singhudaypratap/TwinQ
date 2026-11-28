#!/usr/bin/env python3
"""
hardware_t2n_width_v1.py

Width test of the compiled-window effect (T2n study): an N-qubit chain (default N = 12),
same Trotterized Ising model, 800-ns windows and fractional gates as all earlier executions.

Questions (pass conditions fixed in the predictions file written by --prepare, which must be
committed to git BEFORE --submit):
  W1  compiled T4(delta=0) and compiled T8 raise the Mz RMSE above compiled XY4 at N = 12;
  W2  restoring the designed twin (protected) brings both back to the XY4 level;
  W3  the effect is not specific to T2n: compiled UR6 (Genov et al. 2017) is above its
      protected version, as the offline compiler audit (a18) predicts;
  W4  within-job repeatability: every condition is executed twice in the same job (blocks A, B,
      independently interleaved), so within-job and between-job variation can be separated.

One Runtime job (EstimatorV2, resilience 0, no twirling, no Runtime DD):
  A. 8 conditions x 5 trajectory points x 2 blocks = 80 circuits, interleaved by recorded seeds:
       bare | xy4 compiled | t4 compiled | t4 PROTECTED | t8 compiled | t8 PROTECTED
       | ur6 compiled | ur6 PROTECTED
     observables: X_i, Y_i, Z_i (i = 0..N-1) and Z_i Z_j for all pairs.
  B. pulse trains RX(pi)^K and twin (pi, pi, -pi, -pi)^(K/4), K = 0, 64, 128, on all N qubits.
  C. 4 readout-calibration circuits (all 0, all 1, 0101..., 1010...).

'Compiled' = the DD gates are written into the circuit and transpiled at optimization level 1
(what the earlier executions did); 'protected' = after transpilation the RX/RZ inside every window
are replaced by the designed pulse list rz(phi) rx(pi) rz(-phi) with the same pulse count and delays
(insertion after optimization, as a scheduling-stage DD pass would do). Every window is audited.

CREDENTIALS: IBM_QUANTUM_TOKEN / IBM_QUANTUM_INSTANCE in the environment or ~/.twinq_ibm.env.

USAGE (from the twinq/ folder that holds hardware_rq1_rq2_fractional_v2.py and
hardware_t2n_protected_twin_v1.py):
  python hardware_t2n_width_v1.py --prepare --replicate 22 --backend ibm_fez          # no QPU time
  git add ... && git commit                                                           # fixes predictions
  python hardware_t2n_width_v1.py --submit  --replicate 22 --backend ibm_fez          # ~2-4 min QPU
  python hardware_t2n_width_v1.py --recover <JOB_ID> --replicate 22 --backend ibm_fez
  python hardware_t2n_width_v1.py --prepare --fake-backend --replicate 99            # offline dry run
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import itertools
import json
import math
import random
from pathlib import Path

import numpy as np

PROTOCOL = "width_v1"
DEFAULT_SEED = 20261201
STEPS = [8, 16, 24, 32, 40]
EPS_TRAIN_N = [0, 64, 128]
CONDITIONS = [
    {"method": "bare", "variant": "compiled", "delta": 0.0},
    {"method": "xy4", "variant": "compiled", "delta": 0.0},
    {"method": "t4", "variant": "compiled", "delta": 0.0},
    {"method": "t4", "variant": "protected", "delta": 0.0},
    {"method": "t8", "variant": "compiled", "delta": 0.0},
    {"method": "t8", "variant": "protected", "delta": 0.0},
    {"method": "ur6", "variant": "compiled", "delta": 0.0},
    {"method": "ur6", "variant": "protected", "delta": 0.0},
]
BLOCKS = ("A", "B")

# Pass conditions, fixed before submission. RMSE = trajectory RMSE over the 5 steps of the
# chain-averaged observable against the ideal Trotter trajectory, raw (no readout correction),
# averaged over blocks A and B. Thresholds follow the four-qubit results (excess 0.15-0.22,
# protected within 0.03 of XY4) and the offline width simulation (a20: excess persists at N = 12,
# UR6 about one third of T4).
PREDICTIONS = {
    "W1a": "Mz_RMSE(t4 compiled) - Mz_RMSE(xy4 compiled) >= 0.05",
    "W1b": "Mz_RMSE(t8 compiled) - Mz_RMSE(xy4 compiled) >= 0.05",
    "W2a": "|Mz_RMSE(t4 protected) - Mz_RMSE(xy4 compiled)| <= 0.03",
    "W2b": "|Mz_RMSE(t8 protected) - Mz_RMSE(xy4 compiled)| <= 0.03",
    "W3":  "Mz_RMSE(ur6 compiled) - Mz_RMSE(ur6 protected) >= 0.02",
    "W4":  "descriptive: |block A - block B| per condition and observable, reported in full",
    "W5":  "pulse trains (readout-corrected |atan2(-<Y>,<Z>)|): the same-sign train rotates by more than "
           "0.1 rad at K = 64 or K = 128 on at least half of the qubits; the twin train rotates by less than "
           "0.1 rad at K = 128 on every qubit",
}


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ur_phases(n, phi2=0.0):
    m = n // 4 if n % 4 == 0 else (n - 2) // 4
    Phi = math.pi / m if n % 4 == 0 else 2 * m * math.pi / (2 * m + 1)
    return [((k - 1) * (k - 2) / 2 * Phi + (k - 1) * phi2) % (2 * math.pi) for k in range(1, n + 1)]


def setup(args):
    here = Path(__file__).resolve().parent
    M = load_module(here / args.driver, "t2n_driver")
    PT = load_module(here / args.protected, "t2n_protected")
    M.NQ = args.nq
    PT.NQ = args.nq
    orig = M.dd_phases

    def dd_phases(method):
        if method == "t6":
            return M.t2n_phases(3)
        if method == "ur6":
            return ur_phases(6)
        return orig(method)

    M.dd_phases = dd_phases
    return M, PT


def names(backend, rep, shots, nq):
    tag = f"rep{rep}_{backend}_{shots}shots_N{nq}_{PROTOCOL}"
    return {k: Path(f"hardware_t2n_{tag}_{v}") for k, v in {
        "manifest": "manifest.json", "qpy": "circuits.qpy", "target_ref": "target_ideal_reference.json",
        "schedule": "schedule_check.csv", "window_audit": "window_audit.csv",
        "order": "interleave_order.json", "calibration": "calibration_snapshot.json",
        "predictions": "PREDICTIONS.json", "result_csv": "results.csv", "result_json": "results.json",
        "job_id": "job_id.txt", "audit": "audit.txt"}.items()}


# ---------------------------------------------------------------------------- chain choice
def best_chain(backend, n, max_paths=200000):
    """Lowest summed error over connected paths of length n (readout + 1q + 2q along the path)."""
    t = backend.target
    two = "rzz" if "rzz" in t.operation_names else "cz"
    adj, e2 = {}, {}
    for (a, b), p in t[two].items():
        if p is None or p.error is None:
            continue
        adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
        e2[tuple(sorted((a, b)))] = min(e2.get(tuple(sorted((a, b))), 1), p.error)

    def qerr(q):
        e = 0.0
        for g in ("measure", "sx"):
            try:
                pr = t[g][(q,)]
                e += pr.error if pr and pr.error is not None else 0.05
            except KeyError:
                e += 0.05
        return e

    qe = {q: qerr(q) for q in adj}
    best, count = (math.inf, None), 0

    def dfs(path, cost):
        nonlocal best, count
        count += 1
        if count > max_paths or cost >= best[0]:
            return
        if len(path) == n:
            best = (cost, list(path)); return
        for nb in sorted(adj[path[-1]], key=lambda x: qe[x]):
            if nb not in path:
                path.append(nb)
                dfs(path, cost + qe[nb] + e2[tuple(sorted((path[-2], nb)))])
                path.pop()

    for s in sorted(adj, key=lambda x: qe[x]):
        dfs([s], qe[s])
    if best[1] is None:
        raise RuntimeError("no chain found")
    return best[1], best[0]


# ---------------------------------------------------------------------------- observables
def catalog(n):
    lab = lambda d: "".join(d.get(n - 1 - i, "I") for i in range(n))
    L, N = [], []
    for P in "XYZ":
        for i in range(n):
            L.append(lab({i: P})); N.append(f"{P}_{i}")
    for i, j in itertools.combinations(range(n), 2):
        L.append(lab({i: "Z", j: "Z"})); N.append(f"ZZ_{i}_{j}")
    return L, N


def readout_catalog(n):
    lab = lambda d: "".join(d.get(n - 1 - i, "I") for i in range(n))
    L, N = [], []
    for i in range(n):
        L.append(lab({i: "Z"})); N.append(f"Z_{i}")
    for i in range(n - 1):
        L.append(lab({i: "Z", i + 1: "Z"})); N.append(f"ZZ_{i}_{i + 1}")
    return L, N


def ideal_reference(M, n):
    from qiskit.quantum_info import SparsePauliOp, Statevector
    step = M.build_trotter_step()
    L, N = catalog(n)
    ops = [SparsePauliOp.from_list([(l, 1.0)]) for l in L]
    st = Statevector.from_label("0" * n)
    out = {}
    for s in range(1, max(STEPS) + 1):
        st = st.evolve(step)
        if s in STEPS:
            out[str(s)] = {"step": s, "time": s * M.DT,
                           "observables": {nm: float(np.real(st.expectation_value(o))) for nm, o in zip(N, ops)}}
    return out


# ---------------------------------------------------------------------------- circuits
def interleave(seed):
    blocks = []
    for bi, b in enumerate(BLOCKS):
        rng = random.Random(seed + 1000 * bi)
        for step in STEPS:
            local = [dict(c, block=b) for c in CONDITIONS]
            rng.shuffle(local)
            blocks.append({"block": b, "step": step, "conditions": local})
    return blocks


def build_main(M, PT, backend, chain, rx_dt, blocks, n):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    step_circuit = M.build_trotter_step()
    pm = generate_preset_pass_manager(optimization_level=M.OPTIMIZATION_LEVEL, backend=backend,
                                      initial_layout=chain, scheduling_method="alap",
                                      seed_transpiler=M.SEED_TRANSPILER)
    circuits, sched, audit, idx = [], [], [], 0
    cache = {}
    for blk in blocks:
        step = blk["step"]
        for cond in blk["conditions"]:
            m, var, d = cond["method"], cond["variant"], float(cond["delta"])
            key = (m, var, step)
            if key not in cache:
                qc = QuantumCircuit(n, name=f"w_{m}_{var}_k{step}")
                for _ in range(step):
                    qc.compose(step_circuit, qubits=range(n), inplace=True)
                    if m == "bare":
                        M.append_bare_window(qc, backend)
                    else:
                        M.append_dd_window(qc, backend, rx_dt, m, d)
                qc.metadata = {**cond, "kind": "main", "step": step, "time": step * 0.25}
                isa = pm.run(qc)
                isa.metadata = dict(qc.metadata)
                base = isa
                if var == "protected":
                    sub = PT.substitute_windows(isa, chain, M.dd_phases(m), d)
                    isa = PT.reschedule(sub, backend, base.layout)
                    if PT.outside_window_signature(isa) != PT.outside_window_signature(base):
                        raise RuntimeError(f"{isa.name}: gates outside the windows changed")
                wins = M.verify_schedule(isa, backend)
                err = max(abs(float(w["error_ns"])) for w in wins)
                if len(wins) != step or err > 6.0:
                    raise RuntimeError(f"{isa.name}: schedule check failed ({len(wins)}, {err})")
                acond = cond
                if var == "protected" and m == "ur6":
                    # UR6 is robust to third order, not self-inverting: audit the ideal identity and
                    # check that the executed pulse list is exactly the designed one.
                    acond = dict(cond, variant="designed_ur")
                    want = [("rx", math.pi)] * 6
                    for win in PT.window_op_lists(isa, chain):
                        for p_ in chain:
                            rx_ = [(nme, a_) for nme, a_ in win[p_]["ops"] if nme == "rx"]
                            if [round(a_, 9) for _, a_ in rx_] != [round(math.pi, 9)] * 6:
                                raise RuntimeError(f"{isa.name}: UR6 pulses altered")
                arows = PT.audit_circuit(isa, chain, acond, base if var == "protected" else None)
                cache[key] = (isa, wins, err, arows)
            isa0, wins, err, arows = cache[key]
            isa = isa0.copy(name=f"w_{m}_{var}_k{step}_{cond['block']}")
            isa.metadata = {**cond, "kind": "main", "step": step, "time": step * 0.25,
                            "interleave_index": idx, "physical_chain": list(chain),
                            "transpiled_depth": int(isa0.depth()), "max_window_error_ns": err}
            circuits.append(isa)
            if cond["block"] == "A":
                audit += arows
                sched += [{"circuit_name": isa.name, "condition": PT.ckey(cond), "step": step, **w} for w in wins]
            idx += 1
    return circuits, sched, audit


def build_eps_trains(backend, chain, n):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=0, backend=backend, initial_layout=chain)
    out = []
    for fam in ("same", "twin"):
        for K in EPS_TRAIN_N:
            qc = QuantumCircuit(n, name=f"eps_{fam}_K{K}")
            signs = [1] * K if fam == "same" else [1, 1, -1, -1] * (K // 4)
            for s in signs:
                for q in range(n):
                    qc.rx(s * math.pi, q)
                qc.barrier(*range(n))
            qc.metadata = {"kind": "eps", "method": f"eps_{fam}", "variant": "train", "delta": 0.0,
                           "step": K, "block": "", "physical_chain": list(chain)}
            isa = pm.run(qc)
            isa.metadata = dict(qc.metadata)
            for q in chain:
                got = [round(float(it.operation.params[0]) / math.pi, 9) for it in isa.data
                       if it.operation.name == "rx" and isa.find_bit(it.qubits[0]).index == q]
                if got != [float(s) for s in signs]:
                    raise RuntimeError(f"{isa.name}: pulse train altered on q{q}")
            out.append(isa)
    return out


def build_readout(backend, chain, n):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=0, backend=backend, initial_layout=chain)
    pats = {"all0": [0] * n, "all1": [1] * n, "alt01": [i % 2 for i in range(n)],
            "alt10": [(i + 1) % 2 for i in range(n)]}
    out = []
    for nm, bits in pats.items():
        qc = QuantumCircuit(n, name=f"ro_{nm}")
        for q, b in enumerate(bits):
            if b:
                qc.x(q)
        qc.metadata = {"kind": "readout", "method": "readout", "variant": nm, "delta": 0.0, "step": 0,
                       "block": "", "prepared_bits_q0_first": "".join(map(str, bits)),
                       "physical_chain": list(chain)}
        isa = pm.run(qc)
        isa.metadata = dict(qc.metadata)
        out.append(isa)
    return out


def make_pubs(circuits, n):
    from qiskit.quantum_info import SparsePauliOp
    L, N = catalog(n)
    RL, RN = readout_catalog(n)
    pubs, obsn = [], []
    for qc in circuits:
        labs, nms = (RL, RN) if qc.metadata["kind"] == "readout" else (L, N)
        pubs.append((qc, [SparsePauliOp.from_list([(l, 1.0)]).apply_layout(qc.layout) for l in labs]))
        obsn.append(nms)
    return pubs, obsn


# ---------------------------------------------------------------------------- prepare/submit
def prepare(args):
    M, PT = setup(args)
    backend, _ = PT.get_backend(args, M)
    if not args.fake_backend and not backend.status().operational:
        raise RuntimeError(f"{args.backend} is not operational")
    if args.chain:
        chain = PT.choose_chain(args, M, backend)
        score = None
    else:
        chain, score = best_chain(backend, args.nq)
    rx_s, rx_dt = M.get_rx_duration(backend, chain)
    blocks = interleave(args.seed)
    main, sched, audit = build_main(M, PT, backend, chain, rx_dt, blocks, args.nq)
    eps = build_eps_trains(backend, chain, args.nq)
    ro = build_readout(backend, chain, args.nq)
    circuits = main + eps + ro
    nm = names(backend.name, args.replicate, args.shots, args.nq)
    from qiskit import qpy
    with nm["qpy"].open("wb") as f:
        qpy.dump(circuits, f)
    for path, rows in ((nm["schedule"], sched), (nm["window_audit"], audit)):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    PT.dump(nm["target_ref"], ideal_reference(M, args.nq))
    PT.dump(nm["order"], blocks)
    PT.dump(nm["predictions"], {"protocol": PROTOCOL, "written_utc": PT.utc_now(),
                                "rule": "commit this file to git before --submit; the commit time must precede the job creation time",
                                "predictions": PREDICTIONS})
    if not args.fake_backend:
        try:
            P = load_module(Path(__file__).resolve().parent / "hardware_t2n_mechanism_diag_v3.py", "pipe")
            PT.dump(nm["calibration"], P.calibration_snapshot(backend))
        except Exception as exc:
            PT.dump(nm["calibration"], {"error": repr(exc)})
    max_err = max(abs(float(r["error_ns"])) for r in sched)
    man = {"experiment": "T2n width test of the compiled-window effect", "protocol_version": PROTOCOL,
           "backend": backend.name, "fake_backend": bool(args.fake_backend), "nq": args.nq,
           "physical_chain": [int(x) for x in chain], "chain_error_score": score, "rx_duration_dt": int(rx_dt),
           "trajectory_steps": STEPS, "conditions": CONDITIONS, "blocks": list(BLOCKS),
           "eps_train_K": EPS_TRAIN_N, "n_main": len(main), "n_eps": len(eps), "n_readout": len(ro),
           "n_total": len(circuits), "interleave_seed": int(args.seed),
           "runtime": {"shots": int(args.shots), "resilience_level": 0, "runtime_dd": False,
                       "twirling_gates": False, "twirling_measurement": False},
           "validation": {"windows_checked": len(sched), "max_window_error_ns": max_err},
           "provenance": {"prepared_utc": PT.utc_now(),
                          "script_sha256": PT.sha256_file(Path(__file__).resolve()),
                          "driver_sha256": PT.sha256_file(Path(__file__).resolve().parent / args.driver),
                          "protected_sha256": PT.sha256_file(Path(__file__).resolve().parent / args.protected),
                          "predictions_sha256": PT.sha256_file(nm["predictions"]),
                          "qpy_sha256": PT.sha256_file(nm["qpy"])},
           "qpu_submission": False}
    PT.dump(nm["manifest"], man)
    print("=" * 78)
    print(f"WIDTH TEST PREPARATION (no QPU job)  backend {backend.name}  N={args.nq}  chain {chain}")
    print(f"Circuits: main {len(main)} + eps {len(eps)} + readout {len(ro)} = {len(circuits)}; "
          f"windows checked {len(sched)}, max window error {max_err:.3g} ns")
    seen = set()
    for r in audit:
        if r["condition"] not in seen:
            seen.add(r["condition"])
            print(f"  {r['condition']:30s} self-inverting={str(r['self_inverting']):5s} "
                  f"dev(eps=0.05)={r['dev_eps0p05']:.3f}  {r['ops_q0']}")
    print("Predictions written to", nm["predictions"], "-> commit to git BEFORE --submit")
    print("=" * 78)


def load_prepared(nm):
    from qiskit import qpy
    man = json.loads(nm["manifest"].read_text())
    if man.get("fake_backend"):
        raise RuntimeError("prepared on a FAKE backend; re-run --prepare without --fake-backend")
    import hashlib
    if hashlib.sha256(nm["qpy"].read_bytes()).hexdigest() != man["provenance"]["qpy_sha256"]:
        raise RuntimeError("QPY SHA-256 mismatch")
    if hashlib.sha256(nm["predictions"].read_bytes()).hexdigest() != man["provenance"]["predictions_sha256"]:
        raise RuntimeError("predictions file changed after preparation")
    with nm["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))
    return man, circuits


def write_results(PT, nm, man, circuits, obsn, result, job, backend_name, job_id):
    target = json.loads(nm["target_ref"].read_text())
    rows = []
    for i, (qc, pr, nms) in enumerate(zip(circuits, list(result), obsn)):
        md = qc.metadata
        evs = np.asarray(pr.data.evs, float).reshape(-1)
        sds = np.asarray(pr.data.stds, float).reshape(-1)
        row = {"job_id": job_id, "backend": backend_name, "pub_index": i, "kind": md["kind"],
               "method": md["method"], "variant": md["variant"], "delta": md["delta"], "step": md["step"],
               "block": md.get("block", ""), "interleave_index": md.get("interleave_index", "")}
        for nme, v, s in zip(nms, evs, sds):
            row[f"{nme}_hw"] = float(v); row[f"{nme}_stderr"] = float(s)
            if md["kind"] == "main":
                row[f"{nme}_ideal"] = target[str(md["step"])]["observables"][nme]
        rows.append(row)
    for kind in ("main", "eps", "readout"):
        sub = [r for r in rows if r["kind"] == kind]
        if not sub:                      # the mitigated arm has main circuits only
            continue
        path = Path(str(nm["result_csv"]).replace("results.csv", f"results_{kind}.csv"))
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sub[0].keys())); w.writeheader(); w.writerows(sub)
        print("wrote", path)
    usage = {}
    for k in ("usage", "metrics"):
        try:
            usage[k] = getattr(job, k)()
        except Exception as exc:
            usage[f"{k}_error"] = repr(exc)
    PT.dump(nm["result_json"], {"protocol": PROTOCOL, "job_id": job_id, "backend": backend_name,
                                "status": str(job.status()), "completed_utc": PT.utc_now(),
                                "provider_usage": usage, "n_pubs": len(rows),
                                "qpy_sha256": man["provenance"]["qpy_sha256"]})
    nm["audit"].write_text(f"job_id={job_id}\nbackend={backend_name}\nstatus={job.status()}\n"
                           f"provider_usage={usage}\n")
    print("provider usage:", usage)


def submit(args):
    M, PT = setup(args)
    nm = names(args.backend, args.replicate, args.shots, args.nq)
    man, circuits = load_prepared(nm)
    backend, _ = PT.get_backend(args, M)
    if backend.name != man["backend"]:
        raise RuntimeError("prepared/backend mismatch")
    from qiskit_ibm_runtime import EstimatorV2
    pubs, obsn = make_pubs(circuits, args.nq)
    est = EstimatorV2(mode=backend)
    est.options.resilience_level = 0
    est.options.default_shots = args.shots
    est.options.dynamical_decoupling.enable = False
    est.options.twirling.enable_gates = False
    est.options.twirling.enable_measure = False
    print(f"Submitting {len(pubs)} PUBs x {args.shots} shots to {backend.name} ...")
    job = est.run(pubs)
    job_id = job.job_id()
    nm["job_id"].write_text(job_id + "\n")
    print(f"JOB ID {job_id} saved; waiting ...")
    write_results(PT, nm, man, circuits, obsn, job.result(), job, backend.name, job_id)


def recover(args):
    M, PT = setup(args)
    nm = names(args.backend, args.replicate, args.shots, args.nq)
    man, circuits = load_prepared(nm)
    _, service = PT.get_backend(args, M)
    job = service.job(args.recover)
    _, obsn = make_pubs(circuits, args.nq)
    write_results(PT, nm, man, circuits, obsn, job.result(), job, man["backend"], args.recover)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prepare", action="store_true")
    g.add_argument("--submit", action="store_true")
    g.add_argument("--recover", metavar="JOB_ID")
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--nq", type=int, default=12)
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--chain", default=None)
    ap.add_argument("--driver", default="hardware_rq1_rq2_fractional_v2.py")
    ap.add_argument("--protected", default="hardware_t2n_protected_twin_v1.py")
    ap.add_argument("--fake-backend", action="store_true")
    ap.add_argument("--fake-name", default="FakeFez")
    ap.add_argument("--env-file", default="~/.twinq_ibm.env")
    args = ap.parse_args()
    if args.seed is None:
        args.seed = DEFAULT_SEED + int(args.replicate)
    if args.fake_backend:
        import qiskit_ibm_runtime.fake_provider as fp
        args.backend = getattr(fp, args.fake_name)().name
        if not args.prepare:
            raise SystemExit("--fake-backend is only allowed with --prepare")
    if args.prepare:
        prepare(args)
    elif args.submit:
        submit(args)
    else:
        recover(args)


if __name__ == "__main__":
    main()
