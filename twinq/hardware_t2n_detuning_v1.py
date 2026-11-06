#!/usr/bin/env python3
"""
hardware_t2n_detuning_v1.py

Detuning test of the execution dependence of the energy (revision R1, IEEE Access
Access-2026-49798). Hypothesis: a kHz-level qubit-frequency (detuning) offset
during the idle windows, not visible in reported calibration, rotates <X> into <Y>
and so shifts the X-sector (energy) error between executions; DD refocuses most of
it, which is why Bare is the most execution-dependent condition.

One EstimatorV2 job, N = 4 chain, 2,048 shots, steps 8, 16, 24, 32, 40,
18 observables, recorded seeded interleaving:

Part A, programmed detuning (40 circuits). Inside every 800-ns window, after
  every free gap of g dt, the virtual rotation RZ(2*pi*D*g*dt) is inserted on every
  qubit. This is the exact unitary of a static detuning D during free evolution
  with instantaneous pulses (H = (2*pi*D/2) Z, U = exp(-i*pi*D*t*Z) = RZ(2*pi*D*t)).
  RZ is a zero-duration frame change: delays, pulses and window timing are unchanged
  and re-verified at 800 ns.
    Bare, D in {-10, -5, 0, +5, +10} kHz     (one 200-dt gap: phase 2*pi*D*800 ns)
    XY4 compiled, D in {-10, 0, +10} kHz    (phase distributed over its 5 gaps)
Part B, Ramsey on the same four qubits (11 circuits): prepare |+> (RX(pi/2) then
  RZ(pi/2)), idle tau = 0, 4, ..., 32 us, measure <X>, <Y>: phase atan2(<Y>, <X>)
  = 2*pi*D_int*tau in the SAME convention as Part A, so the intrinsic detuning
  D_int is measured with the sign that the programmed D adds to.
  Echo control: tau = 16 and 32 us with an RX(pi) at tau/2 (phase ~0 expected).

USAGE (from twinq/, with IBM_QUANTUM_TOKEN and IBM_QUANTUM_INSTANCE exported)
  python hardware_t2n_detuning_v1.py --prepare --replicate 15 [--backend ibm_fez] [--chain 0,1,2,3]
  python hardware_t2n_detuning_v1.py --submit  --replicate 15 [same options]
  python hardware_t2n_detuning_v1.py --recover <JOB_ID> --replicate 15 [same options]
  python hardware_t2n_detuning_v1.py --prepare --fake-backend --replicate 99     # offline dry run
  Ramsey grid options (defaults reproduce Rep15): --ramsey-max-us 32 --ramsey-step-us 4 --echo-taus 16,32
  e.g. shorter grid for a short-T2 qubit: --ramsey-max-us 16 --ramsey-step-us 2 --echo-taus 8,16
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import random
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROTOCOL = "detuning_v1"
DEFAULT_SEED = 20261108
STEPS = [8, 16, 24, 32, 40]
DT = 4e-9
D_BARE_KHZ = [-10.0, -5.0, 0.0, 5.0, 10.0]
D_XY4_KHZ = [-10.0, 0.0, 10.0]
RAMSEY_TAU_US = [0, 4, 8, 12, 16, 20, 24, 28, 32]
ECHO_TAU_US = [16, 32]

CONDITIONS = ([{"method": "bare", "variant": "compiled", "d_khz": d} for d in D_BARE_KHZ]
              + [{"method": "xy4", "variant": "compiled", "d_khz": d} for d in D_XY4_KHZ])


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


INJ = load(HERE / "hardware_t2n_injection_v1.py", "t2n_injection")   # reused helpers only
PT = INJ.PT


def set_ramsey_grid(max_us, step_us, echo_taus):
    """Integer-microsecond Ramsey/echo grid; defaults give exactly the Rep15 grid."""
    global RAMSEY_TAU_US, ECHO_TAU_US
    if max_us <= 0 or step_us <= 0 or max_us % step_us:
        raise SystemExit("--ramsey-max-us must be a positive multiple of --ramsey-step-us")
    RAMSEY_TAU_US = list(range(0, max_us + 1, step_us))
    ECHO_TAU_US = [int(x) for x in echo_taus.split(",")]
    if any(t <= 0 or t % 2 for t in ECHO_TAU_US):
        raise SystemExit("--echo-taus must be positive even integers (us)")


def ckey(c):
    return f"{c['method']}:D={c['d_khz']:+.1f}kHz"


def names(backend, rep, shots):
    tag = f"rep{rep}_{backend}_{shots}shots_{PROTOCOL}"
    return {k: Path(f"hardware_t2n_{tag}_{v}") for k, v in {
        "manifest": "manifest.json", "qpy": "circuits.qpy", "target_ref": "target_ideal_reference.json",
        "schedule": "schedule_check.csv", "window_audit": "window_audit.csv", "order": "interleave_order.json",
        "calibration": "calibration_snapshot.json", "result_csv": "results.csv",
        "result_json": "results.json", "job_id": "job_id.txt", "audit": "audit.txt"}.items()}


# ---------------------------------------------------------------------------
def detune_windows(isa, chain, d_hz):
    """Insert RZ(2*pi*d*g*dt) after every delay g (dt) inside every window on the chain."""
    new = isa.copy_empty_like()
    nbar = 0
    for it in isa.data:
        name = it.operation.name
        new.append(it.operation, it.qubits, it.clbits)
        if name == "barrier":
            nbar += 1
            continue
        if nbar % 2 == 1 and name == "delay" and d_hz != 0.0:
            q = isa.find_bit(it.qubits[0]).index
            if q in chain:
                g = float(it.operation.params[0])
                new.rz(2 * math.pi * d_hz * g * DT, it.qubits[0])
    return new


def expected_window_phase(win_delays, n_pulses, d_hz):
    """Net Z rotation of one detuned window with pi pulses: sum_j (-1)^j g_j (toggling frame)."""
    s = sum(((-1) ** j) * g for j, g in enumerate(win_delays))
    return 2 * math.pi * d_hz * s * DT


def audit_detuned(isa, chain, cond, base):
    rows = []
    wins = PT.window_op_lists(isa, chain)
    bw = PT.window_op_lists(base, chain)
    d_hz = cond["d_khz"] * 1e3
    for w_i, win in enumerate(wins):
        ref = win[chain[0]]["ops"]
        for p in chain:
            if win[p]["ops"] != ref:
                raise RuntimeError(f"{isa.name}: window {w_i} differs between qubits")
            if win[p]["delays"] != bw[w_i][p]["delays"]:
                raise RuntimeError(f"{isa.name}: window {w_i} delays changed")
        n_pulses = sum(1 for g, _ in ref if g == "rx")
        U = PT.window_operator(ref, 0.0)
        tr = np.trace(U)
        V = U / (tr / abs(tr))
        # residual must be a pure Z rotation by the toggling-frame phase
        want = expected_window_phase(win[chain[0]]["delays"], n_pulses, d_hz)
        target = np.diag([np.exp(-0.5j * want), np.exp(0.5j * want)])
        dev = min(np.linalg.norm(V - target), np.linalg.norm(V + target))
        if dev > 1e-9:
            raise RuntimeError(f"{isa.name}: window {w_i} residual is not RZ({want:.6f}) (dev {dev:.2e})")
        if w_i == 0:
            rows.append({"circuit": isa.name, "condition": ckey(cond),
                         "ops_q0": " ".join(f"{g}({a / math.pi:+.5f}pi)" for g, a in ref),
                         "delays_q0": ",".join(str(int(x)) for x in win[chain[0]]["delays"]),
                         "net_window_Z_phase_rad": want, "n_windows": len(wins)})
    return rows


def build_ramsey(backend, chain):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=0, backend=backend, initial_layout=chain)
    out = []
    specs = [("ramsey", t) for t in RAMSEY_TAU_US] + [("echo", t) for t in ECHO_TAU_US]
    for kind, tau in specs:
        qc = QuantumCircuit(4, name=f"{kind}_tau{tau}us")
        for q in range(4):
            qc.rx(math.pi / 2, q)
            qc.rz(math.pi / 2, q)          # RZ(pi/2) RX(pi/2)|0> = |+> up to global phase
        qc.barrier(*range(4))
        tot = int(round(tau * 1e-6 / DT))
        if kind == "ramsey":
            if tot:
                for q in range(4):
                    qc.delay(tot, q, unit="dt")
        else:
            half = tot // 2
            for q in range(4):
                qc.delay(half, q, unit="dt")
            qc.barrier(*range(4))
            for q in range(4):
                qc.rx(math.pi, q)
            qc.barrier(*range(4))
            for q in range(4):
                qc.delay(tot - half, q, unit="dt")
        qc.barrier(*range(4))
        qc.metadata = {"kind": kind, "method": kind, "variant": "ramsey", "d_khz": 0.0,
                       "step": int(tau), "tau_us": float(tau), "physical_chain": list(chain)}
        isa = pm.run(qc)
        isa.metadata = dict(qc.metadata)
        other = {it.operation.name for it in isa.data} - {"rx", "rz", "delay", "barrier"}
        if other:
            raise RuntimeError(f"{isa.name}: unexpected gates {other}")
        out.append(isa)
    return out


def build(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    P = PT.load_module(Path(args.pipeline).resolve(), "t2n_pipeline_v3")
    backend, _ = PT.get_backend(args, module)
    if not args.fake_backend and not backend.status().operational:
        raise RuntimeError(f"{args.backend} is not operational")
    chain = PT.choose_chain(args, module, backend)
    _, rx_dt = module.get_rx_duration(backend, chain)
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=module.OPTIMIZATION_LEVEL, backend=backend,
                                      initial_layout=chain, scheduling_method="alap",
                                      seed_transpiler=module.SEED_TRANSPILER)
    step = module.build_trotter_step()
    rng = random.Random(args.seed)
    blocks = []
    for k in STEPS:
        local = [dict(c) for c in CONDITIONS]
        rng.shuffle(local)
        blocks.append({"step": k, "conditions": local})
    circuits, sched, audits, idx = [], [], [], 0
    for blk in blocks:
        k = blk["step"]
        for c in blk["conditions"]:
            m = c["method"]
            qc = QuantumCircuit(4, name=f"det_{m}_D{c['d_khz']:+.0f}kHz_k{k}")
            for _ in range(k):
                qc.compose(step, qubits=range(4), inplace=True)
                if m == "bare":
                    module.append_bare_window(qc, backend)
                else:
                    module.append_dd_window(qc, backend, rx_dt, m, 0.0)
            qc.metadata = {**c, "kind": "main", "step": k, "time": k * module.DT, "interleave_index": idx,
                           "physical_chain": list(chain), "target_window_ns": float(module.IDLE_WINDOW_NS)}
            base = pm.run(qc)
            base.metadata = dict(qc.metadata)
            isa = PT.reschedule(detune_windows(base, chain, c["d_khz"] * 1e3), backend, base.layout)
            if PT.outside_window_signature(isa) != PT.outside_window_signature(base):
                raise RuntimeError(f"{isa.name}: gates outside the windows changed")
            wins = module.verify_schedule(isa, backend)
            err = max(abs(float(w["error_ns"])) for w in wins)
            if len(wins) != k or err > 6.0:
                raise RuntimeError(f"{isa.name}: schedule check failed ({len(wins)} windows, {err} ns)")
            audits += audit_detuned(isa, chain, c, base)
            md = dict(isa.metadata)
            md.update({"transpiled_depth": int(isa.depth()), "max_window_error_ns": err})
            isa.metadata = md
            circuits.append(isa)
            for w in wins:
                sched.append({"circuit_index": idx, "circuit_name": isa.name, "condition": ckey(c), "step": k, **w})
            idx += 1
    ramsey = build_ramsey(backend, chain)
    return module, P, backend, chain, blocks, circuits, ramsey, sched, audits


def prepare(args):
    module, P, backend, chain, blocks, main, ramsey, sched, audits = build(args)
    circuits = main + ramsey
    nm = names(backend.name, args.replicate, args.shots)
    from qiskit import qpy
    with nm["qpy"].open("wb") as f:
        qpy.dump(circuits, f)
    for path, rows in ((nm["schedule"], sched), (nm["window_audit"], audits)):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    PT.dump(nm["target_ref"], INJ.target_reference(module, 4, STEPS))
    PT.dump(nm["order"], blocks)
    PT.dump(nm["calibration"], P.calibration_snapshot(backend) if not args.fake_backend else {"fake_backend": True})
    max_err = max(abs(float(r["error_ns"])) for r in sched)
    est = 1.59 * len(circuits)
    man = {"experiment": "T2n detuning test of the execution dependence of the energy",
           "protocol_version": PROTOCOL, "backend": backend.name, "fake_backend": bool(args.fake_backend),
           "chain": chain, "conditions": CONDITIONS, "steps": STEPS, "ramsey_tau_us": RAMSEY_TAU_US,
           "echo_tau_us": ECHO_TAU_US, "n_main": len(main), "n_ramsey": len(ramsey), "n_total": len(circuits),
           "interleave_seed": int(args.seed), "estimated_qpu_s": round(est),
           **({"ramsey_settings": {"max_us": args.ramsey_max_us, "step_us": args.ramsey_step_us,
                                   "echo_taus_us": ECHO_TAU_US}}
              if (args.ramsey_max_us, args.ramsey_step_us, args.echo_taus) != (32, 4, "16,32") else {}),
           "sign_convention": "programmed and intrinsic detuning D: U(t) = exp(-i*pi*D*t*Z) = RZ(2*pi*D*t); "
                              "Ramsey phase atan2(<Y>,<X>) of |+> = +2*pi*D*tau",
           "runtime": {"shots": args.shots, "resilience_level": 0, "runtime_dd": False,
                       "twirling_gates": False, "twirling_measurement": False},
           "validation": {"windows_checked": len(sched), "max_window_error_ns": max_err,
                          "window_audit_rows": len(audits)},
           "provenance": {"prepared_utc": PT.utc_now(), "script_sha256": PT.sha256_file(Path(__file__)),
                          "driver_sha256": PT.sha256_file(Path(args.driver).resolve()),
                          "qpy_sha256": PT.sha256_file(nm["qpy"])},
           "qpu_submission": False}
    PT.dump(nm["manifest"], man)
    print("=" * 78)
    print("DETUNING TEST PREPARATION (no QPU job submitted)")
    print("=" * 78)
    print(f"Backend {backend.name}  chain {chain}  shots {args.shots}")
    print(f"Circuits: programmed-detuning {len(main)} + Ramsey/echo {len(ramsey)} = {len(circuits)}")
    print(f"Windows checked: {len(sched)}   max window error: {max_err:.3g} ns   est. QPU ~{est:.0f} s")
    print("\nFirst window of each condition (first chain qubit):")
    seen = set()
    for r in audits:
        if r["condition"] in seen:
            continue
        seen.add(r["condition"])
        print(f"  {r['condition']:16s} net window Z phase={r['net_window_Z_phase_rad']:+.5f} rad  delays={r['delays_q0']}")
    print("\nAll audits PASSED. Files:")
    for k in ("manifest", "qpy", "target_ref", "schedule", "window_audit", "order", "calibration"):
        print(f"  {nm[k].name}")


def make_pubs(circuits):
    from qiskit.quantum_info import SparsePauliOp
    labels, nms = INJ.catalog(4)
    pubs = [(qc, [SparsePauliOp.from_list([(l, 1.0)]).apply_layout(qc.layout) for l in labels]) for qc in circuits]
    return pubs, [nms] * len(circuits)


def load_prepared(nm):
    from qiskit import qpy
    man = json.loads(nm["manifest"].read_text())
    if man.get("fake_backend"):
        raise RuntimeError("These files were prepared on the FAKE backend. Re-run --prepare without --fake-backend.")
    if PT.sha256_file(nm["qpy"]) != man["provenance"]["qpy_sha256"]:
        raise RuntimeError("QPY SHA-256 mismatch: prepared circuits were modified")
    with nm["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))
    if len(circuits) != man["n_total"]:
        raise RuntimeError("circuit count mismatch")
    return man, circuits


def write_results(nm, man, circuits, obsnames, result, job, backend_name, job_id):
    ref = json.loads(nm["target_ref"].read_text())
    returned = list(result)
    if len(returned) != len(circuits):
        raise RuntimeError(f"expected {len(circuits)} PUB results, got {len(returned)}")
    rows = []
    for i, (qc, pr, nms) in enumerate(zip(circuits, returned, obsnames)):
        m = qc.metadata
        evs = np.asarray(pr.data.evs, float).reshape(-1)
        sds = np.asarray(pr.data.stds, float).reshape(-1)
        row = {"job_id": job_id, "backend": backend_name, "pub_index": i, "kind": m["kind"],
               "method": m["method"], "d_khz": float(m.get("d_khz", 0.0)), "step": int(m["step"]),
               "tau_us": m.get("tau_us", ""), "interleave_index": m.get("interleave_index", "")}
        for nme, v, s in zip(nms, evs, sds):
            row[f"{nme}_hw"] = float(v)
            row[f"{nme}_stderr"] = float(s)
            if m["kind"] == "main":
                ideal = ref[str(m["step"])]["observables"][nme]
                row[f"{nme}_ideal"] = ideal
                row[f"{nme}_error"] = float(v) - ideal
        rows.append(row)
    for kind in ("main", "ramsey"):
        sub = [r for r in rows if (r["kind"] == "main") == (kind == "main")]
        path = nm["result_csv"].with_name(nm["result_csv"].name.replace("results.csv", f"results_{kind}.csv"))
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sub[0].keys()))
            w.writeheader()
            w.writerows(sub)
        print("wrote", path.name)
    usage = {}
    for k in ("usage", "metrics"):
        try:
            usage[k] = getattr(job, k)()
        except Exception as exc:
            usage[f"{k}_error"] = repr(exc)
    PT.dump(nm["result_json"], {"protocol": PROTOCOL, "job_id": job_id, "backend": backend_name,
                                "status": str(job.status()), "completed_utc": PT.utc_now(),
                                "provider_usage": usage, "n_pubs": len(rows),
                                "qpy_sha256": man["provenance"]["qpy_sha256"], "rows": rows})
    nm["audit"].write_text(f"job_id={job_id}\nbackend={backend_name}\nstatus={job.status()}\n"
                           f"pubs_returned={len(returned)}\nprovider_usage={usage}\n")
    print("provider usage:", usage)


def submit(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    backend, _ = PT.get_backend(args, module)
    if backend.name != man["backend"]:
        raise RuntimeError("prepared/backend mismatch")
    from qiskit_ibm_runtime import EstimatorV2
    pubs, obsnames = make_pubs(circuits)
    est = EstimatorV2(mode=backend)
    est.options.resilience_level = 0
    est.options.default_shots = args.shots
    est.options.dynamical_decoupling.enable = False
    est.options.twirling.enable_gates = False
    est.options.twirling.enable_measure = False
    print(f"Submitting {len(pubs)} PUBs x {args.shots} shots to {backend.name} (est. ~{man['estimated_qpu_s']} s QPU) ...")
    job = est.run(pubs)
    job_id = job.job_id()
    nm["job_id"].write_text(job_id + "\n")
    print(f"JOB ID {job_id} (saved to {nm['job_id'].name}). Waiting for result ...")
    write_results(nm, man, circuits, obsnames, job.result(), job, backend.name, job_id)


def recover(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    _, service = PT.get_backend(args, module)
    job = service.job(args.recover)
    _, obsnames = make_pubs(circuits)
    write_results(nm, man, circuits, obsnames, job.result(), job, man["backend"], args.recover)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prepare", action="store_true")
    g.add_argument("--submit", action="store_true")
    g.add_argument("--recover", metavar="JOB_ID")
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--chain", default=None, help="4-qubit chain, e.g. 0,1,2,3 (default: driver DFS choice)")
    ap.add_argument("--driver", default="hardware_rq1_rq2_fractional_v2.py")
    ap.add_argument("--pipeline", default="hardware_t2n_mechanism_diag_v3.py")
    ap.add_argument("--fake-backend", action="store_true")
    ap.add_argument("--fake-name", default="FakeFez")
    ap.add_argument("--env-file", default="~/.twinq_ibm.env")
    ap.add_argument("--ramsey-max-us", type=int, default=32)
    ap.add_argument("--ramsey-step-us", type=int, default=4)
    ap.add_argument("--echo-taus", default="16,32", help="echo control delays in us, comma-separated")
    args = ap.parse_args()
    set_ramsey_grid(args.ramsey_max_us, args.ramsey_step_us, args.echo_taus)
    if args.seed is None:
        args.seed = DEFAULT_SEED + int(args.replicate)
    if args.fake_backend:
        args.backend = args.fake_name.lower().replace("fake", "fake_")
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
