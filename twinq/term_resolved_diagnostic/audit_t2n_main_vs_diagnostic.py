#!/usr/bin/env python3

from pathlib import Path
import csv
import json
import numpy as np
from importlib.util import spec_from_file_location, module_from_spec
from qiskit import qpy

ROOT = Path.home() / "uday" / "twin"
AUDIT = Path.home() / "uday" / "twinq" / "term_resolved_diagnostic"

MAIN_MANIFEST = ROOT / "hardware_rq1_rq2_fractional_manifest.json"
MAIN_QPY = ROOT / "hardware_rq1_rq2_fractional_circuits.qpy"
MAIN_SCHEDULE = ROOT / "hardware_rq1_rq2_fractional_schedule_check.csv"
MAIN_REFERENCE = ROOT / "hardware_rq1_rq2_fractional_ideal_reference.json"

DIAG_SOURCE = AUDIT / "hardware_term_resolved_diagnostic_SUBMITTED.py"
DIAG_RESULTS = AUDIT / "term_resolved_diagnostic_results.csv"
DIAG_JSON = AUDIT / "term_resolved_diagnostic_results.json"
DIAG_REFERENCE = AUDIT / "term_resolved_diagnostic_ideal_reference.json"
DIAG_SCHEDULE = AUDIT / "term_resolved_diagnostic_schedule_check.csv"

METHODS = ["bare", "xy4", "t4", "t8"]
STEPS = [4, 20, 40]


def require(p):
    if not p.exists():
        raise FileNotFoundError(f"Missing: {p}")


def load_json(p):
    require(p)
    return json.loads(p.read_text())


def load_module(p):
    require(p)
    spec = spec_from_file_location("submitted_diag", p)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_qpy(p):
    require(p)
    with p.open("rb") as f:
        return list(qpy.load(f))


def rows_csv(p):
    require(p)
    with p.open() as f:
        return list(csv.DictReader(f))


def close(a, b, tol=1e-12):
    return abs(float(a) - float(b)) <= tol


def qpy_fingerprint(c):
    return {
        "name": c.name,
        "depth": int(c.depth()),
        "size": int(c.size()),
        "num_qubits": int(c.num_qubits),
        "ops": dict(sorted(
            (str(k), int(v)) for k, v in c.count_ops().items()
        )),
        "metadata": dict(c.metadata or {}),
    }


print("=" * 78)
print("T2n MAIN FRACTIONAL RUN vs TERM-RESOLVED DIAGNOSTIC AUDIT")
print("=" * 78)
print("CLASSICAL ONLY — NO IBM CONNECTION — NO QPU SUBMISSION")
print()

for p in [
    MAIN_MANIFEST,
    MAIN_QPY,
    MAIN_SCHEDULE,
    MAIN_REFERENCE,
    DIAG_SOURCE,
    DIAG_RESULTS,
    DIAG_JSON,
    DIAG_REFERENCE,
    DIAG_SCHEDULE,
]:
    require(p)

main_manifest = load_json(MAIN_MANIFEST)
main_ref = load_json(MAIN_REFERENCE)
diag_ref = load_json(DIAG_REFERENCE)
diag_json = load_json(DIAG_JSON)
diag_mod = load_module(DIAG_SOURCE)

main_qpy = load_qpy(MAIN_QPY)
main_sched = rows_csv(MAIN_SCHEDULE)
diag_sched = rows_csv(DIAG_SCHEDULE)
diag_rows = rows_csv(DIAG_RESULTS)

# ----------------------------------------------------------------------
# A. Fixed experimental parameters
# ----------------------------------------------------------------------
print("A. FIXED EXPERIMENTAL PARAMETERS")
print("-" * 78)

main_h = main_manifest.get("hamiltonian", {})
main_t = main_manifest.get("trotter", {})
main_dd = main_manifest.get("dd", {})
main_sched_cfg = main_manifest.get("scheduling", {})

checks = [
    ("NQ", diag_mod.NQ, 4),
    ("J", diag_mod.J, main_h.get("J")),
    ("HX", diag_mod.HX, main_h.get("HX")),
    ("HZ", diag_mod.HZ, main_h.get("HZ")),
    ("DT", diag_mod.DT, main_t.get("dt")),
    ("window_ns", diag_mod.IDLE_WINDOW_NS, main_dd.get("window_ns")),
    ("backend", diag_mod.BACKEND_NAME, main_manifest.get("backend")),
    ("chain", list(diag_mod.PHYSICAL_CHAIN),
     list(main_manifest.get("physical_chain", []))),
    ("methods", list(diag_mod.METHODS), METHODS),
    ("sample_steps", list(diag_mod.SAMPLE_STEPS), STEPS),
]

for label, a, b in checks:
    ok = (a == b) if isinstance(a, list) else close(a, b) if isinstance(a, (int, float)) else (a == b)
    print(f"{label:20s}: {'PASS' if ok else 'FAIL'}    main={b!r} diagnostic={a!r}")

print()
print("Diagnostic source chain:", diag_mod.PHYSICAL_CHAIN)
print("Diagnostic backend     :", diag_mod.BACKEND_NAME)

# ----------------------------------------------------------------------
# B. DD phase definitions
# ----------------------------------------------------------------------
print()
print("B. DD PHASE DEFINITIONS")
print("-" * 78)

for method in ["xy4", "t4", "t8"]:
    p = np.asarray(diag_mod.dd_phases(method), dtype=float)
    print(
        f"{method.upper():4s}: "
        + ", ".join(f"{x/np.pi:.6g}π" for x in p)
    )

print()
for method, key in [
    ("xy4", "xy4_phases"),
    ("t4", "t4_phases"),
    ("t8", "t8_phases"),
]:
    if key in main_dd:
        a = np.asarray(diag_mod.dd_phases(method), dtype=float)
        b = np.asarray(main_dd[key], dtype=float)
        d = np.angle(np.exp(1j * (a - b)))
        ok = np.max(np.abs(d)) < 1e-12
        print(f"{method.upper():4s} vs main manifest: {'PASS' if ok else 'FAIL'}")

# ----------------------------------------------------------------------
# C. Main saved QPY: actual structure
# ----------------------------------------------------------------------
print()
print("C. MAIN SAVED QPY STRUCTURE")
print("-" * 78)
print("Main QPY circuit count:", len(main_qpy))

selected = {}
for c in main_qpy:
    m = dict(c.metadata or {})
    method = m.get("method")
    step = m.get("step")
    delta = float(m.get("delta", 0.0))
    if method in METHODS and int(step) in STEPS and abs(delta) < 1e-15:
        selected[(method, int(step))] = c

for method in METHODS:
    print(f"\n{method.upper()}")
    for step in STEPS:
        c = selected.get((method, step))
        if c is None:
            print(f"  k={step:02d}: MISSING")
            continue
        fp = qpy_fingerprint(c)
        print(
            f"  k={step:02d}: depth={fp['depth']:4d} "
            f"size={fp['size']:4d} ops={fp['ops']}"
        )

# ----------------------------------------------------------------------
# D. Ideal references
# ----------------------------------------------------------------------
print()
print("D. IDEAL REFERENCE COMPARISON")
print("-" * 78)

# Main reference uses lowercase keys. Diagnostic reference uses the
# observable names generated by the submitted diagnostic source.
for step in STEPS:
    mr = main_ref[str(step)]
    dr = diag_ref[str(step)]

    if "energy" in dr:
        de = float(dr["energy"])
        dm = float(dr["mz"])
        dc = float(dr["cij"])
    else:
        de = float(dr["Energy"])
        dm = float(dr["Mz"])
        dc = float(dr["Cij"])

    diffs = {
        "energy": abs(float(mr["energy"]) - de),
        "mz": abs(float(mr["mz"]) - dm),
        "cij": abs(float(mr["cij"]) - dc),
    }

    print(
        f"k={step:02d}: "
        f"ΔE={diffs['energy']:.3e}, "
        f"ΔMz={diffs['mz']:.3e}, "
        f"ΔCij={diffs['cij']:.3e}"
    )

# ----------------------------------------------------------------------
# E. Schedule consistency
# ----------------------------------------------------------------------
print()
print("E. SCHEDULE CONSISTENCY")
print("-" * 78)

def schedule_stats(rows):
    duration = np.asarray([float(r["duration_ns"]) for r in rows])
    error = np.asarray([float(r["error_ns"]) for r in rows])
    return {
        "rows": len(rows),
        "max_abs_error_ns": float(np.max(np.abs(error))),
        "min_duration_ns": float(np.min(duration)),
        "max_duration_ns": float(np.max(duration)),
    }

ms = schedule_stats(main_sched)
ds = schedule_stats(diag_sched)

print("Main schedule      :", ms)
print("Diagnostic schedule:", ds)

# Main batch has 80 circuits = 8 conditions x 10 time points.
# Relevant nominal RQ1 circuits are 4 methods x 10 points.
# Diagnostic is 4 methods x 3 points.
print()
print("Expected diagnostic schedule rows:",
      4 * sum(STEPS))
print("Actual diagnostic schedule rows  :", len(diag_sched))

# ----------------------------------------------------------------------
# F. Diagnostic job provenance
# ----------------------------------------------------------------------
print()
print("F. DIAGNOSTIC JOB PROVENANCE")
print("-" * 78)

print("Job ID      :", diag_json.get("job_id"))
print("Backend     :", diag_json.get("backend"))
print("Result rows :", len(diag_rows))
print(
    "Provider usage:",
    json.dumps(diag_json.get("provider_usage", {}), indent=2, default=str)
)

print()
print("Diagnostic physical chain from result/source:")
print(getattr(diag_mod, "PHYSICAL_CHAIN", "<unknown>"))

# ----------------------------------------------------------------------
# G. Scientific conclusion
# ----------------------------------------------------------------------
print()
print("G. SCIENTIFIC CONCLUSION")
print("-" * 78)

print(
    "1. Source-level equivalence can be checked for Hamiltonian, dt, "
    "window, backend, chain, DD phase rules, methods and sample steps."
)
print(
    "2. The saved main QPY provides the actual transpiled structure "
    "of the main experiment."
)
print(
    "3. The already-executed diagnostic job has no saved QPY copy in "
    "the available artifacts; therefore exact gate-by-gate equivalence "
    "to that executed job cannot be proven retrospectively."
)
print(
    "4. If all source/reference/schedule checks pass but the measured "
    "diagnostic observables differ strongly from the main runs, the "
    "difference must remain classified as hardware-time variation and/"
    "or an unrecorded circuit-level difference until further provenance "
    "is available."
)

print()
print("=" * 78)
print("AUDIT COMPLETE")
print("=" * 78)
