import json
import math
from pathlib import Path
from qiskit import qpy

PREFIX = "hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3"
JOB_ID = "daqok4qkqcdc73ab2080"

QPY_FILE = Path(PREFIX + "_circuits.qpy")
RAW_FILE = Path(
    PREFIX + f"_job_{JOB_ID}_raw_recovered.json"
)
REF_FILE = Path(PREFIX + "_conditioned_ideal_reference.json")

DT_NS = 4.0
T1_Q0_US = 52.57997565479925

# ------------------------------------------------------------
# Pearson correlation
# ------------------------------------------------------------
def pearson(x, y):
    if len(x) < 2:
        return float("nan")
    mx = sum(x) / len(x)
    my = sum(y) / len(y)

    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    dx = sum((a - mx) ** 2 for a in x)
    dy = sum((b - my) ** 2 for b in y)

    if dx <= 0 or dy <= 0:
        return float("nan")

    return num / math.sqrt(dx * dy)

# ------------------------------------------------------------
# Load QPY
# ------------------------------------------------------------
with open(QPY_FILE, "rb") as f:
    circuits = list(qpy.load(f))

# ------------------------------------------------------------
# Load hardware result
# ------------------------------------------------------------
raw = json.loads(RAW_FILE.read_text())
results = raw["results"]

if len(circuits) != 80:
    raise RuntimeError(f"Expected 80 circuits, got {len(circuits)}")

if len(results) != 80:
    raise RuntimeError(f"Expected 80 result PUBs, got {len(results)}")

# Observable order from the validated reference:
# X0 X1 X2 X3 Y0 Y1 Y2 Y3 Z0 Z1 Z2 Z3 ...
Z0_INDEX = 8

# ------------------------------------------------------------
# Load conditioned ideal reference
# ------------------------------------------------------------
refs = json.loads(REF_FILE.read_text())

rows = []

for idx, (c, r) in enumerate(zip(circuits, results)):

    md = c.metadata or {}

    method = str(md["method"])
    delta = float(md["delta"])
    step = int(md["step"])
    time = float(md["time"])

    cond_key = f"{method}:delta={delta:+.6f}"

    if cond_key not in refs:
        raise RuntimeError(
            f"Missing conditioned reference: {cond_key}"
        )

    ideal_row = refs[cond_key][str(step)]
    z0_ideal = float(ideal_row["observables"]["Z0"])

    evs = r["evs"]

    if len(evs) != 18:
        raise RuntimeError(
            f"PUB {idx}: expected 18 values, got {len(evs)}"
        )

    z0_hw = float(evs[Z0_INDEX])
    z0_error = z0_hw - z0_ideal

    # Sum ALL q0 delay operations in the complete circuit.
    idle_dt = 0.0

    for inst in c.data:
        op = inst.operation

        if op.name != "delay":
            continue

        for q in inst.qubits:
            qidx = c.find_bit(q).index

            if qidx == 0:
                idle_dt += float(op.params[0])

    idle_ns = idle_dt * DT_NS
    idle_us = idle_ns / 1000.0

    # Conservative maximum Z change possible from amplitude
    # damping for a qubit initially anywhere in [-1,+1].
    t1_bound = 2.0 * (
        1.0 - math.exp(-idle_us / T1_Q0_US)
    )

    rows.append({
        "pub": idx,
        "method": method,
        "delta": delta,
        "condition": cond_key,
        "step": step,
        "time": time,
        "q0_idle_ns": idle_ns,
        "q0_idle_us": idle_us,
        "Z0_hw": z0_hw,
        "Z0_ideal": z0_ideal,
        "Z0_error": z0_error,
        "T1_max_deltaZ": t1_bound,
    })

# ------------------------------------------------------------
# Print step-4 comparison
# ------------------------------------------------------------
print("=" * 90)
print("Q0 T1 CONFOUN​D CHECK")
print("=" * 90)
print(f"q0 T1 = {T1_Q0_US:.6f} us")
print(f"dt    = {DT_NS:.3f} ns")

print("\nSTEP = 4 / TIME = 1.0 us")
print(
    f"{'condition':28s} "
    f"{'idle_us':>10s} "
    f"{'Z0_error':>12s} "
    f"{'T1_bound':>12s}"
)

for row in rows:
    if row["step"] == 4:
        print(
            f"{row['condition']:28s} "
            f"{row['q0_idle_us']:10.6f} "
            f"{row['Z0_error']:12.6f} "
            f"{row['T1_max_deltaZ']:12.6f}"
        )

# ------------------------------------------------------------
# Condition-level statistics
# ------------------------------------------------------------
print("\n" + "=" * 90)
print("CONDITION-LEVEL T1 / Z0 RELATION")
print("=" * 90)

conditions = []
for r in rows:
    if r["condition"] not in conditions:
        conditions.append(r["condition"])

print(
    f"{'condition':28s} "
    f"{'mean_idle_us':>12s} "
    f"{'Z0_bias':>12s} "
    f"{'Z0_RMSE':>12s} "
    f"{'r(idle,error)':>15s}"
)

for cond in conditions:
    rr = [r for r in rows if r["condition"] == cond]

    idle = [r["q0_idle_us"] for r in rr]
    err = [r["Z0_error"] for r in rr]

    bias = sum(err) / len(err)
    rmse = math.sqrt(sum(e * e for e in err) / len(err))
    corr = pearson(idle, err)

    print(
        f"{cond:28s} "
        f"{sum(idle)/len(idle):12.6f} "
        f"{bias:12.6f} "
        f"{rmse:12.6f} "
        f"{corr:15.6f}"
    )

# ------------------------------------------------------------
# Global correlation
# ------------------------------------------------------------
idle_all = [r["q0_idle_us"] for r in rows]
err_all = [r["Z0_error"] for r in rows]

print("\n" + "=" * 90)
print("GLOBAL RELATION ACROSS ALL 80 CIRCUITS")
print("=" * 90)

print("Pearson r(idle time, Z0 error) =",
      f"{pearson(idle_all, err_all):.6f}")

print(
    "Mean q0 idle time (us)        =",
    f"{sum(idle_all)/len(idle_all):.6f}"
)

print(
    "Mean |Z0 error|              =",
    f"{sum(abs(x) for x in err_all)/len(err_all):.6f}"
)

print(
    "Max conservative T1 delta-Z  =",
    f"{max(r['T1_max_deltaZ'] for r in rows):.6f}"
)

# ------------------------------------------------------------
# Same-time cross-condition correlation
# ------------------------------------------------------------
print("\n" + "=" * 90)
print("SAME-TIME CROSS-CONDITION CORRELATION")
print("=" * 90)

for step in sorted(set(r["step"] for r in rows)):
    rr = [r for r in rows if r["step"] == step]

    idle = [r["q0_idle_us"] for r in rr]
    err = [r["Z0_error"] for r in rr]

    print(
        f"step={step:2d} time={step*0.25:5.2f} us "
        f"r={pearson(idle, err): .6f}"
    )

print("\nAnalysis complete. No QPU submission performed.")
