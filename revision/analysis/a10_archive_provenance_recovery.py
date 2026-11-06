#!/usr/bin/env python3
"""
a10: recover provenance items previously listed as "not in the archive"
(Section 9, Table 18, RQ3) from files that ARE in the archive. Offline only.

1. Billed QPU seconds. Every result JSON written by the drivers embeds the
   provider job metrics (provider_usage.job_metrics.usage.qpu_charge_time_seconds).
   These were present for run 4, Rep06, Rep09 and Rep10 although the manuscript
   reported them as "not retained".
2. Calibration in force during run 4 and the Section 5.9 diagnostic. IBM stamps
   every calibration value with its own measurement date. In the earliest archived
   snapshot (captured 2026-09-24 19:48 UTC for the superseded submission), any
   value dated before a job's running time was the value in force when that job
   ran: a newer measurement would have replaced it in the snapshot.
3. Section 5.9 diagnostic vs main runs: DD-window placement from the two
   schedule checks, compared window by window, plus transpiler seed.

Run from the repository root:  python3 revision/analysis/a10_archive_provenance_recovery.py
"""
import csv
import datetime as dt
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "revision" / "outputs"
TW, TQ = ROOT / "twin", ROOT / "twinq"

RESULT_FILES = [
    ("Discrete-basis run", TW / "hardware_rq1_rq2_results.json"),
    ("Fractional run 1", TW / "fractional_rep1_results.json"),
    ("Fractional run 2", TW / "fractional_rep2_results.json"),
    ("Fractional run 3", TW / "fractional_rep3_results.json"),
    ("Term-resolved diagnostic (Sec. 5.9)", TW / "term_resolved_diagnostic_results.json"),
    ("Fractional run 4", TQ / "hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_results_recovered.json"),
    ("Superseded 80-circuit submission", None),
    ("Rep05", TQ / "hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_job_daqok4qkqcdc73ab2080_raw_recovered.json"),
    ("Rep06", TQ / "hardware_t2n_rep06_ibm_fez_2048shots_mechdiag_v3_job_dar1q9db46qs73a1vvdg_raw_recovered.json"),
    ("Rep09", TQ / "hardware_t2n_rep09_ibm_fez_2048shots_mechdiag_v3_results.json"),
    ("Rep10", TQ / "hardware_t2n_rep10_ibm_fez_2048shots_mechdiag_v3_results.json"),
    ("Rep11", TQ / "hardware_t2n_rep11_ibm_fez_2048shots_protected_twin_v1_results.json"),
    ("Rep12", TQ / "hardware_t2n_rep12_ibm_fez_2048shots_protected_twin_v1_results.json"),
    ("Rep13 (ibm_marrakesh)", TQ / "hardware_t2n_rep13_ibm_marrakesh_2048shots_protected_twin_v1_reduced_results.json"),
]
EARLIEST_SNAPSHOT = TQ / "hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_calibration_snapshot.json"
CHAIN = [0, 1, 2, 3]
QUBIT_PARAMS = ("T1", "T2", "readout_error", "prob_meas0_prep1", "prob_meas1_prep0")


def utc(s):
    return dt.datetime.fromisoformat(str(s).replace("Z", "+00:00").replace(" ", "T")).astimezone(dt.timezone.utc)


def job_metrics(path):
    d = json.loads(path.read_text())
    pu = d.get("provider_usage") or {}
    m = pu.get("job_metrics") or pu.get("metrics") or {}
    usage = m.get("usage") or {}
    ts = m.get("timestamps") or {}
    return d.get("job_id"), usage.get("qpu_charge_time_seconds"), ts


def billed_table():
    rows = []
    for label, f in RESULT_FILES:
        if f is None or not f.exists():
            rows.append({"dataset": label, "job_id": "", "billed_s": "", "created_utc": "", "running_utc": "",
                         "source": "no result file with provider metrics"})
            continue
        jid, billed, ts = job_metrics(f)
        rows.append({"dataset": label, "job_id": jid, "billed_s": "" if billed is None else billed,
                     "created_utc": ts.get("created", ""), "running_utc": ts.get("running", ""),
                     "source": f.relative_to(ROOT).as_posix() if billed is not None
                     else f.relative_to(ROOT).as_posix() + " (no provider metrics stored)"})
    with (OUT / "billed_qpu_from_archive.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    known = [r for r in rows if r["billed_s"] != ""]
    print("BILLED QPU SECONDS (provider_usage in archived result files)")
    for r in rows:
        print(f"  {r['dataset']:38s} {r['job_id'] or '-':22s} {str(r['billed_s']) or 'not available':>14s}")
    orig = sum(int(r["billed_s"]) for r in known if not r["dataset"].startswith(("Rep11", "Rep12", "Rep13")))
    rev = sum(int(r["billed_s"]) for r in known if r["dataset"].startswith(("Rep11", "Rep12", "Rep13")))
    print(f"  original-work jobs with billed record: {orig} s; revision jobs: {rev} s; total {orig + rev} s")
    print("  still without a billed record: " + ", ".join(r["dataset"] for r in rows if r["billed_s"] == ""))
    return rows


def in_force_calibration(rows):
    snap = json.loads(EARLIEST_SNAPSHOT.read_text())
    props = snap["properties"]
    cap = utc(snap["captured_utc"])
    targets = [r for r in rows if r["running_utc"] and utc(r["running_utc"]) <= cap]
    out, report = [], []
    for r in targets:
        run = utc(r["running_utc"])
        rec = {"dataset": r["dataset"], "job_id": r["job_id"], "running_utc": run.isoformat(),
               "snapshot": EARLIEST_SNAPSHOT.name, "snapshot_captured_utc": cap.isoformat()}
        ok = tot = 0
        for q in CHAIN:
            for e in props["qubits"][q]:
                if e["name"] in QUBIT_PARAMS:
                    tot += 1
                    if utc(e["date"]) <= run:
                        ok += 1
                        rec[f"q{q}_{e['name']}"] = e["value"]
        for g in props["gates"]:
            qs = g["qubits"]
            one = len(qs) == 1 and qs[0] in CHAIN and g["gate"] in ("sx", "x", "rx")
            two = len(qs) == 2 and set(qs) <= set(CHAIN) and abs(qs[0] - qs[1]) == 1 and qs[0] < qs[1] \
                and g["gate"] in ("cz", "rzz")
            if not (one or two):
                continue
            for e in g["parameters"]:
                if e["name"] == "gate_error":
                    tot += 1
                    if utc(e["date"]) <= run:
                        ok += 1
                        rec[f"{g['gate']}_{'_'.join(map(str, qs))}_err"] = e["value"]
        rec["values_in_force"] = f"{ok}/{tot}"
        out.append(rec)
        report.append(f"  {r['dataset']:38s} ran {run:%Y-%m-%d %H:%M} UTC: {ok}/{tot} chain values in force")
    lost = [r["dataset"] for r in rows if r["running_utc"] and utc(r["running_utc"]) < utc("2026-09-24T00:00:00Z")]
    keys = list(dict.fromkeys(k for o in out for k in o))
    with (OUT / "calibration_in_force_reconstructed.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    print(f"\nCALIBRATION IN FORCE, from {EARLIEST_SNAPSHOT.name} (captured {cap:%Y-%m-%d %H:%M} UTC)")
    print("\n".join(report))
    print("  not recoverable (ran before any archived snapshot): " + ", ".join(lost))


def diagnostic_vs_main():
    D, M = {}, {}
    for r in csv.DictReader((TW / "term_resolved_diagnostic_schedule_check.csv").open()):
        D.setdefault((r["method"], r["step"]), set()).add((int(r["window"]), int(r["start_dt"]), int(r["end_dt"])))
    for r in csv.DictReader((TW / "hardware_rq1_rq2_fractional_schedule_check.csv").open()):
        if float(r["delta"]) == 0.0:
            M.setdefault((r["method"], r["step"]), set()).add(
                (int(r["window_index"]), int(r["start_dt"]), int(r["end_dt"])))
    tot = sum(len(w) for w in D.values())
    same = sum(len(w & M.get(k, set())) for k, w in D.items())
    seeds = {}
    for f in (TQ / "term_resolved_diagnostic" / "hardware_term_resolved_diagnostic_SUBMITTED.py",
              TW / "hardware_rq1_rq2_fractional.py"):
        for line in f.read_text().splitlines():
            if line.startswith("SEED_TRANSPILER"):
                seeds[f.name] = line.split("=")[1].strip()
    text = (f"Section 5.9 diagnostic vs main runs: {same}/{tot} DD windows have identical start and end "
            f"times (dt = 4 ns) in the two schedule checks; transpiler seeds {seeds}.")
    (OUT / "diagnostic_vs_main_schedule.txt").write_text(text + "\n")
    print("\n" + text)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    rows = billed_table()
    in_force_calibration(rows)
    diagnostic_vs_main()
