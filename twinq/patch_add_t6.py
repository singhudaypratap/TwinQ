#!/usr/bin/env python3
"""
patch_add_t6.py

Adds the T6 (n=3) condition to the TWINQ mechanism-diagnostic pipeline.
Run this ON THE SERVER, in ~/uday/twinq, before touching hardware.

What it does (two files, two contained edits each):

1. hardware_rq1_rq2_fractional_v2.py (the driver)
   Adds a "t6" branch to dd_phases() alongside the existing t4/t8/xy4
   branches, using the SAME t2n_phases(n) closed-form function already
   in that file (n=3 -> T6). No other lines touched.

2. hardware_t2n_mechanism_diag_v3.py (the pipeline script)
   Adds one T6 entry to condition_list(), and bumps the hardcoded
   "requires 8 conditions" assertion to 9 (line ~578-579). This makes
   the batch 9 conditions x 10 trajectory points = 90 circuits instead
   of 80. IMPORTANT: this script only reviewed condition_list() and that
   one assertion closely -- there may be OTHER places downstream (window-
   count expectations, analysis scripts, CSV column assumptions) that
   still assume exactly 8 conditions / 80 circuits / 1,760 windows. This
   patch does not attempt to find and fix those. That is exactly why the
   run commands below start with `prepare` (builds + serializes circuits
   locally, no hardware, no QPU time) and NOT `submit` -- inspect the
   printed audit and the manifest before spending any QPU budget.

Idempotent: safe to run twice (checks for the t6 markers before editing).
Makes a .bak copy of each file before writing.
"""

import re
import shutil
import sys
from pathlib import Path

DRIVER = Path("hardware_rq1_rq2_fractional_v2.py")
PIPELINE = Path("hardware_t2n_mechanism_diag_v3.py")


def patch_driver(path: Path) -> bool:
    text = path.read_text()
    if 'method == "t6"' in text:
        print(f"[skip] {path}: t6 branch already present")
        return False

    marker = '    if method == "t8":\n\n        return t2n_phases(\n            4\n        )\n'
    if marker not in text:
        # fall back to a looser match
        marker_loose = re.search(r'    if method == "t8":.*?\n\n', text, flags=re.S)
        raise RuntimeError(
            f"Could not find expected t8 branch verbatim in {path}. "
            f"Refusing to guess -- edit dd_phases() by hand: add\n"
            f'    if method == "t6":\n        return t2n_phases(3)\n'
            f"right after the existing t4 branch."
        )

    replacement = (
        '    if method == "t6":\n\n'
        "        return t2n_phases(\n            3\n        )\n\n"
        + marker
    )
    new_text = text.replace(marker, replacement, 1)

    shutil.copy2(path, path.with_suffix(path.suffix + ".bak"))
    path.write_text(new_text)
    print(f"[ok] {path}: added t6 branch to dd_phases() (backup at {path}.bak)")
    return True


def patch_pipeline(path: Path) -> bool:
    text = path.read_text()
    if '"method": "t6"' in text:
        print(f"[skip] {path}: t6 condition already present")
        return False

    old_assert = (
        "    if len(conditions) != 8:\n"
        '        raise RuntimeError(f"Mechanism diagnostic requires 8 conditions, got {len(conditions)}.")\n'
    )
    new_assert = (
        "    if len(conditions) != 9:\n"
        '        raise RuntimeError(f"Mechanism diagnostic requires 9 conditions, got {len(conditions)}.")\n'
    )
    if old_assert not in text:
        raise RuntimeError(
            f"Could not find the expected 8-condition assertion verbatim in {path}. "
            f"Refusing to guess -- find 'if len(conditions) != 8:' near line 578 and "
            f"change 8 to 9 (and the message) by hand."
        )

    old_t8_entry = '        {"method": "t8", "delta": 0.00, "rq": "MECH"},\n    ]\n    return out'
    new_t8_entry = (
        '        {"method": "t8", "delta": 0.00, "rq": "MECH"},\n'
        '        {"method": "t6", "delta": 0.00, "rq": "MECH"},\n'
        "    ]\n    return out"
    )
    if old_t8_entry not in text:
        raise RuntimeError(
            f"Could not find the expected condition_list() ending verbatim in {path}. "
            f"Refusing to guess -- add a t6 entry by hand inside condition_list():\n"
            '    {"method": "t6", "delta": 0.00, "rq": "MECH"},\n'
            "right before the closing ']  return out'."
        )

    new_text = text.replace(old_assert, new_assert, 1)
    new_text = new_text.replace(old_t8_entry, new_t8_entry, 1)

    shutil.copy2(path, path.with_suffix(path.suffix + ".bak"))
    path.write_text(new_text)
    print(f"[ok] {path}: added t6 to condition_list() and bumped 8->9 assertion (backup at {path}.bak)")
    return True


def main():
    if not DRIVER.exists() or not PIPELINE.exists():
        print(
            f"ERROR: run this from the directory containing both\n"
            f"  {DRIVER}\n  {PIPELINE}\n"
            f"(expected: ~/uday/twinq). Current dir: {Path.cwd()}",
            file=sys.stderr,
        )
        sys.exit(1)

    changed = False
    changed |= patch_driver(DRIVER)
    changed |= patch_pipeline(PIPELINE)

    print()
    if changed:
        print("Patch applied. NEXT STEP: run `prepare` only (no hardware, no QPU time) and")
        print("inspect the printed audit + manifest for anything still assuming 8 conditions / 80")
        print("circuits / 1,760 windows before ever running `submit`. See run commands.")
    else:
        print("Nothing to do (already patched).")


if __name__ == "__main__":
    main()
