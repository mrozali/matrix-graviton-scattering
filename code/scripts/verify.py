"""Recompute the paper checks with no saved results in the calculation directory."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SUITE = """stretched_review traceweights elasticward transfer_review external_states surface_contact dimer_matching current_review physical_slice charge_balance column_order displaced_root continuum_pairing local_propagation movingenergy trimercharge trimergeometry rankwords sevenosc sevenfeedback fiveopening sevenmatch seventilt sevenphase sixthforce beamspin rotatedcaps""".split()
# traceweights -> elasticward -> transfer_review use fresh local files in that order.


def check(condition, label):
    if not condition:
        raise SystemExit(f"FAILED {label}")


def compare(actual, saved, key):
    if isinstance(saved, dict):
        check(isinstance(actual, dict) and actual.keys() == saved.keys(), key)
        for label, ref in saved.items():
            compare(actual[label], ref, f"{key}.{label}")
    elif isinstance(saved, list):
        check(isinstance(actual, list) and len(actual) == len(saved), key)
        for i, item in enumerate(saved):
            compare(actual[i], item, f"{key}[{i}]")
    elif isinstance(saved, float):
        # The spring residual comes from finite differences. Its own check uses 4e-9.
        tol = 4e-9 if key == "stretched_review.spring" else 2e-11
        if key.startswith("rotatedcaps[") and any(f in key for f in (".ref", ".series[", ".amplitudes[")):
            tol = 0.0  # even the last nonzero angular term must agree relatively
        check(isinstance(actual, (float, int)) and math.isclose(actual, saved, rel_tol=1e-9, abs_tol=tol),
              f"{key}, saw {actual!r}, expected {saved!r}")
    else:
        check(type(actual) is type(saved) and actual == saved, f"{key}, saw {actual!r}, expected {saved!r}")


def replay(mode):
    if mode == "full":
        names = SUITE
    elif mode == "core":
        names = [name for name in SUITE if name != "sevenosc"]
        print("Skipping the exhaustive rank-seven oscillator contraction only.", flush=True)
    else:
        names = SUITE[:1]
    with tempfile.TemporaryDirectory(prefix="bfss-") as directory:
        base = Path(directory)
        scripts, data = base / "scripts", base / "data"
        scripts.mkdir()
        data.mkdir()
        for source in HERE.glob("*.py"):
            shutil.copyfile(source, scripts / source.name)
        for name in names:
            result = subprocess.run([sys.executable, "-B", "-Werror", str(scripts / (name + ".py"))],
                                    cwd=base, stdout=subprocess.PIPE, check=True)
            out = data / (name + ".json")
            if name == "stretched_review":
                out.write_bytes(result.stdout)
            raw = out.read_bytes()
            reference = (ROOT / "data" / out.name).read_bytes()
            fresh = json.loads(raw)
            compare(fresh, json.loads(reference), name)
            kind = "identical bytes" if raw == reference else "within tolerances"
            print(f"PASS {name} ({kind})", flush=True)
            if name == "stretched_review":
                print("  1292 times the first two tests on 1 and x^2", fresh["crossing"]["regular_response"],flush=True)
                for row in fresh["packets"]:
                    print("  max angular residual for j=5 through 10", row["max_angular_residual"],flush=True)
                    print("  {order} nodes   G2/C21 {elastic[0]}   G3/C31 {elastic[1]}".format(**row))
                    print("  moment quotient q_l^+/- {orientations}   |A|^2/(C21 C31) {ratio}".format(**row))
                    print("  A/pi^4 {amplitude_per_pi4}   circular {circular}".format(**row))
                print("  shifts per A", fresh["crossing"]["moment_shifts_per_A"],
                      "  line integral", fresh["force"]["integral"], flush=True)
        check(set(p.stem for p in data.glob("*.json")) == set(names), "unexpected output set")
        print(f"{len(names)} calculation(s) reproduced.",flush=True)
        tests = ['physicalchecks','rankward','transferpaper']
        if mode in ('core','full'):
            tests.append('polarized_quadrupole')
        for test in tests:
            args = [sys.executable, "-B", "-Werror", str(scripts / (test + ".py"))]
            if mode == "quick" and test == 'transferpaper':
                args.append('--identities')
            subprocess.run(args,cwd=base,check=True)


def hashes():
    entries = (ROOT / "supplementary/SHA256SUMS").read_text().splitlines()
    check(bool(entries), "empty manifest")
    for entry in entries:
        expected, filename = entry.split("  ", 1)
        path = (ROOT / filename).resolve()
        check(path.is_relative_to(ROOT) and path.is_file(), filename)
        check(hashlib.sha256(path.read_bytes()).hexdigest() == expected, filename)
    print(f"Verified {len(entries)} file digests.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["quick", "core", "full", "paper", "hashes"], nargs="?", default="quick")
    mode = parser.parse_args().mode
    check(__debug__, "assertions disabled, unset PYTHONOPTIMIZE")
    if mode == "hashes":
        hashes()
    elif mode == "paper":
        subprocess.run([sys.executable, "-B", str(ROOT / "code/figure-reproduction/build.py")], check=True)
    else:
        replay(mode)
