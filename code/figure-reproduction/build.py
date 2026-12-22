"""Rebuild the inline diagrams, tables and both documents from source in isolation."""
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOCS = [
    ("paper", "main", ["jheppub.sty"], [
        "Figure 1. Two ways of scattering", "Figure 2. Elastic scattering of a D0-brane",
        "(a) Long-range interaction", "(b) Constituent exchange",
        "Table 1. Contributions to elastic (A, 1) scattering", "Table 2. The two exchanges in", "Fig. 2(a) direct interaction",
        "Fig. 2(b) constituent exchange", "Figure 3. Splittings of a rank-six graviton.",
        "Table 3. Graviton splitting from elastic scattering.", "Relative weight of the two exchanges",
        "4 Scattering states in Matrix theory", "The splitting current.", "The Born–Oppenheimer expansion.",
        "4.2.1 Dressing of the scattering states", "Virtual string excitations.",
        "Internal excitations of the gravitons.", "4.2.2 The effective interaction",
        "4.3 The length scales of constituent exchange",
        "The internal size of the gravitons.", "The separation between the gravitons.",
        "5 Constituent exchange and the long-range interaction",
        "5.1 Spectator independence of the splitting amplitude", "5.2 The three-graviton intermediate state",
        "5.3 The emergence of the graviton propagator",
        "The local splitting amplitude.", "Propagation through the full Matrix theory continuum.",
        "5.4 The long-range interaction of dressed gravitons",
        "Internal motion.", "Relative motion.", "(5.8)", "(5.12)", "(B.1)", "(B.2)", "(B.7)",
        "6 The scattering amplitude and comparison with supergravity",
        "6.1 Possible continuum corrections to the leading amplitude",
        "6.2 The angular distribution after momentum transfer",
        "7 Emergence of full rotational invariance", "8 Discussion",
        "(5.3)", "(5.11)", "(6.1)", "(6.2)", "(6.3)", "(6.4)", "(6.5)", "(6.6)", "(6.7)", "(6.8)",
        "(7.4)", "(7.5)", "Table 4. Relative deviation", "3.867", "(B.9)", "(D.1)", "(D.2)", "(A.3)", "(A.5)", "(A.6)", "(E.1)", "(E.2)", "(E.3)", "(E.4)", "(E.5)",
        "Reproducing graviton scattering and spatial rotations in Matrix theory"]),
    ("supplementary", "technical-note", [], [
        "Value rounded for display", "Total per color", "1.377837980315538",
        "Guide to the calculations", "Testing the angular distribution", "Accuracy of the two beam integrals.", "(S1.1a)", "(S2.28b)", "(S3.6)", "(S4.4)", "(S5.4)"])
]


def pages(filename):
    result = subprocess.check_output(["pdftotext", "-layout", str(filename), "-"], text=True)
    return [" ".join(s.split()) for s in result.split("\f") if s.strip()]


def build(folder, stem, extra, markers):
    source = ROOT / folder
    with tempfile.TemporaryDirectory(prefix="bfss-tex-") as directory:
        work = Path(directory)
        for name in [stem + ".tex", *extra]:
            shutil.copyfile(source / name, work / name)
        run = subprocess.run(["latexmk", "-norc", "-pdf", "-interaction=nonstopmode",
                              "-halt-on-error", stem + ".tex"], cwd=work, text=True,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if run.returncode:
            raise SystemExit(run.stdout[-4000:])
        log = (work / (stem + ".log")).read_text(errors="replace")
        for marker in ["undefined references", "undefined citations", "multiply defined", "Overfull"]:
            if marker in log:
                raise SystemExit(f"Please inspect {stem}.log for {marker}")
        filename = stem + ".pdf"
        fresh = pages(work / filename)
        reference = pages(source / filename)
        if fresh != reference:
            raise SystemExit(f"{filename} differs in normalized page text. Check TeX and Poppler versions.")
        for label in markers:
            found = [i for i, page in enumerate(fresh, 1) if label in page]
            if not found:
                raise SystemExit(f"{filename} missing {label}")
            print(f"  {label} (PDF p. {found[0]})")
        print(f"PASS {filename} ({len(fresh)} pages, matching extracted text)")


if __name__ == "__main__":
    for doc in DOCS:
        build(*doc)
