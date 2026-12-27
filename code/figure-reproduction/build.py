"""Rebuild the inline diagrams, tables and both documents from source in isolation."""
from pathlib import Path
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOCS = [
    ("paper", "main", ["jheppub.sty"], [
        "Figure 1. Intermediate states in (4, 1)", "Figure 2. Elastic scattering of a D0-brane",
        "(a) Long-range interaction", "(b) Constituent exchange",
        "Table 1. Contributions to elastic (A, 1) scattering", "Fig. 2(a) direct interaction",
        "Fig. 2(b) constituent exchange", "Figure 3. Splittings for the example of a rank-six graviton.",
        "Table 2. Graviton splitting from elastic and inelastic scattering.", "Figure 4. (a) The cutoff retains part of the tail",
        "4 A scattering formalism for Matrix theory", "4.2.1 Dressing of the scattering states",
        "4.2.2 The effective interaction", "4.3 The length scales of constituent exchange",
        "The internal size of the gravitons.", "The separation between the gravitons.",
        "5 The three-graviton description of constituent exchange", "5.1 The effective three-graviton description",
        "5.2 From bound-state tails to light-cone perturbation theory", "5.3 Validity of the three-graviton approximation",
        "(5.2)", "(5.3)", "(5.4)", "(5.5)", "(5.6)", "(5.7)",
        "6 The four-graviton amplitude at finite N",
        "6.1 Graviton scattering with arbitrary longitudinal momentum transfer", "6.2 The emergence of crossing symmetry",
        "6.3 Agreement with eleven-dimensional supergravity", "(6.1)", "(6.2)", "(6.3)", "(6.4)",
        "7 Full rotational invariance at large N", "(7.1)", "(7.2)", "(7.3)", "8 Discussion",
        "(A.1)", "(A.2)", "(A.3)", "(B.1)", "(B.2)", "Recovering the full elastic amplitude.",
        "(C.1)", "The continuum in the quadrupole.", "Locality of the full contact interaction.",
        "Reproducing graviton scattering and spatial rotations in Matrix theory"]),
    ("supplementary", "technical-note", [], [
        "Value rounded for display", "Total per color", "Testing the angular distribution",
        "Guide to the calculations", "From a local splitting to the outgoing pair", "(S1.1a)", "(S1.12)", "Corrections as the bound state grows", "(S2.22)", "(S2.23)",
        "(S2.28b)", "(S3.6)", "(S3.10d)", "(S3.11)", "(S3.12)", "(S3.14)", "(S3.15)", "(S3.16)",
        "S3.5 Recovering the elastic amplitude before subtraction", "(S3.18)",
        "Comparing a splitting beside different spectators", "The single graviton in the polarized amplitude", "(S4.4)", "(S4.7)", "(S5.4)",
        "Table S1: Relative deviations", "Accuracy of the two beam integrals.", "S6 Scattering with any number of gravitons"])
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
