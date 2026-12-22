# Reproduction environment

The numerical checks were run on Apple silicon under macOS with CPython 3.14.3. The tested package versions are in [requirements.txt](requirements.txt). A POSIX shell is used by the driver. To set up a new environment, run the following from the top directory.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r environment/requirements.txt
./verify.sh quick
~~~

The script uses the active environment. To choose a different interpreter use, for example, the following command.

~~~sh
PYTHON=.venv/bin/python ./verify.sh core
~~~

The driver sets the BLAS and OpenMP thread counts to one. It runs Python with assertions enabled, bytecode generation disabled and warnings promoted to errors. It requires no network access after installation. To run without a POSIX shell, set the corresponding variables in [verify.sh](../verify.sh) and call the Python driver from the repository root.

~~~sh
python -B -Werror code/scripts/verify.py quick
~~~

## Cost and coverage

- The standard-library check in [physicalchecks.py](../code/scripts/physicalchecks.py) and the hash check require no scientific packages.
- The quick run tests the worked example, signed projections, dimensions, recurrence, pole identities and a sample of orbital moments.
- The core run takes a few minutes on the test machine. It includes angular integrals at 19 ranks and the explicit two-particle spin space.
- The full run repeats the core calculations and also tests all products between the two blocks in the rank-seven oscillator example. On the test machine this additional calculation took about half an hour. Allow for differences in CPU and numerical libraries. The command works on one numerical thread and needs scratch space for the scripts and data.
- The paper check uses TeX Live 2025, pdfTeX 1.40.27, latexmk 4.86a and Poppler pdftotext 26.04.0 on the test machine. Use the [build instructions](../code/figure-reproduction/README.md) if page text differs with a different toolchain.

The archive contains the release sources and reference results. A local environment is separate from the release. The digest check covers only the files listed in the manifest.
