# Rebuild the paper, figures and tables

Run the check from the repository root.

~~~sh
./verify.sh paper
~~~

[build.py](build.py) copies only the required sources into fresh temporary directories and runs latexmk with pdfLaTeX. It checks for unresolved references, multiply defined labels and overfull boxes. It then compares the page count and whitespace-normalized text of each rebuilt PDF with the distributed copy. An exact byte match is unnecessary because PDF timestamps and identifiers can change.

- Figure 1 is an inline TikZ diagram in [main.tex](../../paper/main.tex). It shows the two intermediate triples in the rank-five reaction.
- Figure 2 is also drawn in [main.tex](../../paper/main.tex). The rows of Table 1 match panels (a) and (b). Equation (3.4) equates the cubic coefficients from the two panels in the Ward identity. Appendix C implements this comparison with wavepackets.
- Table 2 evaluates (2.5)–(2.7) for $(4,1)\to(3,2)$. One unit of longitudinal momentum is transferred in the $t$ channel and two in the $u$ channel. The rotation parameters are $\sqrt{3/8}$ and $-1/\sqrt{6}$.
- Figure 3 uses inline TikZ. Set $A=6$ in (3.9) and take $k=1,2$ in succession. The two segments in each bar have lengths proportional to the daughter ranks. The arrows label the experiments that compare adjacent splittings.
- Table 3 collects the results of Sections 2 and 3. To check the relative weight of the two exchanges, solve (3.6) for $U_2/U_1$ and use (2.7) with $d_i^2=1-r_i^2$. For the ranks in Table 2 the ratio is $4/\sqrt{3}$, as in (3.7).
- The rows of Table 4 are the two entries of each selected rank's *ratios* field in [rotatedcaps.json](../../data/rotatedcaps.json), minus one. The last group uses 256 nodes. The retained comparison in [transferpaper.py](../scripts/transferpaper.py) checks the printed precision of all twelve values. Run the core or full check to regenerate the input.
- The rank-four comparison, individual oscillator mode energies and rank-seven tests in the [technical note](../../supplementary/technical-note.tex) use the records listed in the [data guide](../../data/README.md).

To make new PDFs yourself, copy the contents of the paper directory and the source of the technical note into separate working directories. In the corresponding directories run the commands below.

~~~sh
latexmk -norc -pdf -halt-on-error main.tex
latexmk -norc -pdf -halt-on-error technical-note.tex
~~~

The two bibliographies are inline. The paper uses the distributed JHEP style and standard TeX Live packages including TikZ. The technical note uses the article class. No downloaded figures, external databases or shell escape are required.

## Status of every figure and table

The diagrams and tables of the paper are typeset in its LaTeX source, so there is no separate plotting script. `reproduced` means that the listed command ran and agreed, and the column Content says what it covers. Rebuilding a diagram does not test the physics it shows.

| Item | Content | Command | Inputs | Output | Status |
|---|---|---|---|---|---|
| Figure 1 | the two exchanges in $(4,1)\to(3,2)$, TikZ in `paper/main.tex` | `./verify.sh paper` | `paper/main.tex` | rebuilt pdf in a temporary folder, text compared | reproduced |
| Figure 2 | elastic scattering of a D0-brane, TikZ in `paper/main.tex` | `./verify.sh paper` | `paper/main.tex` | as above | reproduced |
| Figure 3 | the splittings at rank six, TikZ in `paper/main.tex` | `./verify.sh paper` | `paper/main.tex` | as above | reproduced |
| Table 1 | the two contributions to elastic scattering | `./verify.sh core` (records `elasticward`, `transfer_review`) | none | compared with `data/elasticward.json`, `data/transfer_review.json` | reproduced |
| Table 2 | the two exchanges in $(4,1)\to(3,2)$. The check covers the two rotation parameters, the other rows are definitions | `python3 code/figure-reproduction/quick_checks.py` | none | printed | reproduced |
| Table 3 | summary of Sections 2 and 3. The checks cover the relative weight of the two exchanges and, through the pole strengths, the general splitting. The other rows are derived in the text and have no script | `./verify.sh quick` | none | printed | reproduced |
| Table 4 | the two rotated beams at six ranks | `python3 code/figure-reproduction/quick_checks.py` from the stored record, `./verify.sh core` recomputes it | `data/rotatedcaps.json` | printed, and compared with the record | reproduced |

## Quick claim checks

`python3 code/figure-reproduction/quick_checks.py` uses the standard library only, takes about a second and compares numbers of the paper with closed formulas and stored records. The entries below give what to expect.

| Claim | Paper | Command | Expected | Evidence |
|---|---|---|---|---|
| Two interfering exchanges fix the relative weight of the couplings | (3.7), Table 3 | `quick_checks.py`, and `python3 -B code/scripts/physicalchecks.py` for the real-angle calculation | $\sqrt{16/3}=2.309401$, and `U2/U1 from real angles 2.3094010767585` | closed formula, and integration at real angles that does not use it |
| Transfer at rank four against two elastic measurements | (6.3) | `quick_checks.py`, `./verify.sh quick` recomputes it | `1.37783798031553768` at 56 and 96 nodes, against $9\sqrt6/16$ | stored record and fresh integration with the supplied currents |
| Both pole strengths agree with supergravity for every change of partition | (1.1) | `./verify.sh quick` | `residues for 10416 changes of partition`, through total rank 64 | exact algebra with the derived couplings |
| Five representations of $SO(9)$ fill one of $SO(10)$ | Section 7 | `quick_checks.py` | `450 + 2772 + 8748 + 18018 + 22932 = 52920` | Weyl dimension formula |
| The two rotated beams approach the same limit | (7.5), Table 4 | `quick_checks.py` | twelve deviations as printed, from `0.34117` at rank 24 to `-6.528e-11` at rank 768 | stored record of the derived threshold kernel, at 256 polar nodes. At $N=768$ the first entry is $-6.530$, $-6.530$ and $-6.528\times10^{-11}$ at 96, 156 and 256 nodes, so its fourth digit is not converged |

What no script checks: the tails of the normalized bound states, the uniformity of the current estimates on the extended states and the matching in the physical continuum. These are assumptions of the paper (Section 6.1), and a successful run does not test them. `python3` stands for the interpreter of the environment, see [`../../environment/README.md`](../../environment/README.md). `./verify.sh paper` also needs latexmk with pdfLaTeX, and `pdftotext`.
