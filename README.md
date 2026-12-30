# Low-energy graviton scattering in Matrix theory — Locality, crossing symmetry and full rotational invariance

**Moshe Rozali · University of British Columbia**

[arXiv:2612.45425](https://arxiv.org/abs/2612.45425) · [Manuscript](paper/main.pdf) · [Technical note](supplementary/technical-note.pdf) · [Calculation guide](data/README.md) · [Figures and tables](code/figure-reproduction/README.md) · [Validation](supplementary/validation-report.md)

Rotating the outgoing momenta of two gravitons can change how many D0-branes make up each graviton. What relates the amplitudes before and after the rotation?

In the discrete light-cone quantization (DLCQ) of M-theory the null circle has radius $R_-$ and the total longitudinal momentum is $P^+=N/R_-$. The paper calculates low-energy scattering in BFSS quantum mechanics at each finite matrix size $N$. Scattering from a single D0-brane calibrates the strength of one-constituent exchange. When two distinct transfers lead to the same final pair, the amplitudes interfere. In the first example with unequal final ranks, $(4,1)\to(3,2)$, the ratio of the two products of splitting couplings is $4/\sqrt{3}$. The same comparison determines the splittings at higher ranks.

At fixed $N$, the leading amplitude agrees with tree-level eleven-dimensional supergravity for both elastic and inelastic scattering. In the inelastic quadrupole the single rank-$N$ bound state gives the $s$ channel, while the continuum gives the $t$ and $u$ channels. The same gravitational coupling governs all three.

The [worked example](supplementary/technical-note.pdf#page=2) compares the first transfer with the long-range force in $(2,1)$ and $(3,1)$ elastic scattering. At rank four, the tests on [p. 4](supplementary/technical-note.pdf#page=4) and [p. 7](supplementary/technical-note.pdf#page=7) of the note use angular moments to detect a change in shape independently of the overall normalization. The scripts evaluate the derived kernels.

Section 7 takes the large-$N$ limit **after** extracting the leading low-energy amplitude at each rank. For smooth wavepackets the elastic entries in the rank sum contribute at order $1/N$. The limiting amplitude is invariant under spatial rotations of both momenta and polarizations. [Table S1](supplementary/technical-note.pdf#page=57) illustrates this with two rotated beams whose incoming and outgoing rank supports are disjoint. Section 8 asks whether decompactifying first at fixed physical momenta gives the same result.


## Talk to this paper

This repository follows the [Agentic Publication Protocol](https://github.com/LionSR/AgenticPublicationProtocol). Clone it with `git clone https://github.com/mrozali/matrix-graviton-scattering` and open the folder in an AI coding agent. The [reader guide](AGENTS.md) identifies the equations, physical inputs and calculation checks relevant to each result.

For example, ask how a single graviton in the $s$ channel emerges from a calculation of constituent exchange, or why further breakup is subleading even without an energy gap.
## Where to start

- [Sections 2 and 3](paper/main.pdf#page=6) give the kinematics and determine the splitting amplitudes. [Table 2](paper/main.pdf#page=17) summarizes the results and links to each derivation. [Figure 1](paper/main.pdf#page=4) compares the intermediate states in the three exchange channels. [Figure 2](paper/main.pdf#page=14) and [Table 1](paper/main.pdf#page=14) relate the splitting strength to the long-range interaction in elastic scattering. [Figure 3](paper/main.pdf#page=16) shows how two measurements determine the remaining rank-six splittings.
- [Section 4](paper/main.pdf#page=18) constructs the scattering states. [Section 5](paper/main.pdf#page=27) derives constituent exchange and the [graviton propagator](paper/main.pdf#page=30). [Appendix B](paper/main.pdf#page=44) calculates the long-range interaction using the same states. Both calculations start from (4.7).
- [Section 6](paper/main.pdf#page=33) gives the complete amplitude, checks crossing symmetry and compares with supergravity. [Section 7](paper/main.pdf#page=39) derives the large-$N$ rotation symmetry.
- The [technical note](supplementary/technical-note.pdf) opens with a [guide](supplementary/technical-note.pdf#page=1). [Section S1.4](supplementary/technical-note.pdf#page=13) derives the large-distance tail at fixed rank and [Section S1.5](supplementary/technical-note.pdf#page=14) follows the wave through fusion. [Equation (S1.12)](supplementary/technical-note.pdf#page=16) isolates the complex tail coefficient $A_{ab}$ with a chosen spectator.
- [Section S2.5](supplementary/technical-note.pdf#page=24) derives the current bounds as the internal sizes grow. [Section S3.5](supplementary/technical-note.pdf#page=42) recovers the full elastic amplitude. [Section S4.5](supplementary/technical-note.pdf#page=50) separates the bound state and continuum in the quadrupole. [Section S5](supplementary/technical-note.pdf#page=54) includes the angular measure and polarization rotations. [Section S6](supplementary/technical-note.pdf#page=59) extends the scattering formalism to any fixed number of gravitons.

## Run the checks

The smallest check uses Python's standard library only.

~~~sh
python3 -B code/scripts/physicalchecks.py
~~~

It counts 936 choices of daughters and spectator, integrates the two original traces at real angles for three reactions and checks the dimensions of the rotation multiplet. For the numerical checks install the packages in the [environment guide](environment/README.md). Run the following from the top directory.

~~~sh
./verify.sh hashes
./verify.sh quick
./verify.sh core
./verify.sh paper
~~~

The core run reproduces Table S1 of the note and all reference files except the exhaustive rank-seven oscillator calculation. Use the more expensive command below to include that calculation. Both runs work in new temporary directories.

~~~sh
./verify.sh full
~~~

The [calculation guide](data/README.md) explains which measurements would change the conclusions, which inputs are held fixed and which results to compare. The [reader checks](supplementary/paper-agent-test.md) give short examples of questions that can be answered from this repository.

## Citation and license

~~~bibtex
@misc{RozaliGravitonScattering,
  author = {Rozali, Moshe},
  title = {Low-energy graviton scattering in {Matrix} theory --- {L}ocality, crossing symmetry and full rotational invariance},
  year = {2026},
  eprint = {2612.45425},
  archivePrefix = {arXiv},
  primaryClass = {hep-th},
  url = {https://arxiv.org/abs/2612.45425}
}
~~~

Please cite the manuscript for the physics and the following companion for the calculations.

M. Rozali, *Reproducing graviton scattering and spatial rotations in Matrix theory*, technical note and accompanying software (2026). See [CITATION.cff](CITATION.cff).

The acknowledgments describe the author’s collaboration with OpenAI Astra. OpenAI Codex assisted with the technical note, software and reproduction checks. This repository follows the Agentic Publication Protocol 1.1.0.

© 2026 Moshe Rozali. The author's paper, note, software, reference data and documentation are distributed under [CC BY 4.0](LICENSE). [jheppub.sty](paper/jheppub.sty) is © 2013 SISSA Medialab and retains its LaTeX Project Public License, version 1.3 or later. External dependencies retain their own licenses.
