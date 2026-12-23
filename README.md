# Graviton scattering in Matrix theory — Arbitrary longitudinal momentum transfer and the emergence of full rotational invariance

**Moshe Rozali · University of British Columbia**

[Manuscript](paper/main.pdf) · [Technical note](supplementary/technical-note.pdf) · [Calculation guide](data/README.md) · [Figures and tables](code/figure-reproduction/README.md) · [Validation](supplementary/validation-report.md)

Rotating the outgoing momenta of two gravitons can change how many D0-branes make up each graviton. What relates the amplitudes before and after the rotation?

In the discrete light-cone quantization (DLCQ) of M-theory the null circle has radius $R_-$ and the total longitudinal momentum is $P^+=N/R_-$. The paper calculates low-energy scattering in BFSS quantum mechanics at each finite matrix size $N$. Scattering from a single D0-brane calibrates the strength of one-constituent exchange. When two distinct transfers lead to the same final pair, the amplitudes interfere. In the first example with unequal final ranks, $(4,1)\to(3,2)$, the ratio of the two products of splitting couplings is $4/\sqrt{3}$. The same comparison determines the splittings at higher ranks.

The calculation assumes that the oscillator expansion controls the current on extended, normalized bound states and that their resolved splittings match a common three-graviton wave. Sections 4 and 5 give the physical arguments for these assumptions. Section 6.1 explains how they affect the amplitude. The software tests the proposed calculation, including the sign of interference. It does not independently measure the bound states.

The ratio in (6.3) compares the first transfer with the coefficients of the long-range interaction in $(2,1)$ and $(3,1)$ elastic scattering. At rank four, (6.4) and (6.5) use angular moments alone to detect changes in the shape of the amplitude. The [worked example](supplementary/technical-note.pdf#page=6) explains how these tests respond to an additional regular term.

Section 7 takes the large-$N$ limit **after** extracting the threshold coefficient at each rank. The operator connecting distinct partitions has a spatial rotation symmetry that also acts on the polarizations. For the two rotated beams of [Table 4](paper/main.pdf#page=43), the rank supports are disjoint. The elastic entries cannot enter either amplitude. Section 8 explains the open question of whether taking $N$ and $R_-$ to infinity at fixed physical momenta before the low-energy limit gives the same result.

## Talk to this paper

This paper is published with an AI agent, following the [Agentic Publication Protocol](https://github.com/LionSR/AgenticPublicationProtocol). Clone it with `git clone https://github.com/mrozali/matrix-graviton-scattering` and open the folder in an AI coding agent to ask questions about the paper and to run its checks. Claude Code, Codex and other agents that read `AGENTS.md` pick up the paper automatically.

## Where to start

- [Sections 2 and 3](paper/main.pdf#page=7) give the kinematics and determine the splitting amplitudes. [Table 3](paper/main.pdf#page=18) summarizes the results and links to each derivation. [Figure 1](paper/main.pdf#page=5) and [Table 2](paper/main.pdf#page=17) compare the two exchanges. [Figure 2](paper/main.pdf#page=5) and [Table 1](paper/main.pdf#page=15) relate the splitting strength to the long-range interaction in elastic scattering. [Figure 3](paper/main.pdf#page=18) shows how two measurements determine the remaining rank-six splittings.
- [Section 4](paper/main.pdf#page=19) constructs the scattering states. [Section 5](paper/main.pdf#page=28) derives constituent exchange and the [long-range interaction](paper/main.pdf#page=32) from the two terms in (4.7) with the same scattering states. Equation (5.3) compares one split with different spectators.
- [Section 6](paper/main.pdf#page=35) discusses possible continuum corrections, derives the scattering amplitude, gives an angular test and compares with supergravity. [Section 7](paper/main.pdf#page=40) derives the large-$N$ rotation symmetry.
- The [technical note](supplementary/technical-note.pdf) starts with a worked rank-four example. Its [guide](supplementary/technical-note.pdf#page=7) locates the detailed calculations. [Section S1.4](supplementary/technical-note.pdf#page=13) explains the falloff at arbitrary fixed rank. For interference and the rotation experiment, start at [Section S4](supplementary/technical-note.pdf#page=31).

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

The core run reproduces Table 4 and all reference files except the exhaustive rank-seven oscillator calculation. Use the more expensive command below to include that calculation. Both runs work in new temporary directories.

~~~sh
./verify.sh full
~~~

The [calculation guide](data/README.md) explains which measurements would change the conclusions, which inputs are held fixed and which results to compare. The [reader checks](supplementary/paper-agent-test.md) give short examples of questions that can be answered from this repository.

## Citation and license

~~~bibtex
@unpublished{RozaliGravitonScattering,
  author = {Rozali, Moshe},
  title = {Graviton scattering in {Matrix} theory --- {A}rbitrary longitudinal momentum transfer and the emergence of full rotational invariance},
  year = {2026},
  note = {Manuscript}
}
~~~

Please cite the manuscript for the physics and the following companion for the calculations.

M. Rozali, *Reproducing graviton scattering and spatial rotations in Matrix theory*, technical note and accompanying software (2026). See [CITATION.cff](CITATION.cff).

The paper describes the collaboration with OpenAI Codex in the acknowledgments. Codex also assisted with the technical note, the software and the reproduction checks. This repository follows the Agentic Publication Protocol 1.1.0.

© 2026 Moshe Rozali. The author's paper, note, software, reference data and documentation are distributed under [CC BY 4.0](LICENSE). [jheppub.sty](paper/jheppub.sty) is © 2013 SISSA Medialab and retains its LaTeX Project Public License, version 1.3 or later. External dependencies retain their own licenses.
