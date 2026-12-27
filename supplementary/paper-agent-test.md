# Reader checks

## Independent reader test, 26 December 2026

A fresh AI agent worked from a clean checkout of commit ef92ee6 without the editing history. It submitted its answers before consulting the worked examples below. It ran the hash checks, the quick suite, the checks against the figures and the polarized quadrupole calculation.

- From (2.8) and (3.6) it obtained the rank-five ratio $4/\sqrt{3}$ and reproduced 2.3094010767585.
- For $(3,1)\to(2,2)$ it obtained $\mathcal A/\pi^4=-3^{7/4}/2$. With 56 and 96 quadrature nodes the calculated value was $-3.41926058543216646$. Separate integration of the moments at $(\ell,\pm)=(3,+)$ and $(12,-)$ gave the same quotient $-0.459279326771845893$.
- It recovered $16/9$ for the double quadrupole at total ranks four, five and seven. The largest forbidden Fourier coefficient was below $10^{-15}$.
- It identified where the order of limits enters (7.3) and why the disjoint beams in Table S1 cannot test the suppression of elastic scattering.

The reader could locate and reproduce these results. Its comments led us to distinguish two ratios in the quick output, correct a comment identifying the exchanged particle and specify the number of terms in the sum for (S5.8). This exercise tested access to the calculations. It did not independently establish the bounds on BFSS scattering states.

## Worked examples

### What distinguishes the rank-five reaction from the rank-four one?

The rank-four outgoing pair is identical, so the two assignments are related by exchange. Figure 1 has unequal outgoing ranks. Equations (3.6) and (3.7) fix the relative phase and magnitude through interference. The second product is larger by 4 divided by the square root of 3. The ratio is for products of couplings, before including the different angular kernels.

### Does changing the spectator change the normalization?

Section S4.2 of the technical note compares the same physical oscillator on two gauge slices. In (S1.12) of the note the same sum of squared spectator weights enters both overlaps and cancels in their ratio. Section S4.2 also checks the equal split of a rank-four graviton. Section 5.3 of the paper then compares the physical splitting current with the one in the effective three-graviton description.

### Why is the pairing with the continuum essential?

A small correction to a wave function can have a large derivative. Equation (5.7) shows that propagation of this derivative returns the small wave itself up to a phase. The bound (C.1) controls its overlap with the outgoing current for $\ell\ge3$. For a finite resonant example see [continuum_pairing.json](../data/continuum_pairing.json).

### What happens for the inelastic quadrupole?

At $\ell=2$ on both external legs the centrifugal barrier alone gives insufficient suppression. After projecting out the rank-$N$ bound state, the inverse supercharge on a shell at separation $L$ costs at most a factor of order $L$. Compared with the incident wavelength this gives a factor $p_0 L$ at short distances. The continuum supplies the two constituent exchanges. The isolated graviton supplies the $s$ channel. See Section 6.2, Appendix C and Section S4.5 of the note. The polarization check tests the resulting decomposition on three examples.

### Would measuring the equal split test for a missing continuum term?

The equal split tests the splitting strength in (3.10). A term regular at the two poles can leave that strength unchanged. The first two angular tests on [p. 7 of the note](technical-note.pdf#page=7) distinguish any addition of the form $p^2(c_0+c_2 x^2)$. Higher angular dependence can escape the two tests. See the [exact coefficients](../data/stretched_review.json) in the crossing record. A test of the physical continuum would require moments determined independently of the two exchange kernels.

### What goes wrong if the oscillator wave is truncated?

For three complex colors, keeping the energy of the wave linear in momentum gives 38/5. The squared current in (B.1) subtracts 53/5. Their difference is −3. See (S3.6) and Section S4.4 of the note. The calculation with the phase of the oscillator ground state gives the same force in (B.2).

### How is the full elastic amplitude recovered?

The subtraction in Section 3.2 removes terms constant or linear in the incident energy at fixed momentum transfer. Appendix B and Section S3.5 of the note show how the Ward identity and the low-energy bound on the continuum exclude a remaining ambiguity. For unequal ranks the force and constituent exchange supply one pole each. For equal ranks the two assignments of the outgoing momenta give both poles from the force.

### Is the rotation symmetry a statement about the complete finite-energy scattering matrix?

At each finite $N$ we take the low-energy limit in a sector of fixed longitudinal momentum $P^+=N/R_-$ on the null circle. We then take the large-$N$ limit of the coefficient. Section 8 explains why this leaves open the opposite order, where we first send $R_-$ and the external ranks to infinity at fixed physical momenta. Section 7 includes unchanged partitions. There are at most two elastic entries per incoming rank in (7.1). The angular singularities are integrable and each entry carries the rank spacing $2/N$, so the elastic contribution vanishes as $1/N$ for smooth wavepackets. The beams of Section S5.3 have disjoint rank supports and test the angular and polarization dependence separately.

### What produces the two columns of Table S1 in the note?

Use the last group of [rotatedcaps.json](../data/rotatedcaps.json), select the row with the desired total rank, and subtract one from both ratios. At rank 24 the rounded answers are 0.34117 and 0.50623. The independent continuum integral is 3.866976716395 × 10⁻¹⁶. It uses the same calculated interaction kernel.
