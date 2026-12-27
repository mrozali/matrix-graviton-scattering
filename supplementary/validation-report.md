# Validation of the distributed calculations

Local checks through 26 December 2026 used the environment in [environment/README.md](../environment/README.md). The two PDFs and the numerical calculations were tested separately.

## Documents

Both documents were rebuilt in isolated directories using the distributed sources. The resulting page counts and whitespace-normalized page text matched the supplied PDFs. The paper has 49 PDF pages, with 40 numbered pages of main text including acknowledgments. The technical note has 60 pages, including the fixed-rank argument in Section S1.4 and the propagation estimates in Section S1.5. The build had no unresolved references, missing citations, duplicate labels or overfull boxes. The unmodified JHEP style produces a harmless hyperref warning about the obsolete pagecolor option.

The local audit checked 529 internal links in the paper and 322 in the note, as well as the references between the paper, note, programs and records. Page inspection covered the diagrams, equations, tables and page breaks, including the pages affected by the final edits. The PDFs contain no attachments.

## Reader test

On 26 December 2026 a fresh agent used the repository alone to follow the derivations, check their scope and reproduce selected results. The [reader report](paper-agent-test.md) lists the calculations and distinguishes them from the full numerical replay below.

## Computational coverage

A core replay regenerated 26 numerical records in a new directory. All 26 matched the reference bytes on the test machine. The separate rank-seven oscillator replay reproduced the remaining record byte for byte. Together these runs cover all 27 records. The tests include the following calculations.

- The marked-opening test enumerates 936 choices of daughters and spectator. The projected ratios in the rank-four, rank-five and rank-seven examples agree with 1, 4 divided by the square root of 3, and the square root of 6 respectively. An independent symbolic calculation checks the signed cubic coefficient.
- The rank-four wavepacket calculation gives 1.377837980315538 for the ratio of squared transfer strength to the two force coefficients. The two angular integrations use 56 and 96 nodes. The angular tests on p. 7 of the note use the unreconstructed exchange moments of degrees 3 through 12. We obtained the weights and the two responses to regular terms by exact polynomial integration. Applying the normalized harmonic recurrence separately to the numerical moments gave residuals below 5 × 10⁻⁵⁶ in units of the product of couplings, with 55 decimal digits of working precision. This checks the cancellation for the supplied currents.
- The rank-seven calculation tested 5,832 and 9,720 mixed products in the two external channels. The maximum residual on these products was below 2.1 × 10⁻¹⁵. In the normalization of the local test, omitting the Gauss contribution or the internal derivative in the relevant components gave errors exceeding 5 and 7 respectively.
- The fourth-order energy per connecting string integrates to −1, giving −15/16 for the coefficient of $v^4/r^7$ in (B.2). The calculation using the squared current gives 606/7 − 669/7 = −9 for nine complex colors. The term with the minus sign is the squared current.
- The algebraic check covers both pole strengths for 10,416 changes of partition through total rank 64. The 961 adjacent links refer to a separate check through parent rank 64.
- For $(4,1)\to(3,2)$, $(3,1)\to(2,2)$ and $(5,2)\to(4,3)$ we checked the two exchange residues and the polarized quadrupole in Section S4.5 of the note. After subtracting the three exchanges from (6.2), the largest Fourier coefficient incompatible with a quadratic contact interaction was below $10^{-14}$ in units of $p^2g_Fg_I^*$.
- The five dimensions of the pure graviton multiplet add to 52,920. In the spin calculation the largest absolute discrepancy of the transported overlap was below 4 × 10⁻¹⁵.
- At 19 ranks the largest change in either beam ratio between the lower orders of angular quadrature and the 256-node reference was below 3 × 10⁻¹⁴. The continuum integral gives 3.866976716395 × 10⁻¹⁶. All twelve relative deviations round to the values printed in Table S1 of the note. At rank 768 the first beam gives −6.530, −6.530 and −6.528 in units of 10⁻¹¹ at 96, 156 and 256 nodes. We therefore quote three digits.

## Reproduction criteria

The driver compares every key, list length and exact field. The numerical tolerances are relative 10⁻⁹ and absolute 2 × 10⁻¹¹, with an absolute allowance of 4 × 10⁻⁹ for one finite-difference spring residual. For the small nonzero angular amplitudes, the series terms and the continuum reference it uses the relative tolerance alone. Additional assertions inside the programs test the identities and negative controls. The digest manifest checks file integrity independently.

## Scope

The oscillator calculations test the operators and wave corrections. The propagation tests use controlled examples. Sections S1.4 and S2.5 of the note derive the bound-state tails and current estimates using fixed-rank threshold results. Sections S3.5 and S4.5 treat the full elastic amplitude and the inelastic quadrupole analytically. The programs evaluate selected consequences, including the polarized exchange residues and angular moments. The two beam integrals use the derived kernel and disjoint rank supports. They do not independently test the suppression of elastic entries or the opposite order of limits discussed in Section 8.
