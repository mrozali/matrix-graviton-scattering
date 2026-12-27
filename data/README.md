# Guide to the calculations

Each record links to the script with the same base name. The [driver](../code/scripts/verify.py) creates a temporary directory, copies the Python sources into it and starts with an empty data directory. Use the driver because individual file-producing modules expect this scratch layout. They do not read the reference data as inputs. In particular, the interpolation, elastic calculation and rank-four comparison share the freshly produced records in that order.

## Results to check first

| Question | Calculation | What to look for |
|---|---|---|
| What sets the phase of the two routes? | [physicalchecks.py](../code/scripts/physicalchecks.py) | The ordinary trace and supertrace give positive ratios 1, 2.3094010767585 and 2.4494897427832. Changing the relative sign doubles the first contribution in the projected identity. |
| How do the elastic calibrations propagate? | [rankward.py](../code/scripts/rankward.py) | The signed cubic projection, the rank-five ratio and 961 successive links through parent rank 64. Its final orbital test concerns the degree of a harmonic on the nine-sphere in Section S5.1 of the note. |
| How many residues and entries are tested? | [transferpaper.py](../code/scripts/transferpaper.py) | Both routes for 10,416 changes of unordered pair to total rank 64, even angular eigenvalues through degree 16 and all 12 printed deviations in Table S1 of the note. |
| Does the single-graviton contribution agree for all polarizations? | [polarized_quadrupole.py](../code/scripts/polarized_quadrupole.py) | Section 6.2 and Section S4.5 of the note. In the three examples the singlet difference is $16/9$. After subtracting the three exchanges, the script checks the angular dependence of the remainder in all 256 relative polarization states. |
| What detects a regular addition? | [stretched_review.json](stretched_review.json) | In the crossing record, angular_weights gives the two rows for 1292 times the tests N₅ and N₆ on p. 7 of the note. The regular_response matrix multiplies the coefficients of 1 and x², with the same factor of 1292 on the left. In each wavepacket record, max_angular_residual is the largest absolute unscaled test in units of the coupling product for degrees 5 through 10. |
| Are the rotated beams equally normalized? | [rotatedcaps.json](rotatedcaps.json) | Each group gives the continuum integral, the individual powers of the dot product and both discrete sums. The arrays of ratios use the same continuum denominator. |

The first four scripts print their results. The core and full checks run all four. The 27 JSON files below are regression checks. Some names use short labels for the two- and three-D0 states. All physical conventions are those of the paper.

## Normalizations, Sections 2, 3 and 6

| Record and source | Calculation |
|---|---|
| [stretched_review](stretched_review.json) · [source](../code/scripts/stretched_review.py) | Worked example on pp. 2–7 of the note. Hamiltonian, finite inverse, response, contact test, force and wavepacket measurements at two quadrature orders. |
| [traceweights](traceweights.json) · [source](../code/scripts/traceweights.py) | Angular weight at unit radial exponent, including two logarithmic moments. |
| [elasticward](elasticward.json) · [source](../code/scripts/elasticward.py) | Solve for the two couplings using harmonics of degrees three through twelve. |
| [transfer_review](transfer_review.json) · [source](../code/scripts/transfer_review.py) | Independent rational interpolation, two force coefficients and the mixed amplitude. |
| [external_states](external_states.json) · [source](../code/scripts/external_states.py) | Graded exchange, identical final pair, circle normalization and conversion of the gravitational amplitude. |
| [fiveopening](fiveopening.json) · [source](../code/scripts/fiveopening.py) | Relative sign and gauge normalization for the four openings in Figure 1. |

## The current and the common three-center wave, Sections 4 and 5

| Record and source | Calculation |
|---|---|
| [current_review](current_review.json) · [source](../code/scripts/current_review.py) | Polarized Gram tensor of the large source, and the error when terms are omitted. |
| [physical_slice](physical_slice.json) · [source](../code/scripts/physical_slice.py) | Compare tangent vectors and covectors including the return through the gauge orbit. |
| [charge_balance](charge_balance.json) · [source](../code/scripts/charge_balance.py) | Drift terms from the density, gauge rotation and change of oscillator coordinates. |
| [trimercharge](trimercharge.json) · [source](../code/scripts/trimercharge.py) | Binary supercharge recursion on specified internal inputs. |
| [trimergeometry](trimergeometry.json) · [source](../code/scripts/trimergeometry.py) | Effect of displacing the oscillator along a growing rank-three matrix configuration. |
| [rankwords](rankwords.json) · [source](../code/scripts/rankwords.py) | Both orders of color multiplication in the variation of the charge, including the longitudinal cancellation. |
| [sevenosc](sevenosc.json) · [source](../code/scripts/sevenosc.py) | Exhaustive rank-seven calculation. Both external pairs, all sixteen charges and all products across the two blocks. This file is regenerated only in the full run. |
| [sevenfeedback](sevenfeedback.json) · [source](../code/scripts/sevenfeedback.py) | Power counting for mixed slow terms and an order beyond the cancellation as a control. |
| [dimer_matching](dimer_matching.json) · [source](../code/scripts/dimer_matching.py) | Split a rank-two state beside two different spectators. The detector field implements the weights of (S1.12) in the note. |
| [sevenmatch](sevenmatch.json) · [source](../code/scripts/sevenmatch.py) | Two descriptions of the same matrix point and the orientation of the filled fermion line. |
| [seventilt](seventilt.json) · [source](../code/scripts/seventilt.py) | Projected precision, volume factor and transverse slice in Section S4.2 of the note. |
| [sevenphase](sevenphase.json) · [source](../code/scripts/sevenphase.py) | Local phase of a product of polar-projected frames and a seventh-order example. |
| [continuum_pairing](continuum_pairing.json) · [source](../code/scripts/continuum_pairing.py) | Ordered time integrals with both signs. Includes a resonant example showing why a divided source alone is insufficient. |
| [local_propagation](local_propagation.json) · [source](../code/scripts/local_propagation.py) | Endpoint and cutoff-derivative checks for the passage from a local current to a propagated wave. |
| [surface_contact](surface_contact.json) · [source](../code/scripts/surface_contact.py) | Trace of the contact terms and the deficit after projection onto measured angular moments. |

## The force, Appendix B

| Record and source | Calculation |
|---|---|
| [column_order](column_order.json) · [source](../code/scripts/column_order.py) | Successive corrections to the scattering wave and the phase equation. |
| [displaced_root](displaced_root.json) · [source](../code/scripts/displaced_root.py) | Shift of momentum and the effect of omitting one excited component. |
| [movingenergy](movingenergy.json) · [source](../code/scripts/movingenergy.py) | Section S3.3 and (B.2). The fourth-order energy per connecting string integrates to −1. Dividing by the integral of the radial profile, 16/15, gives −15/16. |
| [sixthforce](sixthforce.json) · [source](../code/scripts/sixthforce.py) | Occupation basis and sixteen-charge comparison for the quadratic velocity response. At nine complex colors the difference is 606/7 − 669/7 = −9. |

## Spatial rotations, Section 7 and Section S5 of the note

| Record and source | Calculation |
|---|---|
| [beamspin](beamspin.json) · [source](../code/scripts/beamspin.py) | Two 256-state registers, graded exchange, spin transport and the overlap of actual graviton polarizations. |
| [rotatedcaps](rotatedcaps.json) · [source](../code/scripts/rotatedcaps.py) | Continuum integral and both rotated experiments at 19 ranks, with 96, 156 and 256 polar nodes. |

The other [Python modules](../code/scripts) supply the Clifford matrices, oscillator operators, color actions, slice maps and integration routines used by these tests. There are no external wave-function files. The estimates on normalized states are analytic. See Sections S1.4 and S2.5 for the tails and uniform bounds at fixed $N$, Section S3.5 for the full elastic amplitude and Section S4.5 for the continuum in the inelastic quadrupole. The numerical records test specific consequences of these arguments.
