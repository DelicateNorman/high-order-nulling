# What was checked

## Definition and sources

The optical model is an ideal lossless coherent combiner at one wavelength. It collects all modes obeying an exact amplitude null for every position angle. We optimize a leading coefficient at fixed order before taking the large-order limit. This does not optimize signal-to-noise, practical exposure time or high-order throughput at a fixed angular separation.

The primary sources listed in the note include the optical subspace model, the Taylor hierarchy at specified geometry, recent single-mode optimization at finite separation and a related least-squares design criterion. Searches covered nulling interferometry, mode sorting, coronagraphic throughput, high-order Taylor nulls and discrimination designs. Nearby Physics Commons questions included PC-90048 on concentration under defocus and PC-6814 on random-phase electron probes. No match was identified. This is a limited search.

## Analytic checks

- The angular reduction keeps both opposite frequencies except for frequency zero. Finite azimuth sampling through degree 2n reproduces the entire projection problem. A rim, a filled disk and the explicit order-two optimum test the normalization.
- A plain Chebyshev comparison fails to give uniform convergence at the center. The filtered trial treats that region separately. The angular derivative estimate also covers unit radius by setting the phase equal to the angle on the half circle.
- At even order the quadrature includes a node at zero. At odd order it uses internal Legendre nodes. The sign of the highest moment correction was checked against moment determinants. Small positive interior mass beats the rim for each n above one. Too much interior weight can lose throughput.
- The lower asymptotic uses a fixed constant divided by the square root of n for sufficiently large orders. The finite checks also use other values of the mixing parameter. They verify identities independently of the choice that optimizes the asymptotic trial.

## Calculation checks

1. The 34 two-sided intervals use integer data. The moment solve is enclosed at 13n+240 bits. The uniform bound adds a nonnegative contact polynomial and uses absolute cosine coefficients. No grid-based maximum is needed. The widest archived interval spans six units of 10^(-10).
2. Exact integer determinant ratios independently check lower bounds at orders 2 through 24. Projections onto Cartesian monomials on finite planar arrays check four angles per order through order 10 in floating point.
3. The quadrature identity agrees with rational determinants in 439 modes through order 40. A separate direct construction uses Jacobi roots, explicit weights and QR for eleven orders up to 201. It puts 60% of the weight inside the rim to test the formula away from the optimizing regime.
4. Eighteen rejected records include wrong node order, missing rim, nonpositive weights, wrong sum, wrong type or size, shifted claims in both directions, and changed arrays with the old bounds.
5. A fresh numerical search for orders 2, 3, 4, 8, 17, 32 and 64 produced records that passed the same independent certificate test.

The high-order intervals cannot decide the limit. Arbitrary-order arguments require independent mathematical review.
