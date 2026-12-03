# Related work

## Learning a chain from its boundary

[Burgarth, Maruyama and Nori](https://doi.org/10.1103/PhysRevA.79.020305) use a complex return amplitude obtained from the endpoint spin's coherence with the vacuum. Their recurrence from the boundary spectral data to the couplings is the spectral-to-Jacobi step used here. [Sone and Cappellaro](https://doi.org/10.1103/PhysRevA.95.022335) study the nearest-neighbor exchange model with site fields using time traces of the probe's transverse spin observables. The present measurement is the same endpoint occupation test in every trial. Its second setting changes an on-site energy, and the derivative contrast extracts moments from two intensity traces. [Zhang and Sarovar](https://doi.org/10.1103/PhysRevLett.113.080401) provide the broader system-identification setting for processing time traces of restricted observables.

[Liu et al.](https://arxiv.org/abs/2610.02157) obtain a single-probe learning protocol for a wider class of spin systems with fast local controls and a reference backbone. That interface permits actively implemented state transfer and supports precision guarantees under different resources. The short-time cost here applies to two fixed Hamiltonian settings with endpoint population readout and compares adaptive and fixed choices of interrogation time within this interface.

## Inverse Jacobi data and the missing phase

The classical [inverse Jacobi results of Gesztesy and Simon](https://doi.org/10.1007/BF02788147) reconstruct a matrix from its boundary spectral measure or two suitably related eigenvalue spectra. A population return trace supplies only the Fourier transform of the autocorrelation of the boundary spectral measure. Spectral differences may repeat, and the spectrum itself is absent from the input. The rank-one moment contrast and the detuning threshold bridge this gap.

[Bloom's homometric pair](https://doi.org/10.1016/0097-3165(77)90013-9) gives two finite point sets with exactly the same difference multiset. Assigning equal masses realizes these as two boundary spectral measures via the Jacobi recurrence. Scaling, centering and undoing the known bias produces the six-site ambiguity inside the same centered norm bound. The two-operator sign construction gives a worst-case ambiguity for every chain length of at least two.

## Minimum phase from a physical detuning

[Huang, Eldar and Sidiropoulos](https://doi.org/10.1109/TSP.2016.2601291) show that a dominant first impulse enforces minimum phase in Fourier intensity recovery. One-sided factorization of the log spectrum is the ingredient used here. In the spin-chain experiment the shift is a rank-one Hamiltonian change. It supplies no known impulse in the output signal. The eigenvalues and boundary weights both change. Schur complementation proves that the shift forces an unknown extremal atom to dominate exactly in the stated worst-case control regime, and the norm-controlled family proves sharpness.

See the [setup and claims](../science/model.md) and [exact proof](../science/reconstruction.md) for the access assumptions and corresponding statements.
