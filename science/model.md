# Model and statements

An excitation placed at the end of a spin chain usually leaves the measured site. Its return probability records energy differences, weighted by the endpoint's overlap with the eigenstates. Different spectra can produce the same weighted differences. A static local shift changes both the energies and the overlaps. The two effects provide information that is absent from an unbiased return trace.

## Controls and data

The chain has $`n\ge2`$ sites. In the single-excitation basis $`|1\rangle,\ldots,|n\rangle`$, the Hamiltonian is real symmetric and tridiagonal. Write $`b_j=H_{jj}`$ and $`J_j=H_{j,j+1}=H_{j+1,j}`$. All hoppings are nonzero. A diagonal sign change that fixes $`|1\rangle`$ makes all $`J_j\gt 0`$ without changing any experiment. Adding a scalar multiple of the identity changes only a global phase. We use $`b_1=0`$ throughout.

Each trial prepares $`|1\rangle`$, evolves for a calibrated time $`t\ge0`$ under $`H+uQ`$, and measures the endpoint occupation. The projector is $`Q=|1\rangle\langle 1|`$, and $`u`$ is a calibrated real energy shift held constant during the trial. A successful return has probability

```math
P_u(t)=\left|\langle 1|e^{-it(H+uQ)}|1\rangle\right|^2.
```

In a spin implementation the trial requires a known single excitation at site 1 and the other sites in the reference occupation. The preparation and the population measurement are ideal. Measurements consume the trial. The protocol uses fresh independent shots, requires no endpoint coherence quadratures, and applies no operations in the chain interior.

## What the data determine

- **Two settings.** Setting $`u=0`$ and any one known nonzero $`u`$ determine $`b_2,\ldots,b_n`$ and $`J_1,\ldots,J_{n-1}`$ for every such chain. The reconstruction uses even derivatives of the two probability functions up to order $`2n`$. The largest derivative used at zero bias is order $`2n`$.
- **One setting.** If $`\|H\|\le B`$ is known in the centered convention, one prescribed $`u`$ is uniformly identifying precisely for $`|u|\ge B`$. At all smaller absolute detunings there are distinct chains in the same norm ball with identical entire traces. At six sites the ambiguity can persist beyond spectral reflection.
- **Short-window estimation.** At fixed $`n`$ and fixed nonzero bias, take a compact parameter box with $`|b_j|\le A`$ and $`0\lt J_{\min}\le J_j\le J_{\max}`$, where $`A\gt 0`$. For sufficiently small $`T\gt 0`$ and target sup-norm accuracy $`\epsilon`$, the worst-case shot cost at constant confidence is $`\Theta(\epsilon^{-2}T^{-(4n-2)})`$. The upper bound uses predetermined times in the two settings. The lower bound allows adaptive selection of either setting and any time at most $`T`$.

The [exact reconstruction](reconstruction.md) treats return probabilities as available to arbitrary precision. Since these are finite trigonometric sums, an exact open time interval already determines the whole trace. The [finite-data analysis](finite-window.md) gives determinate sample sets and explains why an open short interval does not imply a small number of Bernoulli trials. At the single-setting threshold the extremal weight is strictly above one half, but it can approach one half when hopping magnitudes have no lower bound.

The results identify a static one-excitation Hamiltonian. They do not identify interactions that act invisibly in that sector, and the short-window bound assumes the stated preparation and readout rather than unknown calibration or decoherence.
