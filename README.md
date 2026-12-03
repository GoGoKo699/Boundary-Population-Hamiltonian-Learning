# Boundary Population Hamiltonian Learning

**How much control at the end of a spin chain is enough to learn the entire chain from its return probability?** Prepare one excitation on the first site, let it evolve, and measure whether it has returned. A known static shift of the first site's energy makes this population measurement sufficient to recover every hopping magnitude and relative site energy.

| Static settings | Exact identification from endpoint population traces |
| --- | --- |
| One prescribed shift $`u`$ with a known bound $`\lVert H-H_{11}I\rVert\le B`$ | A uniform guarantee holds exactly when $`\lvert u\rvert\ge B`$. |
| Zero shift and one known nonzero shift | Every finite irreducible real chain is identifiable. The method uses even derivatives through order $`2n`$ for an $`n`$-site chain. |

A strong shift places more than half the spectral weight of the endpoint on one extremal eigenstate. This makes the return amplitude recoverable by one-sided Fourier factorization of the log intensity. With two settings, the shift instead makes the odd spectral moments appear in differences of even return-probability derivatives. The construction uses the same basis preparation and readout throughout.

Exact identification is compatible with poor finite-time sensitivity. For a fixed nonzero second shift, a fixed chain length, positive lower and upper hopping bounds, and bounded relative site energies, estimating the parameters to accuracy $`\epsilon`$ at fixed confidence from shots restricted to a short window $`[0,T]`$ requires and admits order

```math
\epsilon^{-2} T^{-(4n-2)}
```

shots. The constants depend on the chain class and the detuning. A field at the far endpoint is the worst short-time example.

## Read the science

| Question | Account |
| --- | --- |
| What is prepared, controlled and measured? | [Model and statements](science/model.md) |
| How do the two-shift reconstruction and one-shift threshold work? | [Exact reconstruction](science/reconstruction.md) |
| What does a finite observation window cost? | [Finite data and shot complexity](science/finite-window.md) |
| How do the results relate to spin-chain spectroscopy and phase retrieval? | [Related work](references/RELATED_WORK.md) and [bibliography](references/references.bib) |

## Learn and reproduce

The [Watrous bridge](learning/WATROUS_BRIDGE.md) connects the spectral and measurement formalism to the boundary experiment. The [30 milestones](learning/MILESTONES.md) follow the proofs from one-site return probabilities to the shot bound. The [reading guide](llms.txt) indexes the main claims.

Run the commands in the [verification guide](verification/README.md) to reproduce the finite examples and arithmetic checks.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
