# Finite time windows and sampling

The [reconstruction](reconstruction.md) uses noiseless Taylor coefficients. This page gives a fixed-time finite design and quantifies the cost of learning from independent binary return measurements when the available window is short. The statements use known chain length $`n\ge2`$, a fixed calibrated nonzero detuning $`u`$, and the endpoint population measurement at both settings.

## A fixed design with two probabilities per time

Assume $`b_1=0`$, $`|b_j|\le b_{\max}`$ and $`0\lt J_{\min}\le J_j\le J_{\max}`$. Treat the parameters $`(J_j^2,b_{j+1})_{j=1}^{n-1}`$ as a compact box. Choose distinct fractions $`0\lt r_1\lt \cdots\lt r_{n-1}\le1`$ and sample both traces at $`t_j=Tr_j`$. For a sufficiently small positive $`T`$, these $`2n-2`$ exact probability values determine the parameters uniquely on the whole box.

To see this, form the values of $`(P_0(t)-1)/t^2`$ and $`(P_u(t)-P_0(t))/t^4`$ at these times. Each function is analytic in $`t^2`$ near zero. Interpolate each on the nodes $`t_j^2`$ by a polynomial of degree at most $`n-2`$. Its coefficients estimate the first $`n-1`$ coefficients of that function. In the original traces these are $`[t^{2k}]P_0`$ and $`[t^{2k+2}](P_u-P_0)`$ for $`1\le k\le n-1`$. Let $`F_T`$ map the chain parameters to the interpolated coefficients, and let $`F`$ map them to the true Taylor coefficients.

The remainder after truncating each analytic function at degree $`n-2`$ is $`O(T^{2n-2})`$ in the sampled values, uniformly including parameter derivatives. This follows from the uniformly convergent power series of the finite matrix exponential on the compact parameter box. Interpolation rescales the coefficient of degree $`j`$ by $`T^{-2j}`$, with constants set by the fixed nodes $`r_j^2`$. Thus $`F_T-F`$ has derivative norm $`O(T^2)`$ uniformly. The triangular moment and path reconstruction gives a global bound $`\|\theta-\theta'\|_\infty\le L\|F(\theta)-F(\theta')\|_\infty`$ on the box, since the denominators contain only fixed nonzero detuning and products of hoppings bounded away from zero. For $`T`$ small enough, the interpolated map then satisfies

```math
\|F_T(\theta)-F_T(\theta')\|_\infty\ge \frac{1}{2L}\|\theta-\theta'\|_\infty.
```

An exact inversion fits the actual finite-time probability model on the parameter box. Using the interpolated coefficients directly as Taylor coefficients would retain an approximation error. The required number of scalar values equals the dimension of the parameter space and is minimal among continuous, fixed designs on a box with nonempty interior. For a smaller number, a continuous injection on the interior would contradict invariance of domain after padding the outputs by zeros.

## A sharp short-window shot exponent

Fix $`n`$, the bounds above, the nonzero detuning, and two settings $`0,u`$. Allow any time in $`[0,T]`$ in each independently prepared trial. For sufficiently small $`T`$, the shot complexity to estimate every chain parameter to accuracy $`\epsilon`$ in maximum norm at fixed confidence is

```math
\Theta\bigl(\epsilon^{-2}T^{-(4n-2)}\bigr).
```

For the lower bound, assume the parameter family includes an interval of site energies about zero and a common admissible positive hopping. The asymptotic constants may depend on the fixed chain length, the bounds and the detuning. This short-window statement holds for sufficiently small $`\epsilon`$ and does not address scaling at growing chain length or controls that grow with $`1/T`$.

For the upper bound, use the fixed design and estimate the probability at each setting and time from repeated return measurements. For small $`T`$, the probability of no return is uniformly $`O(T^2)`$ by the expansion of the matrix exponential. To make the normalized data error $`O(\epsilon)`$, it is enough to estimate each raw probability to $`O(\epsilon T^{2n})`$, because the worst amplification from the division and interpolation steps is $`O(T^{-2n})`$. Bernstein's inequality gives this precision with $`O(\epsilon^{-2}T^{-(4n-2)}\log(n/\alpha))`$ trials per setting, for failure probability at most $`\alpha`$ by a union bound. Minimize the maximum error in the normalized data over the compact model. The true chain is a candidate, and the lower Lipschitz bound on $`F_T`$ bounds the fitted parameter error. A positive hopping floor makes the error guarantees for $`J_j^2`$ and $`J_j`$ equivalent up to constants.

For the lower bound, use two chains with the same fixed hoppings, all site energies zero except the last, and $`b_n=\delta`$ or $`-\delta`$. Their unshifted traces coincide by the alternating-sign transformation followed by reversal of the sign of the Hamiltonian. The first boundary moment that depends on $`b_n`$ has order $`2n-1`$, because a closed walk must reach site $`n`$, wait there, and return. With $`P_u^+`$ and $`P_u^-`$ denoting the two biased returns, the first differing coefficient is

```math
[t^{2n}](P_u^+-P_u^-)=
\frac{8(n-1)(-1)^{n-1}u\delta}{(2n)!}\prod_{j=1}^{n-1}J_j^2.
```

Analyticity and smooth dependence on $`\delta`$ therefore give $`|P_u^+(t)-P_u^-(t)|\le C|\delta|t^{2n}`$ uniformly for small times and $`\delta`$. The no-return probability is at least $`ct^2`$ for nonzero small $`t`$ in either chain, since its quadratic coefficient is $`J_1^2\gt 0`$. The return probability is at least one half in this range. The relative entropy of two Bernoulli laws with parameters $`p,q`$ is at most $`(p-q)^2/[q(1-q)]`$. Each trial therefore contributes at most $`C'\delta^2T^{4n-2}`$ to the relative entropy between the two experiments. The same bound applies conditionally on prior outcomes when the setting and time are chosen adaptively. Summing by the relative-entropy chain rule and using the total-variation bound from Pinsker's inequality gives a constant-error testing lower bound of $`\Omega(\delta^{-2}T^{-(4n-2)})`$ trials. Taking $`\delta`$ a fixed multiple of $`\epsilon`$ reduces estimation to this test.

## Finite recovery from an exact time grid

A separate finite-data argument applies to either the two-setting or the one-setting identifiability result. Suppose $`\|H\|\le B`$ in the centered gauge. Each trace is a finite sum of exponentials at energy-gap frequencies with at most $`M=n(n-1)+1`$ distinct terms. Choose a grid spacing $`0\lt \Delta\lt \pi/[2(B+|u|)]`$ and observe at $`t=k\Delta`$ for $`0\le k\lt 2M`$. This spacing maps all possible signed gap frequencies injectively to points on the unit circle. If two trace candidates agree on the sampled grid, their difference is an exponential sequence of at most $`2M`$ distinct grid frequencies that vanishes at the first $`2M`$ times. The square Vandermonde submatrix on its first samples is nonsingular, so every coefficient of the difference is zero. This argument handles repeated gaps within one trace by combining their coefficients. It proves exact finite identifiability even without a hopping floor. The Vandermonde argument supplies no uniform noise conditioning near frequency collisions.
