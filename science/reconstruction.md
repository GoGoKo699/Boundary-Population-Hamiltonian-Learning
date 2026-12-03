# Reconstruction from boundary populations

Consider a real symmetric tridiagonal Hamiltonian $`H`$ on an $`n`$-site open chain. Write its site energies as $`b_j`$ and its positive hoppings as $`J_j`$. A diagonal change of basis fixes the hopping signs, and subtracting a scalar energy fixes $`b_1=0`$. The protocol prepares one excitation at site 1 and measures its return to that site after evolution. Let $`e_1`$ be the first basis vector and $`Q=|e_1\rangle\langle e_1|`$. With a known static detuning $`u`$ at the measured site, the return probability is

```math
P_u(t)=|\langle e_1,e^{-it(H+uQ)}e_1\rangle|^2.
```

The time coordinate and detuning are calibrated. All results concern the single-excitation Hamiltonian in the stated basis and gauge.

## Two settings at any nonzero detuning

Set $`m_j=\langle e_1,H^j e_1\rangle`$ and $`m_j^{(u)}=\langle e_1,(H+uQ)^j e_1\rangle`$. The rank-one expansion of the two resolvents gives the formal moment relation

```math
M_u(z)=\frac{M(z)}{1-uzM(z)},\qquad M(z)=\sum_{j\ge0}m_jz^j,
\qquad M_u(z)=\sum_{j\ge0}m_j^{(u)}z^j.
```

Indeed, each insertion of $`uQ`$ contributes $`uz`$ and splits the surrounding path into boundary moments. The two real traces have the even coefficients

```math
[t^{2k}]P_u(t)=(-1)^k\sum_{j=0}^{2k}
\frac{(-1)^j m_j^{(u)}m_{2k-j}^{(u)}}{j!\,(2k-j)!}.
```

The coefficient $`[t^{2k}]P_0`$ contains $`2(-1)^km_{2k}/(2k)!`$ plus a polynomial in moments through $`m_{2k-1}`$. To find the next odd moment, subtract the two traces. In $`[t^{2k+2}](P_u-P_0)`$ the moment $`m_{2k+2}`$ cancels. The terms involving $`m_{2k+1}`$ come from $`m_{2k+2}^{(u)}`$, where its coefficient is $`2u`$, and from the product of $`m_{2k+1}^{(u)}`$ with $`m_1^{(u)}=u`$. Their combined coefficient is

```math
\frac{4k(-1)^k u}{(2k+2)!}.
```

The remaining terms depend only on $`u`$ and moments through $`m_{2k}`$. Starting with $`m_0=1`$ and $`m_1=0`$, alternate the even step and the odd step for $`k=1,\ldots,n-1`$. The last required term is $`[t^{2n}](P_u-P_0)`$, which yields $`m_{2n-1}`$. The coefficient of $`t^2`$ in the contrast is zero.

The site parameters can be read off from these moments by counting closed walks from site 1. The first walk length that crosses bond $`j`$ and returns is $`2j`$. The only walk of that length that uses the bond contributes $`\prod_{i\le j}J_i^2`$. The first walk length that also waits on site $`j+1`$ is $`2j+1`$. Its contribution is $`b_{j+1}\prod_{i\le j}J_i^2`$. All other terms use parameters recovered in earlier steps. Both pivots are nonzero because the chain is irreducible. Equivalently, one can compute the Jacobi coefficients by orthogonalizing the monomials in the recovered endpoint spectral measure.

## Exact one-setting threshold with a known norm bound

Suppose $`n\ge2`$ and the centered Hamiltonian satisfies $`\|H\|\le B`$ with $`B\gt 0`$. A single preset detuning $`u`$ identifies every such chain if and only if $`|u|\ge B`$.

First take $`u\ge B`$. Write the biased matrix in block form with measured-site energy $`u`$, tail matrix $`D`$, and coupling vector $`v`$. The largest eigenvalue $`\lambda_*`$ of the biased matrix is strictly greater than $`u`$ because $`v\ne0`$. Strict interlacing for an irreducible Jacobi matrix gives $`\lambda_{\max}(D)\lt B`$. The Schur complement and normalization of the associated eigenvector give

```math
\lambda_*-u=v^\top(\lambda_*I-D)^{-1}v,
\qquad
w_*^{-1}=1+v^\top(\lambda_*I-D)^{-2}v
\le1+\frac{\lambda_*-u}{\lambda_*-\lambda_{\max}(D)}\lt 2,
```

where $`w_*`$ is its weight at the measured site. The return amplitude after shifting the largest eigenvalue to zero takes the form

```math
A(t)=w_*+\sum_{j\ne *}w_j e^{i(\lambda_*-\lambda_j)t},\qquad w_*\gt \tfrac12.
```

The normalized nonconstant part of this sum has total Fourier weight $`(1-w_*)/w_*\lt 1`$. Thus the power series for $`\log A`$ about its constant term converges absolutely in the Fourier coefficients, and its only nonconstant frequencies are positive. From $`\log P_u=\log A+\overline{\log A}`$, retain the positive frequencies and half the constant to recover $`\log A`$. Exponentiation recovers $`A`$ and its finitely supported spectral measure. The measured-site expectation of the biased Hamiltonian is the known number $`u`$, which sets the energy origin after the extreme eigenvalue was shifted to zero. Orthogonal polynomials give the biased Jacobi matrix. Subtracting $`uQ`$ recovers $`H`$.

For $`u\le-B`$ use the lowest eigenvalue, or apply the positive argument to the sign-reversed Hamiltonian conjugated by the alternating diagonal signs. Factoring the logarithm in this proof is the minimum-phase method. The detuning makes an unknown spectral atom dominate, which implements the method using only the available Hamiltonian control. [Huang, Eldar, and Sidiropoulos, IEEE Transactions on Signal Processing 64, 6105–6117 (2016)](https://www.weizmann.ac.il/math/yonina/sites/math.yonina/files/publications/Phase%20Retrieval%20from%201D%20Fourier%20Measurements.pdf)

For the converse, take any $`|u|\lt B`$. Choose a centered irreducible Jacobi matrix $`C`$ with $`\|C\|\lt B-|u|`$ and a nonzero site energy away from site 1. With $`S=\operatorname{diag}(1,-1,1,\ldots)`$, the distinct matrix $`C'=-SCS`$ retains positive hoppings and the same norm. Both

```math
H=C+u(I-Q),\qquad H'=C'+u(I-Q)
```

are centered and obey the norm bound. Applying the advertised detuning gives $`C+uI`$ and $`C'+uI`$. Their amplitudes agree in modulus at every time, because the scalar shift changes only the overall phase and the sign reversal conjugates the centered amplitude. This construction works for every $`n\ge2`$.

There are also zero-detuning ambiguities beyond a common energy shift and spectral reflection. The supports $`\{0,1,4,10,12,17\}`$ and $`\{0,1,8,11,13,17\}`$, each with weights $`1/6`$, share the fifteen positive gaps $`\{1,2,3,4,5,6,7,8,9,10,11,12,13,16,17\}`$. Their return intensities have the same constant and the same cosine coefficients. The supports are neither translates nor reflections of each other, and both measures give irreducible Jacobi matrices. [Bloom, Journal of Combinatorial Theory, Series A 22, 378–379 (1977)](https://doi.org/10.1016/0097-3165(77)90013-9)

Even at the threshold the dominant weight is strictly larger than one half for each irreducible chain. It can approach one half across different chains. For instance, at $`u=B`$ take a two-site chain with $`b_2=B-\eta`$ and $`J_1^2=B\eta`$ for $`0\lt \eta\lt B`$. The centered norm is $`B`$ and the dominant weight tends to one half as $`\eta\downarrow0`$. The exact threshold therefore supplies no uniform dominance margin at equality without a hopping floor.
