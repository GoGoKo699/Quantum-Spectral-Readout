# Spectral readout for clustered source weights

The cost of reading a weighted energy law depends on where the source places its mass. Concentrating the mass in narrow energy windows localizes the fine-resolution statistical corrections. The windows can overlap, have unknown centers and weights, and contain arbitrarily many eigenvalues. The estimator reconstructs the whole law, including mass outside the windows.

## 1. Result and resource bounds

Use the [original two Hamiltonian interfaces](model.md) for $`\|H\|\leq1`$ and independent copies of an arbitrary $`\rho`$. Write $`\mu=\mu_{H,\rho}`$. For $`0<\epsilon\leq 1/4`$, use a dyadic terminal spacing $`h_L=\Theta(\epsilon)`$ chosen with a sufficiently small constant. Define

```math
K_s=\min\{L,\max\{1,\lceil\log_2s\rceil\}\},\qquad
B_L(s,\eta)=1+K_s^2+\eta(L-K_s)^2.
```

Suppose $`s\geq1`$ intervals of length at most $`\epsilon`$ contain $`1-\eta`$ of the mass or more, for $`0\leq\eta\leq1`$. The same theorem holds for length at most a fixed constant times $`\epsilon`$, with constants depending on that factor.

| Input about the windows | Fresh source copies | Total controlled evolution time or normalization-one block-encoding queries | Maximum Hamiltonian cost on one retained specimen |
|---|---:|---:|---:|
| Upper bounds $`s,\eta`$ supplied | $`O(\epsilon^{-2})`$ | $`O(\epsilon^{-2}B_L(s,\eta))`$ | $`O(\epsilon^{-1})`$ |
| Only $`\epsilon`$ supplied | $`O(\epsilon^{-2})`$ | $`O(\epsilon^{-2}B_L(s,\eta))`$ in expectation and on the constant-success event, for every such cover | $`O(\epsilon^{-1}\log(2L))`$ |

Both versions return a finite classical probability law within $`W_1`$ error $`\epsilon`$ with probability at least $`2/3`$. The adaptive version has a deterministic total-cost cap $`O(\epsilon^{-2}L^2)`$, even when its pilot estimate fails. These statements charge the pilot, the Hamiltonian calls in both directions when used, and all fresh copies. Source preparation, oracle construction and known gates follow the [original accounting](resources.md). The maximum per-specimen cost in the adaptive version comes from repeated pilot clocks. The output grid and exact probability projection are the same as in the [general algorithm](multilevel_algorithm.md#7-a-genuine-finite-probability-measure-and-its-classical-cost).

For fixed $`s`$, the cost is $`O(\epsilon^{-2})`$ when $`\eta=O(L^{-2})`$. For general inputs it is $`O(\epsilon^{-2}L^2)`$ at the same $`O(\epsilon^{-2})`$ copy count. The [two-atom copy lower bound](lower_bounds.md#7-unknown-source-copies-an-elementary-sharp-exponent) already makes this copy order worst-case optimal on classes containing arbitrary two-atom laws. The result gives an upper bound on the interaction cost for a concentrated law.

## 2. Localizing a fine correction

Use clock size $`M_\ell=2^\ell`$ and spacing $`h_\ell=2^{-\ell}`$. Replace the median of three by the median of five. For an underlying energy $`\lambda`$, one decoded readout has tail $`O(\min(1,h_\ell/r))`$ at distance $`r`$. Three of the five must fail for the median to fail. The [retained-source coupling](multilevel_algorithm.md#3-exact-coupling-from-retaining-the-same-system) makes the clock outcomes independent conditional on the latent phase. Including deterministic rounding of each decoded value by $`O(h_L)`$ gives

```math
\Pr\{|Z_\ell-\lambda|\ge r\mid\text{latent phase}\}
\le C\min\{1,(h_\ell/r)^3\}.
```

This bound applies to both interfaces. In the normalized block-encoding model, the cosine of the walk phase is the latent energy by the [exact pushforward identity](multilevel_algorithm.md#92-the-weighted-measure-is-preserved-exactly). Keep the enlarged walk register, including the Hermitianization flag and encoding ancillas, through both medians. Reset only the clock. At either sign of the walk phase the tail bound uses the same energy, so conditioning on energy instead of phase preserves the inequality. The cost of the pair is $`O(h_\ell^{-1})`$ in either interface.

For a common latent energy, let $`D_\ell(x)=\mathbf1\{Z_\ell^+\leq x\}-\mathbf1\{Z_{\ell-1}^-\leq x\}`$. A nonzero correction requires at least one of the two readouts to reach $`x`$ from $`\lambda`$. Its conditional second moment is at most $`C\min\{1,(h_\ell/|x-\lambda|)^3\}`$. Moreover,

```math
\int_{-1}^1 \mathbb E[D_\ell(x)^2\mid\lambda]\,dx
=\mathbb E[|Z_\ell^+-Z_{\ell-1}^-|\mid\lambda]\le C h_\ell .
```

Assign covered mass to disjoint measurable pieces, each contained in one of the windows $`I_i`$. Let their masses be $`p_i`$, and decompose the second moment into $`A_\ell(x)`$ from the covered mass and $`E_\ell(x)`$ from the remaining mass. The latter has integral at most $`C\eta h_\ell`$. For the covered part,

```math
\begin{aligned}
\int_{-1}^1\sqrt{A_\ell(x)}\,dx
&\le C \sum_{i=1}^s\sqrt{p_i}
 \int_{-1}^1\min\{1,(h_\ell/\mathrm{dist}(x,I_i))^{3/2}\}\,dx\\
&\le C' h_\ell\sum_{i=1}^s\sqrt{p_i}
\le C' h_\ell\sqrt{s}.
\end{aligned}
```

The middle integral is at most the window length plus a constant times $`h_\ell`$, since the exponent $`3/2`$ is greater than one and $`\epsilon=O(h_L)`$. This argument also covers atoms exactly on a window boundary. The windows appear only in the variance analysis.

## 3. Allocating coarse and fine samples

Write $`K=K_s`$ and $`m=L-K`$. Use independent batches of paired samples. For $`1\leq\ell\leq K`$, take

```math
n_\ell=\left\lceil A\epsilon^{-2}h_\ell\min\{(\ell+1)^2,K\}\right\rceil.
```

For $`\ell=K+r`$, with $`1\leq r\leq m`$, take

```math
n_\ell=\left\lceil A\epsilon^{-2}h_\ell
 \left[\sqrt{s h_\ell}+\eta\min\{(r+1)^2,m\}\right]\right\rceil .
```

Here $`A`$ is a sufficiently large absolute constant. For the coarse levels use the integrated second moment $`O(h_\ell)`$ and add variances before taking a square root as in the general proof. For any integer $`q\geq1`$,

```math
\sum_{j=1}^q \frac1{\min\{(j+1)^2,q\}}
\leq \sum_{j=1}^\infty (j+1)^{-2}+1.
```

The coarse expected integrated error is therefore $`O(\epsilon/\sqrt A)`$. At the fine levels, under the square root of the total pointwise variance, treat the covered terms by summing their square roots and keep the remaining terms summed before taking their square root. This gives the bound

```math
\sum_{\ell>K}\frac1{\sqrt{n_\ell}}\int_{-1}^1\sqrt{A_\ell(x)}\,dx
  +\left(2\sum_{\ell>K}\frac1{n_\ell}\int_{-1}^1 E_\ell(x)\,dx\right)^{1/2}
=O(\epsilon/\sqrt A).
```

Indeed, the first term is bounded by a constant times $`\epsilon A^{-1/2}\sum_{\ell>K}(s h_\ell)^{1/4}`$, which is a bounded geometric series because $`s h_K\leq1`$ whenever $`K\lt L`$. The second uses the inverse-allocation sum with $`q=m`$. If $`\eta=0`$, this term vanishes. Since these are variance bounds for the full $`D_\ell`$, every paired sample retains its ordinary signed correction and the telescope has the correct expectation on the entire law.

The coarse copy count uses $`\sum_\ell h_\ell(\ell+1)^2=O(1)`$. The fine count uses $`s h_K\leq1`$ and $`\sum_{r\geq1}2^{-r}(r+1)^2=O(1)`$. Thus the full copy count is $`O(\epsilon^{-2})`$. Multiplying each level count by its cost $`O(h_\ell^{-1})`$ gives:

- Coarse levels contribute $`O(\epsilon^{-2}K^2)`$.
- The supported part of the fine allocation contributes $`O(\epsilon^{-2})`$ by geometric summation.
- The remainder contributes $`O(\epsilon^{-2}\eta m^2)`$.
- Rounding sample counts to integers adds $`O(h_L^{-1})`$.

The terminal decoded law has bias $`O(h_L)`$ by the uniform tail. Take the constant in $`h_L`$ small and $`A`$ large so Markov's inequality gives failure probability at most $`1/12`$ for the ideal main estimator, conditional on any valid allocation. Projection to a probability CDF at most doubles the error to the terminal law. Using the biased terminal law only in this last comparison yields the claimed $`W_1`$ guarantee. With $`K=L`$ the same coarse allocation gives the improved general cost, without a fine part.

## 4. Learning the allocation from a pilot

The pilot uses only $`\epsilon`$. Set $`\theta=c/L^2`$ for a fixed small constant $`c>0`$. Partition $`[-1,1]`$ into regular bins of width at most $`\epsilon`$ and comparable to it. Use dyadic widths for finite decoding. On each pilot specimen, run a robust clock of size $`O(\epsilon^{-1})`$ for $`O(\log(2L))`$ repetitions. The ordinary tail bound lets the probability of an error of size at least $`\epsilon`$ be bounded by a fixed number below $`1/2`$ for each repeat, uniformly conditional on the latent phase. Its median then satisfies the stronger bound $`\Pr(|Y-\lambda|>\epsilon\mid\lambda)\leq\theta`$. Use the same finite decoding for every pilot and take the constants large enough to absorb rounding. The pilot uses $`P=\Theta(\epsilon^{-1}/\log(2L))`$ copies, so its total cost is $`O(\epsilon^{-2})`$.

Let $`J=O(\epsilon^{-1})`$ be the number of bins. Hoeffding's inequality and a union bound over bin unions give, for every integer $`k\leq J`$,

```math
\Pr\left(\sup_{U:\,\#\text{bins}(U)\leq k}|\widehat\nu(U)-\nu(U)|>\theta\right)
\leq 2(J+1)^{k+1}\exp(-2P\theta^2),
```

where $`\nu`$ is the pilot output law. Choose the largest $`k_{\max}`$ for which the displayed bound is at most $`1/(100L^2)`$. If even $`k=1`$ fails this test, use the generic schedule without a pilot. Asymptotically $`k_{\max}=\Theta(\epsilon^{-1}/[L^5\log(2L)])`$.

For each $`1\leq k\leq k_{\max}`$, let $`U_k`$ be the $`k`$ empirically heaviest bins. Expand them by $`\epsilon`$ in both directions and intersect with the energy range. A true energy outside the expanded union produces an outcome in $`U_k`$ with probability at most $`\theta`$. On the simultaneous pilot event, the expanded union therefore has at most the following leakage:

```math
\widehat\eta_k=\min\left\{1,\frac{1-\widehat\nu(U_k)+\theta}{1-\theta}\right\}.
```

Every expanded bin has length $`O(\epsilon)`$. Choose the allocation with the least $`B_L(k,\widehat\eta_k)`$ among these possibilities and the generic $`B_L=1+L^2`$ option. Use independent specimens in the main run. On the pilot event, the selected bound is valid for the actual source, so the main estimator has its conditional error guarantee.

To see the cost consequence, suppose any $`s`$ windows of length $`\epsilon`$ cover $`1-\eta`$ of the true mass. Their expansions by $`\epsilon`$ are covered by $`O(s)`$ grid bins. This pilot bin union has probability at least $`1-\eta-\theta`$. If its number of bins is within $`k_{\max}`$, the corresponding empirical top bins cover at least as much empirical mass. Hence $`\widehat\eta_k\leq\eta+O(\theta)`$ and $`K_k\leq K_s+O(1)`$. This gives cost $`O(\epsilon^{-2}B_L(s,\eta))`$ with only $`O(\epsilon^{-2})`$ cost from the additive estimate error. If the number is too large, then $`s=\Omega(k_{\max})`$ and $`K_s=\Theta(L)`$ asymptotically. The generic option already gives the bound. The bounded remaining range of tolerances changes only the constant.

Thus the same pilot event bounds the selected cost against every admissible cover. The generic option enforces the stated deterministic cap, so the small-probability pilot failure contributes $`O(\epsilon^{-2})`$ to the expected cost. Both pilot and main runs use the same controlled evolution or exact normalized block interface. The per-specimen interaction increases for the pilot because it repeats the finest scale to certify small tail mass.

## 5. Scope, precision and comparison

The original weak-access assumptions remain in force. There are no stage-dependent source replacements within a pair, no supplied source preparation unitary and no restriction on the number of internal eigenvalues of a window. Bounds apply to fresh copies of one fixed source and to controlled Hamiltonian calls at the stated normalization. Smaller intrinsic window widths, known isolated support or different output requirements may permit special-purpose methods with lower costs.

For an explicit implementation, round the allocation coefficients upward to constant relative accuracy or to the next integer on the sample counts. Pilot leakage estimates can use upward rational bounds. The pilot sorts bin counts, and the main signed output uses the original exact rational CDF projection. The number of clock outcomes and known control operations remains $`\widetilde O(\epsilon^{-2})`$ apart from source/oracle-dependent gates. Use the deterministic cap and the [original telescoping implementation-error bound](multilevel_algorithm.md#8-finite-accuracy-operations-and-source-perturbation) to make the combined run's classical record differ by at most $`O(L^{-2})`$ in total variation. This precision preserves the expected adaptive cost under the deterministic cap. For an approximately prepared source, the algorithm adapts to that source's window profile and output bias relative to the intended source obeys the original Wasserstein stability bound.

Single-scale robust QPE on fresh specimens costs $`O(\epsilon^{-3})`$ total interaction for a generic full-law guarantee at $`O(\epsilon^{-2})`$ copies. [Scali et al.](https://arxiv.org/abs/2510.14744v2) provide closely related ensemble-based QPE and evaluate sparse reconstruction in $`W_1`$ on physics examples. Their sampling argument in Appendix B concerns a single-scale histogram. [Dutkiewicz, Terhal and O'Brien](https://doi.org/10.22331/q-2022-10-06-830) achieve inverse-precision total evolution for estimating weighted-signal phase locations with overlap promises. That task does not require recovering arbitrary unknown weights in $`W_1`$. The [broader comparison](../references/related_work.md) credits distribution-valued multilevel estimation and coherent spectral-law learning. The added statement here is a charged, instance-dependent interaction bound for the complete weighted law and the two supplied Hamiltonian interfaces.
