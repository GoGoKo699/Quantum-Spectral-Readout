# Quantum Spectral Readout

**A classical energy distribution from independent quantum source copies, with separately charged source and Hamiltonian resources.**

Given a Hermitian operator $`H`$ with $`\|H\|\le1`$ and a source state $`\rho`$, the target is the complete source-weighted energy law

```math
\mu_{H,\rho}(B)=\mathrm{Tr}[\rho E_H(B)].
```

The source may be mixed and may have coherence between different energies. The algorithm receives fresh independent copies; it needs no source-preparation unitary, inverse, purification, or reflection. It returns a finite classical probability measure $`\widehat\mu`$ whose Wasserstein distance from the true law is at most $`\epsilon`$, with probability at least $`2/3`$.

## Main result

The protocol uses repeated phase measurements on each retained specimen to couple coarse and fine energy estimates. A multilevel estimator combines those pairs, and an exact isotonic projection converts its signed intermediate output into normalized, nonnegative probabilities.

For rational $`0\lt \epsilon\le1/4`$, the proved upper bounds are:

| Resource | Achieved bound |
|---|---:|
| Independent copies of $`\rho`$ | $`O(\epsilon^{-2})`$ |
| Total controlled-Hamiltonian interaction time | $`O(\epsilon^{-2}\log^2(1/\epsilon))`$ in general |
| Exact normalization-one block-encoding queries, as an alternative interface | $`O(\epsilon^{-2}\log^2(1/\epsilon))`$ in general |
| Evolution time or block queries while retaining one specimen | $`O(\epsilon^{-1})`$ for a fixed allocation and main samples, $`O(\epsilon^{-1}\log\log(1/\epsilon))`$ for adaptive pilot samples |
| Classical output size | $`O(\epsilon^{-1}\log^2(1/\epsilon))`$ bits |
| Classical processing | $`\widetilde O(\epsilon^{-2})`$ bit operations |

The [clustered-spectrum theorem](science/clustered_spectra.md) improves the total interaction bound when $`s`$ windows of width $`O(\epsilon)`$ contain at least $`1-\eta`$ of the source's spectral mass. Write $`L=\Theta(\log(1/\epsilon))`$ and $`K=\min\{L,\max\{1,\lceil\log_2s\rceil\}\}`$. The cost is

```math
O\!\left(\epsilon^{-2}[1+K^2+\eta(L-K)^2]\right).
```

For a fixed number of windows and $`\eta=O(L^{-2})`$, the total Hamiltonian cost is $`O(\epsilon^{-2})`$. The estimator returns the full law, including the mass outside those windows. A charged pilot can obtain the same instance-dependent bound in expectation and on the success event without knowing $`s`$, $`\eta`$, or the window locations. The generic bound remains a deterministic cost cap.

Controlled evolution is explicitly supplied, and time means the sum of absolute interaction durations across all experiments. Block-encoding queries are counted separately from physical time and gate count. The [model](science/model.md) and [upper-bound proof](science/multilevel_algorithm.md) account for state preparation, oracle construction, known gates, workspace, and finite-accuracy implementation.

An additional $`O(b)`$ bit operations handles a binary rational tolerance encoded in $`b`$ bits; the table's bound concerns the subsequent reconstruction. The proof makes this preprocessing explicit by rounding the tolerance down to a dyadic power.

A complementary lower bound holds even when the source is known and freely reversible:

```math
T,\ Q_H=\Omega\!\left(\frac{\min\{d,\epsilon^{-1}\}}{\epsilon}\right).
```

Thus the Hamiltonian precision exponent is optimal, up to logarithmic factors, in the worst case when $`d=\Omega(\epsilon^{-1})`$. A separate two-level family proves $`\Omega(\epsilon^{-2})`$ source copies are necessary. These are coordinatewise worst-case statements from different hard families; they do not establish a joint tradeoff for every input. The [lower-bound chapter](science/lower_bounds.md) treats arbitrary classical probability outputs, inverse queries, adaptive controls, and summed parallel interaction costs.

## What the distribution answers

On the same success event, every 1-Lipschitz function $`f`$ obeys

```math
\left|\int f\,d\widehat\mu-\mathrm{Tr}[\rho f(H)]\right|\le\epsilon.
```

The classical output can therefore answer later smooth energy questions without further quantum queries. This interpretation and the reusable-output feature are established ideas in spectral estimation. Wasserstein accuracy does **not** by itself guarantee accurate sharp spectral projectors, rare-event relative errors, or low-temperature relative partition functions. The [interpretation](science/interpretation.md) explains both the useful observables and these limitations.

## Contribution and relationship to prior work

The upper proof uses established phase estimation, nondemolition measurements, distribution-valued multilevel Monte Carlo, and isotonic regression. Li–Liao–Yang's spectral sampling and distribution estimation already imply the generic coherent-source Hamiltonian-query exponent. Scali and collaborators demonstrate sparse reconstruction with ensemble phase estimation in the same Wasserstein metric. The addition here is a cost guarantee for the full weighted law from fresh copies that adapts to clustered energies, together with a normalized-interface lower bound for the general task even under stronger coherent access.

The lower-bound machinery is standard. Its task-specific part is an ordered spectral packing, a decoder for arbitrary Wasserstein outputs, and a weak block-encoding completion that fixes the access normalization. The [source-by-source comparison](references/related_work.md) credits inherited results and treats the closest 2026 spectrum-estimation and multilevel-estimation work. No exhaustive priority certification or practical hardware advantage is claimed.

## Read the research

| Page | What it establishes |
|---|---|
| [Task and access models](science/model.md) | Exact input, output, success, normalization, and resource conventions |
| [Fresh-copy multilevel algorithm](science/multilevel_algorithm.md) | Instrument coupling, uniform error, valid probability reconstruction, finite precision, and general block encodings |
| [Clustered spectra](science/clustered_spectra.md) | An instance-dependent time bound with outlying mass and an allocation learned from a fresh-copy pilot |
| [Lower bounds](science/lower_bounds.md) | Dimension-sensitive Hamiltonian obstruction and separate source-access obstructions |
| [Resource comparison](science/resources.md) | Achieved costs and comparisons under matched metrics and interfaces |
| [Interpretation and boundaries](science/interpretation.md) | Physical meaning, observable queries, energy units, and unsupported extensions |
| [Related work](references/related_work.md) | Primary sources, exact locations, inherited ingredients, and remaining distinctions |
| [Reproducible verification](verification/README.md) | Finite instrument, transport, projection, and oracle checks |

The repository is a mathematical research note with executable finite checks. The checks test identities and conventions; the analytical proofs establish the asymptotic statements. They do not certify novelty or simulate a fault-tolerant implementation.

## Learn the project

The single educational anchor is **Andrew M. Childs, *Lecture Notes on Quantum Algorithms*, 17 April 2025**. The [Childs bridge](learning/CHILDS_BRIDGE.md) connects the notes' phase estimation, energy measurement, qubitization, and adversary arguments to this project's access model and proofs. It translates notation and develops the additional links through retained-source measurements, Wasserstein distance, multilevel estimation, and positive probability reconstruction.

The [30-milestone map](learning/MILESTONES.md) uses **12 background/preliminaries milestones** to connect states, measurements, metrics, and resource conventions, followed by **18 narrative/innovation milestones** that assemble the upper construction, lower bounds, and their joint interpretation. Each milestone identifies a central question, an understanding target, earlier dependencies, a conceptual connection, and the relevant scientific sources. The map describes the project's concepts independently of any reader's prior knowledge or assessment history.

Use the bridge alongside the map for self-directed study. [The LLM reading guide](llms.txt) gives story, study, theorem, and reproduction routes; the direct scientific route above leads to the full statements and proofs.

## Run the checks

```bash
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The standard-library exact CDF projector can also be used independently. See the [verification guide](verification/README.md) for outputs, expected results, and what each check covers.

## Purpose and contact

This repository serves as a record of the work and a guide for the author's self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).

Code and text are distributed under the [MIT license](LICENSE).
