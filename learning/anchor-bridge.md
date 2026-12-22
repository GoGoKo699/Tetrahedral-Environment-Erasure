# From channel representations to a local quantum eraser

John Watrous, *The Theory of Quantum Information* (Cambridge University Press, 2018), supplies the background on channel representations, measurements, fidelity and separability. The author provides a [manuscript of the book](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf) and [chapter downloads](https://jhwatrous.github.io/books-and-courses.html).

## Textbook reading

| Section | What to use here | Project step |
|---|---|---|
| §2.2.2, representations and characterizations of channels | Switch between the isometry, Kraus operators and Choi representation. Watrous writes $J(\Phi)$ for the unnormalized Choi operator. For a channel with $d$ input levels, the normalized state used here is $J(\Phi)/d$. | [Model](../science/model.md), [measurement bounds](../science/measurements.md) |
| §§2.3.1–2.3.2, measurements | A measurement of the bath produces a classical outcome. Retaining the system gives a separate unnormalized system map for each outcome. The outcome probability is the trace of its branch. | [Model](../science/model.md), [recovery](../science/recovery.md) |
| §3.2, the fidelity function | Watrous uses the root-fidelity convention. Between diagonal states it is $\sum_j\sqrt{p_jq_j}$. The project squares this quantity for its product-branch score. Theorem 3.33 connects it to total variation for classical laws. | [Measurement bounds](../science/measurements.md) |
| §§4.1.1, 4.1.3, mixed-unitary and Schur channels | The entries of the marker Gram matrix act on the system density matrix entrywise. A measurement on the bath can realize a diagonal-unitary decomposition by providing the receiver with a classical correction label. | [Model](../science/model.md), [recovery](../science/recovery.md) |
| §6.1.3, separable and LOCC measurements | Effects of a local measurement protocol with classical communication are separable across the bath cut. This inclusion lets a bound on separable effects constrain every adaptive local protocol in the model. | [Measurement bounds](../science/measurements.md), [heralded recovery](../science/heralded.md) |

## A two-label eraser

Let a system qubit record its basis label in another qubit by

```math
V|0\rangle=|0\rangle_S|0\rangle_B,\qquad
V|1\rangle=|1\rangle_S|1\rangle_B.
```

Tracing out the bath gives complete dephasing. Instead, measure the bath in the $|+\rangle,|-\rangle$ basis. The two system branches have Kraus operators

```math
D_+=\frac{I}{\sqrt{2}},\qquad D_-=\frac{Z}{\sqrt{2}}.
```

Both outcomes occur with probability $1/2$ for every input. On the minus outcome the receiver applies $Z$, after which both branches are proportional to the identity. The same correction preserves the system's coherence with an untouched reference because the corrected branch acts as a scalar identity on the system.

The tetrahedral example uses four labels and two bath qubits. Its Bell measurement produces four analogous branches. The scalar magnitudes within a branch are the same for every label, while the phases specify the required correction. The [recovery proof](../science/recovery.md) supplies this measurement construction and the sequential local strategy for up to three labels. The [separable converse](../science/measurements.md) uses product effects and tetrahedral moment constraints to show why four labels can behave differently. [Heralded recovery](../science/heralded.md) uses the same branch condition to quantify the success possible when the bath may report failure. The interactive protocol first uses a full-rank weak effect, then implements a conditional split by conjugating both pieces with the inverse square root of that effect. This is a sequential realization of the complete product POVM.

## An inverse-filter branch

Suppose a bath outcome gives a diagonal system operator

```math
D=\mathrm{diag}(\sqrt3/2,1/2).
```

The receiver's accepted filter $F=\mathrm{diag}(1/\sqrt3,1)$ gives $FD=I/2$. The complementary receiver effect $I-F^\dagger F$ makes this a complete instrument. The combined success branch has probability $1/4$ on every input, including one entangled with a reference. To show optimality, use the rank-one Choi operator from §2.2.2 to force each accepted composite Kraus operator to be a scalar identity. Apply the contraction condition to the column of $D$ with the smaller modulus.

In the [tetrahedral filter analysis](../science/receiver-filter.md), this reasoning replaces the per-branch fidelity with the minimum of four likelihoods. Completeness still ties all bath outcomes together. Reproduce the Pauli and separable benchmarks first, then compare the conditional Bloch means in the one-way and two-message protocols. For a second example using the same smallest-singular-value criterion, see [Qutrit-Environment-Memory](https://github.com/GoGoKo699/Qutrit-Environment-Memory).

The [30 milestones](README.md) follow these steps from the recording isometry through the recovery tasks.

## Why the first measurement matters

Use [Watrous §§6.1.3 and 6.2.1](https://jhwatrous.github.io/TQI.6.pdf) for the distinction between local protocols and separable measurements and for pure-state transformations. In the [split-record model](../science/split-records.md), a more entangled pair can supply a weaker one. The larger Schmidt probability therefore moves **up** as the required resource decreases.

Suppose only A sends a message to the other holder and finishes its measurement before B acts. Write $`V`$ for a rank-one outcome reshaped into a matrix on the marker and resource qubits. Let $`\Lambda=\mathrm{diag}(\lambda,1-\lambda)`$. The four marker expectations of $`V\Lambda V^\dagger`$ must be equal because no prefix of a correctable transcript reveals the path. The four tetrahedral projectors span the Hermitian matrices. Thus this operator equals $`pI`$.

For $`p\gt0`$, the matrix $`V\sqrt\Lambda`$ is a scaled unitary. Sum $`\sqrt\Lambda V^\dagger V\sqrt\Lambda=pI`$ over outcomes. Completeness makes the left side $`2\Lambda`$ and normalization makes the right side $`I`$. The pair must be maximally entangled. Trace the [four-message protocol](../science/split-records/interactive.md) to the point where A measures only the resource bit. Its marker survives, so the argument for a completed rank-one readout no longer applies. The [separable certificate](../science/split-records/separable.md) poses a different question. Which local measurement could start such a protocol while preserving orthogonality?
