# Tetrahedral Environment Erasure

**When does reversing dephasing require a joint measurement of the environment?** Four system levels are enough. Two bath qubits carry product records of the system's basis label. A Bell measurement of the records, followed by a phase correction, restores the entire input. Without shared entanglement, separate bath holders who communicate classically cannot match it.

The Bell receiver uses one inter-bath CNOT and a Hadamard before readout. Its four outcomes tell the receiver which Pauli phase to undo. Every outcome succeeds, including when the input is entangled with an external reference.

The bath keeps a pair of records for each basis label $`j`$. Their overlaps reduce every off-diagonal matrix element by the same factor. The channel seen by the system alone is

```math
\mathcal D(\rho)=\tfrac13\rho+\tfrac23\mathrm{diag}(\rho).
```

| Bath measurement | Deterministic entanglement fidelity | Probability of exact recovery with a bath herald |
|---|---:|---:|
| Joint Bell measurement | 1 | 1 |
| One-way local measurement | At least $`7/8`$ | Exactly $`(8-4\sqrt3)/3`$ |
| Interactive local measurement | Between $`7/8`$ and the separable bound | Exactly $`2/(3\sqrt3)`$ with two inter-bath messages |
| Separable measurement | At most $`1-[6(1+1/\sqrt6)]^{-1}`$ | Exactly $`2/(3\sqrt3)`$ |

Separable measurements include all local operations and classical communication on the bath. The deterministic bounds leave a gap between the one-way construction and the separable ceiling. In the heralded task, the bath transcript decides acceptance and the system receiver applies a trace-preserving correction. Two messages between the bath holders attain the separable heralded optimum. The optimum is strictly above the one-way value, so two inter-bath messages are necessary. The system receiver uses the accepted record for its phase correction.

With three or fewer system levels, sequential local measurements restore every finite pure-marker dephasing isometry. The local readout can equalize the outcome probabilities of all three basis labels at every step. Four levels and two bath qubits give the first separation for this architecture.

## Exact recovery with a receiver flag

The same channel also admits a probabilistic recovery task. After the bath measurement, the receiver applies an inverse filter conditioned on the recorded outcome. Its success flag certifies exact recovery of the full input, including any entanglement with a reference. The yield counts every channel use.

| Bath measurement | Exact recovery probability per use |
|---|---:|
| Local Pauli benchmark | $`1-1/\sqrt3`$ |
| One-way local optimum | $`(25-\sqrt{33})/36`$ |
| Local with two inter-bath messages | At least 0.572574609712 |
| Separable optimum | $`1/3+4\sqrt3/27`$ |

Two messages improve on one-way readout and remain strictly below the separable optimum. The [receiver-filter analysis](science/receiver-filter.md) gives the complete $5/9$ separable benchmark, the optimized protocols and the continuous upper bounds. The same inverse-filter criterion appears in the memory-limited qutrit channel studied by [Qutrit-Environment-Memory](https://github.com/GoGoKo699/Qutrit-Environment-Memory).

## Can a weak entangled pair unlock a phase record?

Consider a different split. The first holder keeps a tetrahedral qubit. The second gets one of four independent markers with pairwise overlap $`\sqrt3/2`$. [Tetrahedral Dephasing Threshold](https://github.com/GoGoKo699/Tetrahedral-Dephasing-Threshold) proves that the channel has a unique four-phase mixture. Reading the phase exactly now means distinguishing four orthogonal signals in an eight-dimensional bath.

In [this split-record task](science/split-records.md), let $`\lambda`$ be the larger Schmidt probability of the only shared pair. A larger value means less entanglement. **Four messages between holders work at about 0.746208, where both one-way orders fail.** Two bits then tell the receiver which phase to undo. The supremum for exact recovery on every outcome satisfies

```math
\frac12+\frac{34819\sqrt2}{200000}
\le\lambda_*\le\frac{666648}{800010}.
```

Can finite-round local operations and classical communication reach $`3/4`$? This remains open. A separable measurement already works at $`4/5`$, so a negative answer would need a stronger restriction.

## Read the science

| Question | Account |
|---|---|
| How does the bath store the label, and which operations are allowed? | [Model and results](science/model.md) |
| How does the Bell receiver work, and why are four levels necessary? | [Exact recovery and minimum dimension](science/recovery.md) |
| How close can separate measurements come on every run? | [Deterministic fidelity](science/measurements.md) |
| How often can bath holders certify exact recovery? | [Heralded fidelity and success](science/heralded.md) |
| How much does an outcome-dependent receiver filter recover? | [Receiver-flag recovery](science/receiver-filter.md) |
| How much shared entanglement suffices in the second model? | [Split records and exact recovery](science/split-records.md) |
| Which tools are inherited from earlier work? | [Related work](references/RELATED_WORK.md) |

## Learn and reproduce

[Thirty milestones](learning/README.md) connect the project to John Watrous's *The Theory of Quantum Information*. The [reading bridge](learning/anchor-bridge.md) links the textbook material to the proofs. The [verification guide](verification/README.md) documents the protocol checks and continuous certificates.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
