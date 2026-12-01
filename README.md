# Tetrahedral Environment Erasure

**When does reversing dephasing require a joint measurement of the environment?** Four system levels are enough. Two bath qubits carry product records of the system's basis label. A Bell measurement of the records, followed by a phase correction, restores the entire input. Separate bath holders who communicate classically cannot match it.

The Bell receiver uses one inter-bath CNOT and a Hadamard before readout. Its four outcomes tell the receiver which Pauli phase to undo. Every outcome succeeds, including when the input is entangled with an external reference.

The bath keeps a pair of records for each basis label $`j`$. Their overlaps reduce every off-diagonal matrix element by the same factor. The channel seen by the system alone is

```math
\mathcal D(\rho)=\tfrac13\rho+\tfrac23\mathrm{diag}(\rho).
```

| Bath measurement | Deterministic entanglement fidelity | Probability of exact recovery with a bath herald |
|---|---:|---:|
| Joint Bell measurement | 1 | 1 |
| One-way local measurement | At least $`7/8`$ | Exactly $`(8-4\sqrt3)/3`$ |
| Interactive local measurement | Between # Tetrahedral Environment Erasure

**When does reversing dephasing require a joint measurement of the environment?** Four system levels are enough. Two bath qubits carry product records of the system's basis label. A Bell measurement of the records, followed by a phase correction, restores the entire input. Separate bath holders who communicate classically cannot match it.

The Bell receiver uses one inter-bath CNOT and a Hadamard before readout. Its four outcomes tell the receiver which Pauli phase to undo. Every outcome succeeds, including when the input is entangled with an external reference.

The bath keeps a pair of records for each basis label $`j`$. Their overlaps reduce every off-diagonal matrix element by the same factor. The channel seen by the system alone is

```math
\mathcal D(\rho)=\tfrac13\rho+\tfrac23\mathrm{diag}(\rho).
```

| Bath measurement | Deterministic entanglement fidelity | Probability of exact recovery with a bath herald |
|---|---:|---:|
| Joint Bell measurement | 1 | 1 |
| One-way local measurement | At least $`7/8`$ | Exactly $`(8-4\sqrt3)/3`$ |
7/8`$ and the separable bound | Exactly # Tetrahedral Environment Erasure

**When does reversing dephasing require a joint measurement of the environment?** Four system levels are enough. Two bath qubits carry product records of the system's basis label. A Bell measurement of the records, followed by a phase correction, restores the entire input. Separate bath holders who communicate classically cannot match it.

The Bell receiver uses one inter-bath CNOT and a Hadamard before readout. Its four outcomes tell the receiver which Pauli phase to undo. Every outcome succeeds, including when the input is entangled with an external reference.

The bath keeps a pair of records for each basis label $`j`$. Their overlaps reduce every off-diagonal matrix element by the same factor. The channel seen by the system alone is

```math
\mathcal D(\rho)=\tfrac13\rho+\tfrac23\mathrm{diag}(\rho).
```

| Bath measurement | Deterministic entanglement fidelity | Probability of exact recovery with a bath herald |
|---|---:|---:|
| Joint Bell measurement | 1 | 1 |
| One-way local measurement | At least $`7/8`$ | Exactly $`(8-4\sqrt3)/3`$ |
2/(3\sqrt3)`$ with two inter-bath messages |
| Separable measurement | At most $`1-[6(1+1/\sqrt6)]^{-1}`$ | Exactly $`2/(3\sqrt3)`$ |

Separable measurements include all local operations and classical communication on the bath. The deterministic bounds leave a gap between the one-way construction and the separable ceiling. In the heralded task, the bath transcript decides acceptance and the system receiver applies a trace-preserving correction. Two messages between the bath holders attain the separable heralded optimum. The optimum is strictly above the one-way value, so two inter-bath messages are necessary. The system receiver uses the accepted record for its phase correction.

With three or fewer system levels, sequential local measurements restore every finite pure-marker dephasing isometry. The local readout can equalize the outcome probabilities of all three basis labels at every step. Four levels and two bath qubits give the first separation for this architecture.

## Read the science

| Question | Account |
|---|---|
| How does the bath store the label, and which operations are allowed? | [Model and results](science/model.md) |
| How does the Bell receiver work, and why are four levels necessary? | [Exact recovery and minimum dimension](science/recovery.md) |
| How close can separate measurements come on every run? | [Deterministic fidelity](science/measurements.md) |
| How often can bath holders certify exact recovery? | [Heralded fidelity and success](science/heralded.md) |
| Which tools are inherited from earlier work? | [Related work](references/RELATED_WORK.md) |

## Learn and reproduce

[Thirty milestones](learning/README.md) connect the project to John Watrous's *The Theory of Quantum Information*. The [reading bridge](learning/anchor-bridge.md) links the textbook material to the proofs. The [verification guide](verification/README.md) documents the finite checks and the scope of their evidence.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
