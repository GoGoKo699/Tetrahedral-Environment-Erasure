# Scientific account

Start with the [model](model.md) to fix the system, bath and receiver interfaces. Then follow [exact recovery](recovery.md) from the explicit Bell circuit to the minimum-dimension theorem. The [deterministic comparison](measurements.md) turns fidelity into a classical overlap problem on tetrahedral probabilities. The [bath-heralded comparison](heralded.md) uses the same probabilities to classify branches that can be perfectly corrected by a trace-preserving receiver operation and constructs a local protocol with two inter-bath messages that attains the separable optimum for that task.

The [receiver-filter analysis](receiver-filter.md) lets the receiver herald success after applying an outcome-dependent inverse filter. It reproduces the local Pauli and separable benchmarks, gives the exact one-way and separable optima, and bounds the two-message protocol class on the same single-use channel. [Qutrit-Environment-Memory](https://github.com/GoGoKo699/Qutrit-Environment-Memory) uses the same exact-success criterion to study coherent memory on a different channel.

The bath geometry is operational: it determines which measurements can recover a unitary error record while respecting the split between the two bath holders. The marginal channel on the system is ordinary uniform dephasing, and the reduced bath state is separable for every input.

## Shared entanglement in a second model

The [split-record problem](split-records.md) replaces the second qubit by four linearly independent markers and requires exact correction on every outcome. Start with the forced phase labels and the two one-way obstructions. Compare the [two-message filters](split-records/bell.md) with the [four-message protocol](split-records/interactive.md) to see what delaying a readout buys. The [separable measurement](split-records/separable.md) and the [upper bound](split-records/upper.md) explain why a gap remains.

Continue with the [learning route](../learning/README.md) or [verification](../verification/README.md). [Related work](../references/RELATED_WORK.md) gives the attribution and comparison boundaries.
