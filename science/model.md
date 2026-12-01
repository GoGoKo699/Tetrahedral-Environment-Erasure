# Product records and the recovery task

Let $`S`$ have orthonormal basis $`\lvert j\rangle`$, with $`1\le j\le d`$. A pure-marker dephasing isometry has the form

```math
V\lvert j\rangle=\lvert j\rangle\lvert \mu_j\rangle_{AB}.
```

The bath markers are normalized. Tracing the bath multiplies each system coherence $`\rho_{jk}`$ by $`\langle\mu_k|\mu_j\rangle`$ and preserves the populations. In the four-level construction the fragment states are qubits. Write

```math
P_j=|\psi_j\rangle\langle\psi_j|
=\tfrac12(I+r_j\cdot\sigma),\qquad
|\mu_j\rangle=|\psi_j\rangle\otimes|\overline{\psi_j}\rangle .
```

Here $`\sigma=(X,Y,Z)`$ and $`r_j`$ runs through $`(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)`$ divided by $`\sqrt3`$. Complex conjugation uses the computational basis. The two fresh bath qubits can interact with the system in succession, each through its own basis-controlled preparation. Conditional on the basis label their records are product. For any input, the reduced bath state is the mixture of product projectors with weights $`\rho_{jj}`$.

The marker Gram matrix has diagonal entries 1 and all off-diagonal entries $`1/3`$. Indeed $`\langle\mu_k|\mu_j\rangle=\mathrm{Tr}(P_kP_j)=(1+r_k\cdot r_j)/2`$. Thus the system channel is

```math
\mathcal D(\rho)=\tfrac13\rho+\tfrac23\sum_j |j\rangle\langle j|\rho|j\rangle\langle j|.
```

## Measurement and recovery

The bath holders measure their fragments and send the classical record to the system receiver. The receiver acts on $`S`$ with an outcome-dependent quantum channel. The receiver keeps the system isolated until the record arrives, and the task permits an untouched arbitrary input reference. The local protocols use local quantum operations and classical communication (LOCC) on the bath, without shared entanglement or quantum communication. A separable (SEP) bath POVM has effects that are sums of positive product operators. This larger class includes all LOCC effects.

Deterministic recovery uses every outcome and is scored by entanglement fidelity on a maximally entangled input and reference. Exact recovery implements the identity channel on all inputs. In the heralded task the bath record alone marks success. The output on success is the input with a state-independent probability, and each conditional system correction is trace preserving. The heralded claims concern this order of operations. A message between the bath holders is counted separately from the classical record they send to the system receiver for the phase correction.

The joint bath readout and the local comparison keep the same interaction, input and system correction access. The [exact protocol](recovery.md) measures the two qubits in the Bell basis. The [deterministic](measurements.md) and [heralded](heralded.md) analyses use the complete positivity of every recorded branch and separability of the bath effects.
