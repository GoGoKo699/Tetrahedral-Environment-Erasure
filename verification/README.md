# Verification

For the second model, the [split-record verification guide](split_records/README.md) gives the exact checks using SymPy, a reconstruction using mpmath and a standard-library separable certificate.

## Two qubit records

Run the finite checks from the repository root with Python 3.10 or later. The script uses the standard library.

```sh
python3 verification/check_results.py
```

Expected output

```text
Bell readout: Gram matrix and four corrected identity branches verified
Deterministic: one-way fidelity 0.875000, SEP upper bound 0.881649658
Exact heralding: one-way 0.357265590, SEP 0.384900179
Interactive exact heralding: two-message optimum 0.384900179
```

| Check | What it verifies |
| --- | --- |
| [Bell readout](../science/recovery.md) | Explicit complex product records have the stated Gram matrix. Each Bell outcome followed by its phase correction acts as a scalar identity on the four-level system. |
| [Deterministic measurements](../science/measurements.md) | The conditional qubit effects are positive and complete. Their branch fidelities give $`F_e=7/8`$. The script also evaluates the analytic SEP upper bound. |
| [Exact heralding](../science/heralded.md) | Tetrahedral orbits give a complete SEP measurement and input-independent probabilities for all accepted effects. The one-way construction reproduces its stated success probability. |
| [Interactive heralding](../science/heralded.md) | Bob's four initial weak effects and Alice's six conditional effects form complete local measurements. Bob's final effects split the initial effect into the stated positive branches. The phase-corrected accepted Kraus operators are scalar identities, and their total success matches the separable optimum. |

The complex-amplitude checks use double precision with absolute tolerance $`10^{-14}`$. The measurement checks use 60-digit decimal arithmetic and absolute tolerance $`10^{-52}`$ for equality checks. The [scientific account](../science/README.md) supplies the analytical converse bounds and the proof of local recoverability for every pure-record dilation with up to three labels.

## Receiver-flag recovery

These checks use the same released channel and score the success branch of the receiver's inverse filter. Run the following from the repository root with Python 3.10 or later.

```sh
python3 verification/verify_benchmarks.py
python3 verification/verify_one_way.py
python3 verification/verify_two_message_witness.py
python3 verification/verify_two_message_upper.py
```

| Check | Scope |
|---|---|
| [Benchmarks](verify_benchmarks.py) | Evaluates the local Pauli benchmark and the complete separable witnesses using unconditioned exact success probabilities. |
| [One-way certificate](verify_one_way.py) | Uses outward-rounded interval bounds on the continuous space of first bath directions. |
| [Two-message witness](verify_two_message_witness.py) | Checks the weak first effects, the middle POVM, the conditional effect decompositions and the yield of the explicit protocol. |
| [Two-message upper bound](verify_two_message_upper.py) | Proposes linear bounds using SciPy and certifies them with the outward-rounded C++ interval cover in [two_message_cover.cpp](two_message_cover.cpp). |

The benchmark check requires NumPy. The two-message upper check also requires SciPy and a C++17 compiler available as `g++`. The [receiver-filter proof](../science/receiver-filter.md) states the continuous bounds and explains the certificates. The default cover certifies `0.574`. For the sharper bound run `python3 verification/verify_two_message_upper.py 0.573 --max-depth 13`. The optional [numerical search](explore_two_message.py) uses NumPy and SciPy to explore protocol candidates.
