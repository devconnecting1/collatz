# Collatz research validation

This branch belongs to devconnecting1/collatz; it does not send pull requests to the upstream repository.

## Separate sieve audits

- Descent: checks strict descent and the affine residue-family identity.
- Mod 9: checks explicit smaller preimages for the classes removed by the sieve.
- Path merging: checks the trailing-even parity criterion and verifies the smaller predecessor for every tested pruning hit.
- OEE: checks the production suffix detector and 24-step score against independent bit scans, then checks the odd-run/two-even preimage lemma on small starting values.
- Growth: checks the integer cutoff against exact powers of 2 and 3.

These are finite implementation/property tests, not a proof of the full conjecture.

## Benchmark

research/benchmark_lookup16.rs benchmarks scalar 16-step iteration against the production affine lookup, on deterministic data with seven rounds and checksum equality. Interpret results with the runner CPU, Rust compiler version, flags and Actions run.

## CUDA

The CUDA workflow compiles with NVCC in an NVIDIA CUDA devel container. Standard hosted runners have no CUDA GPU, so this is compilation validation only; execution requires a compatible GPU and driver.

## Scaling

The latest public exhaustive verification located for this work is about 2075*2^60 (roughly 2^71.02). Small CI tests do not exceed that bound and cannot establish convergence for every positive integer.
## Large individual-integer experiment

`research/huge_integer/verify_random.cpp` is an independent GMP implementation of the standard-polynomial method described by Elsenhans (Research in Number Theory, published 24 November 2026). It represents each fixed-residue macro-step as `(a*n+b)/2^c`, constructs it by binary splitting, and evaluates it with GMP.

The CI job first tests every residue family up to 16 steps against scalar iteration, then tests one deterministic pseudo-random integer with a target length of about 10 million decimal digits. This single-integer experiment is not an interval verification, not a proof, and not a record: Elsenhans reports tests up to 10 billion decimal digits and a largest input of 20 billion digits (about 8 GB of binary data; 70 GB peak memory).

The asymptotic complexity stated in that paper is conditional on a quantitative stopping-time hypothesis. The program therefore reports an observed trajectory for one generated input; it does not turn the conjecture into a proof.