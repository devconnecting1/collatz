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