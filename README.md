# zkp-core

A minimalist, high-performance Groth16 implementation over BLS12-381. 

Written in C++20 with zero external dependencies. Designed for mathematical clarity and optimized proving.

## Technical Scope

### Arithmetic Layer
- **384-bit BigInt**: Custom limb-based arithmetic using `unsigned __int128` for wide multiplication.
- **Finite Fields**: Modular arithmetic over $F_p$ and $F_r$ using Montgomery reduction (CIOS).
- **Extension Towers**: Complete implementation of $F_{p^2}, F_{p^6}, F_{p^{12}}$ for pairing support.

### Elliptic Curves
- **G1 and G2**: Operations over BLS12-381 in Jacobian coordinates to avoid field inversions.
- **Optimal Ate Pairing**: Efficient Miller loop with full final exponentiation (including the hard part for BLS12-381).
- **Serialization**: Standard-compliant 48-byte (G1) and 96-byte (G2) point compression.

### SNARK Pipeline
- **R1CS to QAP**: Efficient reduction using Fast Fourier Transform (FFT) with precomputed twiddle factors.
- **Groth16**: Full setup, prove, and verify implementation.
- **MSM**: Multi-Scalar Multiplication using Pippenger's algorithm (bucket method) for both G1 and G2.
- **Security**: Verifier includes mandatory subgroup checks and curve validation.

## Building

Requires a C++20 compiler and CMake 3.14+.

```bash
mkdir build && cd build
cmake ..
make -j$(nproc)
```

## Running Tests

The test suite covers every layer from BigInt to the full Groth16 protocol.

```bash
ctest --output-on-failure
```

## Structure

- `src/bigint.*`: Fixed-precision integer arithmetic.
- `src/fp*.hpp`: Field extension logic and Montgomery reduction.
- `src/g1.*`, `src/g2.*`: Curve group operations.
- `src/pairing.*`: Pairing-friendly curve primitives.
- `src/groth16.*`: SNARK protocol implementation and serialization.
- `src/fft.*`, `src/qap.*`: Polynomial arithmetic and constraint reduction.

## Disclaimer

This is a technical proof-of-concept. While mathematically correct and optimized, it has not undergone a security audit. The setup phase currently uses dummy secrets and should be replaced with a secure MPC for production use.
