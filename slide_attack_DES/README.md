# Slide Attack on DES

This folder contains a multi-threaded C++17 implementation of the **slide attack** on DES (`slide_attack_des.cpp`), using an optimized, thread-safe DES implementation (`des.h`, `look_up_tables.h`).

## Files
- `slide_attack_des.cpp`: Multi-threaded birthday-paradox Feistel slide attack and single-round S-box key recovery.
- `des.h`: Optimized DES implementation using SWAR `IP`/`IP⁻¹`, combined `SP` lookup tables, table-driven key schedule (`PC1_fast_table`, `PC2_fast_table`), and thread-local key caching.
- `look_up_tables.h`: Standard DES tables along with precomputed `SP_table`, `PC1_fast_table`, and `PC2_fast_table`.

## Attack Overview
Because a single-key slide attack requires identical (or periodic) round subkeys across rounds, standard 16-round DES under a general non-weak key is not vulnerable due to its varying key-schedule rotations (`{1, 1, 2, ...}`). `slide_attack_des.cpp` demonstrates the attack in two settings where all 16 rounds use the same subkey:

1. **Standard DES (Weak Key Setting)**: Randomly selects one of the 4 DES weak keys (`0x0101010101010101`, `0xFEFEFEFEFEFEFEFE`, `0xE0E0E0E0F1F1F1F1`, `0x1F1F1F1F0E0E0E0E`) on each run and recovers its 48-bit round subkey directly from `des()`.
2. **16-Round Self-Similar DES**: Randomly selects an arbitrary 48-bit round key repeated across all 16 rounds (`des_encrypt_block()`) and recovers it.

### Attack Steps
1. **Feistel Slid-Pair Search (`IP`-space)**: Generates two sets of $M = 2^{17}$ plaintexts—Set A with $\text{IP}(P_0) = (L_{P_0}, c)$ and Set B with $\text{IP}(P_1) = (c, R_{P_1})$—and filters candidate pairs using the ciphertext Feistel alignment $R_{C_1} = L_{C_0}$.
2. **Single-Round Key Recovery**: Inverts the `P` permutation on $\Delta_P = L_{P_0} \oplus R_{P_1}$ and $\Delta_C = R_{C_0} \oplus L_{C_1}$ to decouple the 8 S-boxes, solves both single-round equations for each 6-bit subkey chunk, and verifies surviving 48-bit candidates against the encryption oracle.

## Usage
Compile and run with C++17 and pthreads:
```bash
g++ -O3 -std=c++17 -pthread slide_attack_des.cpp -o slide_attack_des
./slide_attack_des
```

### Optional Arguments
By default, the program uses `std::thread::hardware_concurrency()` threads and chooses fresh random keys on every run. You can optionally override the thread count or keys:
```bash
# Set thread count
./slide_attack_des -t 4

# Set thread count and explicit hex keys: <64-bit weak key> <48-bit round key>
./slide_attack_des -t 8 E0E0E0E0F1F1F1F1 ABCDEF123456
```
