# Integral Cryptanalysis on Reduced-Round AES (3R Distinguisher & 4R Key Recovery)

C++ implementations using **AES-NI SIMD intrinsics** (`oracle.h`) of the 3-round integral distinguisher (Sections 4.4.7–4.4.8, Algorithm 4.8 of `refs/sasaki_book.pdf`) and the practical 4-round key recovery attack using that 3-round distinguisher.

> **Security of Block Ciphers: From Algorithm Design to Hardware Implementation**  
> *Kazuo Sakiyama, Yu Sasaki, and Yang Li* (`refs/sasaki_book.pdf`)

---

## File Structure

```text
integral_AES_2.5_round/
├── aes_simd.cpp                                 # Reference AES-128 SIMD encryption test
├── integral_attack_3_rounds_distinguisher.cpp   # 3-round integral trace & Algorithm 4.8 distinguisher (Sec. 4.4.8)
├── key_reco_4_rounds_using_3_distinguisher.cpp  # 4-round key recovery using the 3-round distinguisher
├── oracle.h                                     # AES-128 key schedule and AES-NI oracles (3R, 4R, 10R)
├── readme.md                                    # Build instructions, algorithms, and overview
└── refs/
    └── sasaki_book.pdf                          # Reference book
```

---

## Requirements

- `g++` with x86 **AES-NI** + **SSE2** support (`-maes`)

---

## Build & Run

### 1. Reference AES-NI Encryption (`aes_simd.cpp`)
```bash
g++ -maes -O3 aes_simd.cpp -o out_simd && ./out_simd
```
*(Note: Each AES encryption function takes 23–25 clock cycles on the author's ThinkPad laptop to execute.)*

### 2. 3-Round Integral Distinguisher (`integral_attack_3_rounds_distinguisher.cpp`)
```bash
g++ -maes -O3 -Wall -Wextra integral_attack_3_rounds_distinguisher.cpp -o dist_3r && ./dist_3r
```
- Generates a fresh random 128-bit `secret_key` via `random_device` on every run.
- Traces the integral properties (`C` = Constant, `A` = All, `B` = Balanced) state-by-state from `Plaintext P` through Round 3 (`S3^MC` and `3R Cipher (AK3)`, Figure 4.41).
- Runs **Algorithm 4.8** (`distinguish_3_rounds_alg_4_8`) on `enc_3_rounds` (returns `0`: 3-round AES) vs. full 10-round `enc` (returns `1`: random permutation / full AES).

### 3. 4-Round Key Recovery (`key_reco_4_rounds_using_3_distinguisher.cpp`)
```bash
g++ -maes -O3 -Wall -Wextra key_reco_4_rounds_using_3_distinguisher.cpp -o reco_4r && ./reco_4r
```
- Generates a fresh random 128-bit `secret_key` via `random_device` on every run.
- Collects adaptive 256-plaintext $\Lambda$-sets from `enc_4_rounds` (typically 2 sets = 512 chosen plaintexts).
- Recovers all 16 bytes of `sk4` independently by checking which guess `g` satisfies $\bigoplus_{i=0}^{255} S^{-1}(C_i[k] \oplus g) = 0$.
- Inverts the AES-128 key schedule (`sk4 -> sk0`) to recover the full 128-bit master key and verifies it on a plaintext-ciphertext pair.

---

## Algorithms

### Algorithm 1: 3-Round Integral Distinguisher (Section 4.4.8, Algorithm 4.8)

**Implemented in:** `integral_attack_3_rounds_distinguisher.cpp`

**Property used:** Starting from a 256-plaintext $\Lambda$-set $\mathcal{P}$ with 1 active byte (`A`, taking all $0 \dots 255$) and 15 constant bytes (`C`), every byte after 2.5 rounds (`S3^SR`) has the **All (`A`)** property. Applying Round 3 `MixColumns` and `AddRoundKey(sk3)` turns all 16 bytes into the **Balanced (`B`)** property ($\bigoplus_{i=0}^{255} C_i[j] = 0$ for $0 \le j \le 15$).

```text
Input : Encryption oracle O (either 3-round AES or a random permutation)
Output: 0 if O is 3-round AES, 1 if O is a random permutation

1. Choose fixed constants c_1, c_2, ..., c_15 for the 15 inactive plaintext bytes.
2. Initialize 16-byte accumulator tmp <- 0.
3. For i = 0, 1, ..., 255:
     a. Construct P_i = (i, c_1, c_2, ..., c_15).
     b. Query C_i <- O(P_i).
     c. tmp <- tmp XOR C_i.
4. If all 16 bytes of tmp equal 0:
     return 0   // 3-round AES
5. Else:
     return 1   // Random permutation (or >3-round AES)
```

---

### Algorithm 2: 4-Round Key Recovery Using the 3-Round Distinguisher

**Implemented in:** `key_reco_4_rounds_using_3_distinguisher.cpp`

**Structure:** 4-round AES ($AK_0 \to R_1 \to R_2 \to R_3 \to R_4$, where $R_4$ omits `MixColumns`). By the 3-round distinguisher, all 16 bytes at `S4^I` (input to Round 4) satisfy the **Balanced (`B`)** property ($\bigoplus_{i=0}^{255} S_{4,i}^I[j] = 0$). Because `ShiftRows` only permutes byte positions, each byte `sk4[k]` ($k = 0 \dots 15$) can be recovered independently in $2^8$ guesses.

```text
Input : 4-round AES encryption oracle O_4R
Output: Recovered 128-bit master key sk0

1. Initialize candidate lists cand[k] <- {0, 1, ..., 255} for each byte k = 0..15.
2. While any byte k has |cand[k]| > 1:
     a. Choose random constants c_1, ..., c_15 and build a 256-plaintext Lambda-set P.
     b. Query C_i <- O_4R(P_i) for i = 0..255.
     c. For each byte k = 0..15 with |cand[k]| > 1:
          Keep only guesses g in cand[k] such that:
            XOR_{i=0..255} InvSbox[C_i[k] XOR g] == 0
          // Each Lambda-set reduces wrong guesses by a factor of ~2^8.
          // Typically 2 Lambda-sets (512 plaintexts) isolate a unique sk4[k].
3. Assemble sk4 = (cand[0][0], ..., cand[15][0]).
4. Invert AES-128 key schedule 4 rounds backwards: sk0 <- InvKeySchedule(sk4).
5. Verify O_4R(P_0) matches 4-round AES encryption under sk0, and return sk0.
```

---

## Complexity

| Attack | Data (Chosen Plaintexts) | Time | Memory |
| :--- | :--- | :--- | :--- |
| **3-Round Distinguisher** (Alg. 4.8) | $256$ | $256$ XORs | Negligible |
| **4-Round Key Recovery** (3R Dist. + 1R) | $2 \text{–} 3 \times 256$ ($\approx 512$) | $\approx 2^{18}\text{–}2^{20}$ S-box lookups (sub-ms) | Negligible |
