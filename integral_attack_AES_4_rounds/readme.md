# Integral Cryptanalysis on Reduced-Round AES (3R Distinguisher & 4R Key Recovery)

C++ implementations using **AES-NI SIMD intrinsics** (`oracle.h`) of the 3-round integral distinguisher (Sections 4.4.7–4.4.8, Algorithm 4.8 of `refs/sasaki_book.pdf`) and the practical 4-round key recovery attack using that 3-round distinguisher.

> **Security of Block Ciphers: From Algorithm Design to Hardware Implementation**  
> *Kazuo Sakiyama, Yu Sasaki, and Yang Li* (`refs/sasaki_book.pdf`)

---

## File Structure

```text
integral_AES_2.5_round/
├── aes_simd.cpp                                 # Reference AES-128 SIMD encryption test
├── integral_attack_3_rounds_distinguisher.cpp   # Configurable N-round integral distinguisher (default 3.0, Sec. 4.4.8)
├── key_reco_4_rounds_using_3_distinguisher.cpp  # 4-round key recovery using the 3-round distinguisher
├── oracle.h                                     # AES-128 key schedule and AES-NI oracles (N-round, 3R, 4R, 10R)
└── readme.md                                    # Build instructions, algorithms, and overview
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
- Generates a fresh random 128-bit `secret_key` and random constant plaintext bytes `p[1..15]` via `random_device` on every run.
- Uses the global `NUM_ROUNDS` setting (default `3.0`, supporting `0.5`-round steps from `0.5` to `10.0` such as `1.5`, `2.5`, `3.0`, `3.5`) to run `enc_n_rounds` across all $2^8 = 256$ values `0..255` in `p[0]` and compute the ciphertext XOR sum. A `.5` round executes `SubBytes -> ShiftRows -> AddRoundKey` without `MixColumns` after the full rounds.
- Prints the 4×4 byte property grid (`C`, `A`, `B`, or `?`) and reports whether the output after `NUM_ROUNDS` rounds is **All**, **Balanced** (XOR sum = 0), or **Unbalanced / Unknown**.

### 3. 4-Round Key Recovery (`key_reco_4_rounds_using_3_distinguisher.cpp`)
```bash
g++ -maes -O3 -Wall -Wextra key_reco_4_rounds_using_3_distinguisher.cpp -o reco_4r && ./reco_4r
```
- Generates a fresh random 128-bit `secret_key` via `random_device` on every run, and picks fresh random constant bytes `p[1..15]` for each 256-plaintext query set.
- Queries adaptive sets of 256 plaintexts (`p[0] = 0..255`) from `enc_4_rounds` (typically 2 sets = 512 chosen plaintexts) until every byte has a unique candidate.
- Recovers all 16 bytes of `sk4` independently by checking which guess `g` satisfies $\bigoplus_{i=0}^{255} S^{-1}(C_i[k] \oplus g) = 0$.
- Inverts the AES-128 key schedule (`invert_key_schedule_r4`: `sk4 -> sk0`) and verifies that `recovered_sk4` and `recovered_sk0` match `sk4_true` and `secret_key`.

---

## Algorithms

### Algorithm 1: 3-Round Integral Distinguisher (Section 4.4.6–4.4.8, Algorithm 4.8)

**Implemented in:** `integral_attack_3_rounds_distinguisher.cpp`

#### How the State Becomes Balanced (Intermediate Properties)
Starting from 256 plaintexts where byte `0` takes every value `0..255` (`A` = All) and bytes `1..15` are fixed constants (`C` = Constant):

1. **Plaintext $\mathcal{P}$:** `(A, C, C, ..., C)` — 1 `A` byte in column 0, 15 `C` bytes.
2. **Round 1 (`AK0 -> SB -> SR -> MC -> AK1`):**
   - `AK0` and `SB` preserve `A` and `C` (subkey XOR and S-box are bijective).
   - `SR` leaves row 0 (byte `0`) in place.
   - `MC` diffuses the single `A` byte across all 4 bytes of **column 0**: column 0 becomes `(A, A, A, A)`, while columns 1–3 stay `C`.
3. **Round 2 (`SB -> SR -> MC -> AK2`):**
   - `SB` keeps column 0 as `A` and columns 1–3 as `C`.
   - `SR` shifts one `A` byte into each of the 4 columns: `[A C C C; C C C A; C C A C; C A C C]`.
   - `MC` mixes each column (1 `A` byte + 3 `C` bytes), expanding `A` to **all 16 bytes** (`S2^MC` and `S3^I` are `A` everywhere).
4. **Round 2.5 (`S3^SB -> S3^SR`):**
   - `SB` and `SR` preserve `A`, so all 16 bytes at `S3^SR` have the **All (`A`)** property.
5. **Round 3 (`S3^MC -> AK3`):**
   - Each byte of `S3^MC` is a linear combination of 4 independent `A` bytes in a column, e.g.:
     $$S_3^{\text{MC}}[0] = 2\cdot S_3^{\text{SR}}[0] \oplus 3\cdot S_3^{\text{SR}}[1] \oplus S_3^{\text{SR}}[2] \oplus S_3^{\text{SR}}[3]$$
   - Because each `A` byte takes every value `0..255` once and $\bigoplus_{x=0}^{255} x = 0$, the XOR sum over all 256 texts cancels to `0` for every byte.
   - `AK3` XORs the same `sk3` 256 times (even count), leaving the XOR sum `0`: all 16 ciphertext bytes satisfy the **Balanced (`B`)** property.

```text
Input : Encryption oracle O (either 3-round AES or a random permutation)
Output: 0 if O is 3-round AES, 1 if O is a random permutation

1. Choose random constants c_1, c_2, ..., c_15 for the 15 inactive plaintext bytes.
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
4. Invert AES-128 key schedule 4 rounds backwards: sk0 <- invert_key_schedule_r4(sk4).
5. Verify recovered sk4 and sk0 match the target keys, and return sk0.
```

---

## Complexity

| Attack | Data (Chosen Plaintexts) | Time | Memory |
| :--- | :--- | :--- | :--- |
| **3-Round Distinguisher** (Alg. 4.8) | $256$ | $256$ XORs | Negligible |
| **4-Round Key Recovery** (3R Dist. + 1R) | $2 \text{–} 3 \times 256$ ($\approx 512$) | $\approx 2^{18}\text{–}2^{20}$ S-box lookups (sub-ms) | Negligible |
