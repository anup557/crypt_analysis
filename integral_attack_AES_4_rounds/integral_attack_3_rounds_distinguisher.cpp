#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>

#include "oracle.h"

using namespace std;

// Global setting: number of AES rounds (0.5 .. 10.0 in steps of 0.5, e.g., 1.5, 2.5, 3, 3.5)
// A ".5" round appends SB -> SR -> AK without MixColumns after the full rounds.
constexpr double NUM_ROUNDS = 3.0;

namespace {

inline __m128i load_128(const uint8_t b[16]) {
    return _mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
}

inline void store_128(__m128i v, uint8_t b[16]) {
    _mm_storeu_si128(reinterpret_cast<__m128i*>(b), v);
}

// Classify a single byte position across 256 ciphertexts:
//   'C' = Constant, 'A' = All (0..255), 'B' = Balanced (XOR sum == 0), '?' = Unknown/Unbalanced
char classify_byte(const uint8_t out[256][16], int pos) {
    bool seen[256] = {false};
    int distinct = 0;
    uint8_t xor_sum = 0;
    bool all_equal = true;

    for (int i = 0; i < 256; ++i) {
        const uint8_t v = out[i][pos];
        if (v != out[0][pos]) all_equal = false;
        if (!seen[v]) {
            seen[v] = true;
            ++distinct;
        }
        xor_sum ^= v;
    }

    if (all_equal) return 'C';
    if (distinct == 256) return 'A';
    if (xor_sum == 0) return 'B';
    return '?';
}

} // namespace

int main() {
    const int half_rounds = static_cast<int>(round(NUM_ROUNDS * 2.0));
    if (fabs(NUM_ROUNDS * 2.0 - half_rounds) > 1e-9 || half_rounds < 1 || half_rounds > 20) {
        cerr << "NUM_ROUNDS must be a multiple of 0.5 between 0.5 and 10.0.\n";
        return 1;
    }

    // Generate fresh random secret key and random constant plaintext bytes on every run
    random_device rd;
    mt19937 rng(rd());

    uint8_t secret_key[16];
    uint8_t p[16];
    for (int i = 0; i < 16; ++i) {
        secret_key[i] = static_cast<uint8_t>(rng() & 0xFF);
        p[i] = static_cast<uint8_t>(rng() & 0xFF);
    }

    __m128i rnd_key[11];
    key_schedule(load_128(secret_key), rnd_key);

    uint8_t ciphertexts[256][16];
    uint8_t xor_sum[16] = {0};

    // Feed all 2^8 = 256 values in byte 0 to the oracle and accumulate XOR sum
    for (int i = 0; i < 256; ++i) {
        p[0] = static_cast<uint8_t>(i);
        store_128(enc_n_rounds(load_128(p), rnd_key, NUM_ROUNDS), ciphertexts[i]);
        for (int j = 0; j < 16; ++j) {
            xor_sum[j] ^= ciphertexts[i][j];
        }
    }

    char props[16];
    bool all_A = true;
    bool all_B = true;
    for (int j = 0; j < 16; ++j) {
        props[j] = classify_byte(ciphertexts, j);
        if (props[j] != 'A') all_A = false;
        if (xor_sum[j] != 0) all_B = false;
    }

    cout << "====================================================\n";
    cout << "  AES Integral Distinguisher (" << NUM_ROUNDS << " Rounds)\n";
    cout << "====================================================\n\n";

    cout << "Output property after " << NUM_ROUNDS << " rounds:\n";
    for (int r = 0; r < 4; ++r) {
        cout << "  [ ";
        for (int c = 0; c < 4; ++c) {
            cout << props[4 * c + r] << ' ';
        }
        cout << "]\n";
    }

    if (all_A) {
        cout << "Result: All (also Balanced) after " << NUM_ROUNDS << " rounds\n";
    } else if (all_B) {
        cout << "Result: Balanced (XOR sum == 0) after " << NUM_ROUNDS << " rounds\n";
    } else {
        cout << "Result: Unbalanced / Unknown after " << NUM_ROUNDS << " rounds\n";
    }

    return 0;
}
