#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <random>

#include "oracle.h"

using namespace std;

namespace {

// Standard AES S-box
constexpr uint8_t SBOX[256] = {
    0x63, 0x7c, 0x77, 0x7b, 0xf2, 0x6b, 0x6f, 0xc5, 0x30, 0x01, 0x67, 0x2b, 0xfe, 0xd7, 0xab, 0x76,
    0xca, 0x82, 0xc9, 0x7d, 0xfa, 0x59, 0x47, 0xf0, 0xad, 0xd4, 0xa2, 0xaf, 0x9c, 0xa4, 0x72, 0xc0,
    0xb7, 0xfd, 0x93, 0x26, 0x36, 0x3f, 0xf7, 0xcc, 0x34, 0xa5, 0xe5, 0xf1, 0x71, 0xd8, 0x31, 0x15,
    0x04, 0xc7, 0x23, 0xc3, 0x18, 0x96, 0x05, 0x9a, 0x07, 0x12, 0x80, 0xe2, 0xeb, 0x27, 0xb2, 0x75,
    0x09, 0x83, 0x2c, 0x1a, 0x1b, 0x6e, 0x5a, 0xa0, 0x52, 0x3b, 0xd6, 0xb3, 0x29, 0xe3, 0x2f, 0x84,
    0x53, 0xd1, 0x00, 0xed, 0x20, 0xfc, 0xb1, 0x5b, 0x6a, 0xcb, 0xbe, 0x39, 0x4a, 0x4c, 0x58, 0xcf,
    0xd0, 0xef, 0xaa, 0xfb, 0x43, 0x4d, 0x33, 0x85, 0x45, 0xf9, 0x02, 0x7f, 0x50, 0x3c, 0x9f, 0xa8,
    0x51, 0xa3, 0x40, 0x8f, 0x92, 0x9d, 0x38, 0xf5, 0xbc, 0xb6, 0xda, 0x21, 0x10, 0xff, 0xf3, 0xd2,
    0xcd, 0x0c, 0x13, 0xec, 0x5f, 0x97, 0x44, 0x17, 0xc4, 0xa7, 0x7e, 0x3d, 0x64, 0x5d, 0x19, 0x73,
    0x60, 0x81, 0x4f, 0xdc, 0x22, 0x2a, 0x90, 0x88, 0x46, 0xee, 0xb8, 0x14, 0xde, 0x5e, 0x0b, 0xdb,
    0xe0, 0x32, 0x3a, 0x0a, 0x49, 0x06, 0x24, 0x5c, 0xc2, 0xd3, 0xac, 0x62, 0x91, 0x95, 0xe4, 0x79,
    0xe7, 0xc8, 0x37, 0x6d, 0x8d, 0xd5, 0x4e, 0xa9, 0x6c, 0x56, 0xf4, 0xea, 0x65, 0x7a, 0xae, 0x08,
    0xba, 0x78, 0x25, 0x2e, 0x1c, 0xa6, 0xb4, 0xc6, 0xe8, 0xdd, 0x74, 0x1f, 0x4b, 0xbd, 0x8b, 0x8a,
    0x70, 0x3e, 0xb5, 0x66, 0x48, 0x03, 0xf6, 0x0e, 0x61, 0x35, 0x57, 0xb9, 0x86, 0xc1, 0x1d, 0x9e,
    0xe1, 0xf8, 0x98, 0x11, 0x69, 0xd9, 0x8e, 0x94, 0x9b, 0x1e, 0x87, 0xe9, 0xce, 0x55, 0x28, 0xdf,
    0x8c, 0xa1, 0x89, 0x0d, 0xbf, 0xe6, 0x42, 0x68, 0x41, 0x99, 0x2d, 0x0f, 0xb0, 0x54, 0xbb, 0x16
};

inline __m128i load_128(const uint8_t b[16]) {
    return _mm_loadu_si128(reinterpret_cast<const __m128i*>(b));
}

inline void store_128(__m128i v, uint8_t b[16]) {
    _mm_storeu_si128(reinterpret_cast<__m128i*>(b), v);
}

inline uint8_t xtime(uint8_t x) {
    return static_cast<uint8_t>((x << 1) ^ ((x & 0x80) ? 0x1b : 0x00));
}

void add_round_key(const uint8_t s[16], const uint8_t rk[16], uint8_t out[16]) {
    for (int i = 0; i < 16; ++i) {
        out[i] = s[i] ^ rk[i];
    }
}

void sub_bytes(const uint8_t s[16], uint8_t out[16]) {
    for (int i = 0; i < 16; ++i) {
        out[i] = SBOX[s[i]];
    }
}

void shift_rows(const uint8_t s[16], uint8_t out[16]) {
    uint8_t t[16];
    // Column-major layout: index = col * 4 + row
    t[0] = s[0];   t[4] = s[4];   t[8]  = s[8];   t[12] = s[12];
    t[1] = s[5];   t[5] = s[9];   t[9]  = s[13];  t[13] = s[1];
    t[2] = s[10];  t[6] = s[14];  t[10] = s[2];   t[14] = s[6];
    t[3] = s[15];  t[7] = s[3];   t[11] = s[7];   t[15] = s[11];
    memcpy(out, t, 16);
}

void mix_columns(const uint8_t s[16], uint8_t out[16]) {
    uint8_t t[16];
    for (int c = 0; c < 4; ++c) {
        const int i = 4 * c;
        const uint8_t a0 = s[i + 0];
        const uint8_t a1 = s[i + 1];
        const uint8_t a2 = s[i + 2];
        const uint8_t a3 = s[i + 3];
        const uint8_t x = a0 ^ a1 ^ a2 ^ a3;
        t[i + 0] = a0 ^ x ^ xtime(a0 ^ a1);
        t[i + 1] = a1 ^ x ^ xtime(a1 ^ a2);
        t[i + 2] = a2 ^ x ^ xtime(a2 ^ a3);
        t[i + 3] = a3 ^ x ^ xtime(a3 ^ a0);
    }
    memcpy(out, t, 16);
}

template <typename Fn>
void map_set(const uint8_t in[256][16], uint8_t out[256][16], Fn&& fn) {
    for (int i = 0; i < 256; ++i) {
        fn(in[i], out[i]);
    }
}

// Construct a Lambda-set P = {P_0, ..., P_255} where byte `active_pos`
// takes all 256 values and the other 15 bytes remain constant (Section 4.4.1, Eq. 4.159).
void build_lambda_set(const uint8_t constants[16], int active_pos, uint8_t p[256][16]) {
    for (int i = 0; i < 256; ++i) {
        memcpy(p[i], constants, 16);
        p[i][active_pos] = static_cast<uint8_t>(i);
    }
}

// Classify the integral property of a single byte position across 256 texts:
//   'C' = Constant (all 256 values identical)
//   'A' = All      (all 256 values 0..255 appear exactly once)
//   'B' = Balanced (XOR sum of all 256 values is 0)
//   '?' = Unknown  (XOR sum is nonzero)
char classify_byte(const uint8_t set[256][16], int pos) {
    bool seen[256] = {false};
    int distinct = 0;
    uint8_t xor_sum = 0;
    bool all_equal = true;
    const uint8_t first = set[0][pos];

    for (int i = 0; i < 256; ++i) {
        const uint8_t v = set[i][pos];
        if (v != first) {
            all_equal = false;
        }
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

void analyze_set(const uint8_t set[256][16], char props[16]) {
    for (int pos = 0; pos < 16; ++pos) {
        props[pos] = classify_byte(set, pos);
    }
}

bool all_have_balanced_property(const uint8_t set[256][16]) {
    for (int pos = 0; pos < 16; ++pos) {
        uint8_t xor_sum = 0;
        for (int i = 0; i < 256; ++i) {
            xor_sum ^= set[i][pos];
        }
        if (xor_sum != 0) return false;
    }
    return true;
}

void print_state_grid(const char* label, const char props[16]) {
    cout << "  " << left << setw(24) << label << ": ";
    for (int r = 0; r < 4; ++r) {
        if (r > 0) cout << "                            ";
        cout << "[ ";
        for (int c = 0; c < 4; ++c) {
            cout << props[4 * c + r] << ' ';
        }
        cout << "]\n";
    }
    cout << "\n";
}

// 3-round integral distinguishing attack (Section 4.4.8, Algorithm 4.8):
// Returns 0 if XOR_{i=0..255} C_i == 0 in all 16 bytes (3-round AES),
// or 1 otherwise (random permutation / full AES).
template <typename OracleFn>
int distinguish_3_rounds_alg_4_8(OracleFn&& oracle, const uint8_t constants[16], int active_pos) {
    __m128i tmp = _mm_setzero_si128();
    uint8_t p[16];
    uint8_t c[16];
    memcpy(p, constants, 16);
    for (int i = 0; i < 256; ++i) {
        p[active_pos] = static_cast<uint8_t>(i);
        oracle(p, c);
        tmp = _mm_xor_si128(tmp, load_128(c));
    }
    const __m128i eq = _mm_cmpeq_epi8(tmp, _mm_setzero_si128());
    return (_mm_movemask_epi8(eq) == 0xFFFF) ? 0 : 1;
}

} // namespace

int main() {
    // Generate a fresh random 128-bit secret key on every execution
    random_device rd;
    mt19937 rng(rd());

    uint8_t secret_key[16];
    for (int i = 0; i < 16; ++i) {
        secret_key[i] = static_cast<uint8_t>(rng() & 0xFF);
    }

    __m128i rnd_key[11];
    key_schedule(load_128(secret_key), rnd_key);

    uint8_t sk[11][16];
    for (int r = 0; r <= 10; ++r) {
        store_128(rnd_key[r], sk[r]);
    }

    const uint8_t constants[16] = {
        0xae, 0x2d, 0x8a, 0x57, 0x1e, 0x03, 0xac, 0x9c,
        0x9e, 0xb7, 0x6f, 0xac, 0x45, 0xaf, 0x8e, 0x51
    };
    const int active_pos = 0;

    uint8_t P[256][16];
    build_lambda_set(constants, active_pos, P);

    cout << "================================================================\n";
    cout << "  3-Round AES Integral Distinguisher (Sasaki Book, Sec. 4.4.8)\n";
    cout << "================================================================\n\n";

    // -------------------------------------------------------------------------
    // Part 1: State-by-state trace of 3-Round Integral Property (Figure 4.41)
    // -------------------------------------------------------------------------
    cout << "[Part 1] State-by-state trace of 3-round AES (Fig. 4.41)\n";
    cout << "Legend: C = Constant, A = All (0..255), B = Balanced (XOR=0), ? = Unknown\n\n";

    uint8_t state[256][16];
    uint8_t C_3[256][16];
    char props[16];

    auto trace_step = [&](const char* label, const uint8_t s[256][16]) {
        analyze_set(s, props);
        print_state_grid(label, props);
    };

    trace_step("Plaintext P", P);

    // Round 1
    map_set(P,     state, [&](const uint8_t in[16], uint8_t out[16]) { add_round_key(in, sk[0], out); });
    trace_step("Round 1 S1^I  (AK0)", state);
    map_set(state, state, sub_bytes);
    trace_step("Round 1 S1^SB (SB)",  state);
    map_set(state, state, shift_rows);
    trace_step("Round 1 S1^SR (SR)",  state);
    map_set(state, state, mix_columns);
    trace_step("Round 1 S1^MC (MC)",  state);
    map_set(state, state, [&](const uint8_t in[16], uint8_t out[16]) { add_round_key(in, sk[1], out); });
    trace_step("Round 2 S2^I  (AK1)", state);

    // Round 2
    map_set(state, state, sub_bytes);
    trace_step("Round 2 S2^SB (SB)",  state);
    map_set(state, state, shift_rows);
    trace_step("Round 2 S2^SR (SR)",  state);
    map_set(state, state, mix_columns);
    trace_step("Round 2 S2^MC (MC)",  state);
    map_set(state, state, [&](const uint8_t in[16], uint8_t out[16]) { add_round_key(in, sk[2], out); });
    trace_step("Round 3 S3^I  (AK2)", state);

    // Round 3
    map_set(state, state, sub_bytes);
    trace_step("Round 3 S3^SB (SB)",  state);
    map_set(state, state, shift_rows);
    trace_step("Round 3 S3^SR (SR)",  state);
    map_set(state, state, mix_columns);
    trace_step("Round 3 S3^MC (MC)",  state);

    map_set(P, C_3, [&](const uint8_t in[16], uint8_t out[16]) {
        store_128(enc_3_rounds(load_128(in), rnd_key), out);
    });
    trace_step("3R Cipher (AK3)",     C_3);

    if (!all_have_balanced_property(state) || !all_have_balanced_property(C_3)) {
        cerr << "3-round Balanced property verification failed.\n";
        return 1;
    }

    // Verify S3^MC ^ sk3 == enc_3_rounds
    for (int i = 0; i < 256; ++i) {
        uint8_t tmp[16];
        add_round_key(state[i], sk[3], tmp);
        if (memcmp(tmp, C_3[i], 16) != 0) {
            cerr << "Mismatch between scalar trace and enc_3_rounds at i=" << i << "\n";
            return 1;
        }
    }

    // -------------------------------------------------------------------------
    // Part 2: 3-Round Distinguishing Attack (Algorithm 4.8)
    // -------------------------------------------------------------------------
    cout << "[Part 2] 3-Round Integral Distinguisher (Algorithm 4.8)\n";

    auto aes_3_oracle = [&](const uint8_t in[16], uint8_t out[16]) {
        store_128(enc_3_rounds(load_128(in), rnd_key), out);
    };
    auto aes_10_oracle = [&](const uint8_t in[16], uint8_t out[16]) {
        store_128(enc(load_128(in), rnd_key), out);
    };

    const int d3_real = distinguish_3_rounds_alg_4_8(aes_3_oracle, constants, active_pos);
    const int d3_rand = distinguish_3_rounds_alg_4_8(aes_10_oracle, constants, active_pos);
    cout << "  3-round Balanced-property distinguisher (Algorithm 4.8):\n"
         << "    - Oracle = 3-round AES   : " << d3_real
         << (d3_real == 0 ? " (Detected 3-round AES)\n" : " (Unexpected)\n")
         << "    - Oracle = 10-round AES  : " << d3_rand
         << (d3_rand == 1 ? " (Detected Random/Full AES)\n" : " (Unexpected)\n");

    if (d3_real != 0 || d3_rand != 1) {
        cerr << "Distinguisher self-check failed.\n";
        return 1;
    }

    return 0;
}
