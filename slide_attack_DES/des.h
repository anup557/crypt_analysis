#ifndef DES_H
#define DES_H

#include <stdint.h>
#include "look_up_tables.h"

#define no_of_rounds 16

long k[16] = {0};							/* this is for round keys */

static inline uint32_t des_rotl32(uint32_t x, unsigned n) {
	return (x << n) | (x >> (32u - n));
}

static inline uint32_t des_rotr32(uint32_t x, unsigned n) {
	return (x >> n) | (x << (32u - n));
}

static inline uint32_t circ_shift_in_28_bit_u32(uint32_t msg, unsigned pos) {
	return ((msg << pos) | (msg >> (28u - pos))) & 0x0fffffffu;
}

static inline int circ_shift_in_28_bit(int msg, int pos) {		/* left circular shifting the msg to 'pos' position */
	return (int)circ_shift_in_28_bit_u32((uint32_t)msg & 0x0fffffffu, (unsigned)pos);
}

static inline uint64_t des_pc1(uint64_t key) {
	return PC1_fast_table[0][(key >> 57) & 0x7fu]
	     | PC1_fast_table[1][(key >> 49) & 0x7fu]
	     | PC1_fast_table[2][(key >> 41) & 0x7fu]
	     | PC1_fast_table[3][(key >> 33) & 0x7fu]
	     | PC1_fast_table[4][(key >> 25) & 0x7fu]
	     | PC1_fast_table[5][(key >> 17) & 0x7fu]
	     | PC1_fast_table[6][(key >>  9) & 0x7fu]
	     | PC1_fast_table[7][(key >>  1) & 0x7fu];
}

static inline uint64_t des_pc2_packed(uint64_t cd) {
	return PC2_fast_table[0][(cd >> 48) & 0xffu]
	     | PC2_fast_table[1][(cd >> 40) & 0xffu]
	     | PC2_fast_table[2][(cd >> 32) & 0xffu]
	     | PC2_fast_table[3][(cd >> 24) & 0xffu]
	     | PC2_fast_table[4][(cd >> 16) & 0xffu]
	     | PC2_fast_table[5][(cd >>  8) & 0xffu]
	     | PC2_fast_table[6][ cd        & 0xffu];
}

static inline uint64_t des_unpack_rk(uint64_t packed) {
	uint32_t ke = (uint32_t)(packed >> 32);
	uint32_t ko = (uint32_t)packed;
	return (((uint64_t)((ke >> 24) & 0x3fu)) << 42)
	     | (((uint64_t)((ko >> 24) & 0x3fu)) << 36)
	     | (((uint64_t)((ke >> 16) & 0x3fu)) << 30)
	     | (((uint64_t)((ko >> 16) & 0x3fu)) << 24)
	     | (((uint64_t)((ke >>  8) & 0x3fu)) << 18)
	     | (((uint64_t)((ko >>  8) & 0x3fu)) << 12)
	     | (((uint64_t)( ke        & 0x3fu)) <<  6)
	     |  ((uint64_t)( ko        & 0x3fu));
}

static inline uint64_t des_pack_rk(uint64_t rk48) {
	uint64_t k_even = (((rk48 >> 42) & 0x3fu) << 24)
	                | (((rk48 >> 30) & 0x3fu) << 16)
	                | (((rk48 >> 18) & 0x3fu) <<  8)
	                |  ((rk48 >>  6) & 0x3fu);
	uint64_t k_odd  = (((rk48 >> 36) & 0x3fu) << 24)
	                | (((rk48 >> 24) & 0x3fu) << 16)
	                | (((rk48 >> 12) & 0x3fu) <<  8)
	                |  ( rk48        & 0x3fu);
	return (k_even << 32) | k_odd;
}

static inline long PC_1(long key) {
	return (long)des_pc1((uint64_t)key);
}

static inline long PC_2(long round_key) {
	return (long)des_unpack_rk(des_pc2_packed((uint64_t)round_key));
}

/* Generates 16 packed round keys (k_even in upper 32 bits, k_odd in lower 32 bits). */
static inline void des_set_key(uint64_t key, uint64_t rk_packed[no_of_rounds]) {
	static const uint8_t shifts[no_of_rounds] = {
		1, 1, 2, 2, 2, 2, 2, 2, 1, 2, 2, 2, 2, 2, 2, 1
	};
	uint64_t cd = des_pc1(key);
	uint32_t c = (uint32_t)(cd >> 28);
	uint32_t d = (uint32_t)(cd & 0x0fffffffu);

	for (int round = 0; round < no_of_rounds; round++) {
		unsigned s = shifts[round];
		c = circ_shift_in_28_bit_u32(c, s);
		d = circ_shift_in_28_bit_u32(d, s);
		rk_packed[round] = des_pc2_packed(((uint64_t)c << 28) | d);
	}
}

static inline void key_gen(long key) {
	uint64_t rk_packed[no_of_rounds];
	des_set_key((uint64_t)key, rk_packed);
	for (int round = 0; round < no_of_rounds; round++) {
		k[round] = (long)des_unpack_rk(rk_packed[round]);
	}
}

static inline long SB(long right_48_bit) {
	uint64_t in = (uint64_t)right_48_bit;
	uint32_t out = 0;
	for (int i = 0; i < 8; i++) {
		uint32_t b = (uint32_t)((in >> (42 - 6 * i)) & 0x3fu);
		uint32_t sbox_val = (uint32_t)SB_table[i][(((b >> 5) & 1u) << 1) | (b & 1u)][(b >> 1) & 0xfu];
		out |= sbox_val << (28 - 4 * i);
	}
	return (long)out;
}

static inline uint32_t des_f_packed(uint32_t right, uint64_t rk_packed) {
	uint32_t u = des_rotr32(right, 3) ^ (uint32_t)(rk_packed >> 32);
	uint32_t v = des_rotl32(right, 1) ^ (uint32_t)rk_packed;
	return SP_table[0][(u >> 24) & 0x3fu]
	     | SP_table[2][(u >> 16) & 0x3fu]
	     | SP_table[4][(u >>  8) & 0x3fu]
	     | SP_table[6][ u        & 0x3fu]
	     | SP_table[1][(v >> 24) & 0x3fu]
	     | SP_table[3][(v >> 16) & 0x3fu]
	     | SP_table[5][(v >>  8) & 0x3fu]
	     | SP_table[7][ v        & 0x3fu];
}

static inline int f(int right, long round_key) {
	return (int)des_f_packed((uint32_t)right, des_pack_rk((uint64_t)round_key));
}

static inline void des_perm_op(uint32_t *a, uint32_t *b, unsigned n, uint32_t mask) {
	uint32_t t = ((*a >> n) ^ *b) & mask;
	*b ^= t;
	*a ^= (t << n);
}

static inline uint64_t des_ip(uint64_t msg) {
	uint32_t l = (uint32_t)(msg >> 32);
	uint32_t r = (uint32_t)msg;
	des_perm_op(&l, &r,  4u, 0x0f0f0f0fu);
	des_perm_op(&l, &r, 16u, 0x0000ffffu);
	des_perm_op(&r, &l,  2u, 0x33333333u);
	des_perm_op(&r, &l,  8u, 0x00ff00ffu);
	des_perm_op(&l, &r,  1u, 0x55555555u);
	return ((uint64_t)l << 32) | r;
}

static inline uint64_t des_ip_inv(uint64_t msg) {
	uint32_t l = (uint32_t)(msg >> 32);
	uint32_t r = (uint32_t)msg;
	des_perm_op(&l, &r,  1u, 0x55555555u);
	des_perm_op(&r, &l,  8u, 0x00ff00ffu);
	des_perm_op(&r, &l,  2u, 0x33333333u);
	des_perm_op(&l, &r, 16u, 0x0000ffffu);
	des_perm_op(&l, &r,  4u, 0x0f0f0f0fu);
	return ((uint64_t)l << 32) | r;
}

static inline long initial_perm(long msg) {						/* initial permutation */
	return (long)des_ip((uint64_t)msg);
}

static inline long inv_initial_perm(long msg) {					/* inv_initial permutation */
	return (long)des_ip_inv((uint64_t)msg);
}

/* Encrypts a single 64-bit block using precomputed packed round keys. */
static inline uint64_t des_encrypt_block(uint64_t msg, const uint64_t rk_packed[no_of_rounds]) {
	msg = des_ip(msg);
	uint32_t left  = (uint32_t)(msg >> 32);
	uint32_t right = (uint32_t)msg;

	for (int round = 0; round < no_of_rounds; round += 2) {
		left  ^= des_f_packed(right, rk_packed[round]);
		right ^= des_f_packed(left,  rk_packed[round + 1]);
	}

	return des_ip_inv(((uint64_t)right << 32) | left);
}

#ifdef __cplusplus
#define DES_THREAD_LOCAL thread_local
#else
#define DES_THREAD_LOCAL _Thread_local
#endif

static inline long des(long msg, long key) {
	static DES_THREAD_LOCAL uint64_t cached_key = 0;
	static DES_THREAD_LOCAL uint64_t cached_rk[no_of_rounds];
	static DES_THREAD_LOCAL int has_cached_key = 0;

	uint64_t ukey = (uint64_t)key;
	if (!has_cached_key || ukey != cached_key) {
		des_set_key(ukey, cached_rk);
		cached_key = ukey;
		has_cached_key = 1;
	}
	return (long)des_encrypt_block((uint64_t)msg, cached_rk);
}

#endif /* DES_H */
