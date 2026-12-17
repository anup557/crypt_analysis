#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <thread>
#include <vector>

#include "des.h"

using namespace std;

namespace {

struct SetAEntry {
	uint32_t l_c0;
	uint32_t r_c0;
	uint32_t l_p0;
};

struct AttackResult {
	bool found = false;
	uint64_t recovered_rk48 = 0;
	uint64_t p0 = 0, c0 = 0;
	uint64_t p1 = 0, c1 = 0;
	uint64_t queries = 0;
	size_t batches = 0;
	size_t candidate_pairs = 0;
};

static inline uint32_t permute32(uint32_t x) {
	x ^= x >> 16;
	x *= 0x85ebca6bu;
	x ^= x >> 13;
	x *= 0xc2b2ae35u;
	x ^= x >> 16;
	return x;
}

static inline uint32_t inv_perm_p(uint32_t delta) {
	uint32_t y = 0;
	for (int i = 0; i < 32; i++) {
		y |= ((delta >> (31 - i)) & 1u) << (32 - perm_table[i]);
	}
	return y;
}

static inline uint32_t extract_e_chunk(uint32_t right, int sbox) {
	if ((sbox & 1) == 0) {
		return (des_rotr32(right, 3) >> (24 - 4 * sbox)) & 0x3fu;
	}
	return (des_rotl32(right, 1) >> (24 - 4 * (sbox - 1))) & 0x3fu;
}

static inline uint32_t eval_sbox(int sbox, uint32_t b6) {
	uint32_t row = (((b6 >> 5) & 1u) << 1) | (b6 & 1u);
	uint32_t col = (b6 >> 1) & 0xfu;
	return static_cast<uint32_t>(SB_table[sbox][row][col]);
}

/*
 * Single-round algebraic/S-box key recovery from a candidate slid pair:
 *   f(r_p0, k) = l_p0 ^ r_p1
 *   f(l_c0, k) = r_c0 ^ l_c1
 * Uses P^-1 to decouple the 8 S-boxes and checks all 64 subkey guesses per S-box.
 */
template <typename Oracle>
bool recover_round_key_from_pair(
	uint64_t p0, uint64_t c0,
	uint64_t p1, uint64_t c1,
	uint32_t r_p0, uint32_t delta_p,
	uint32_t l_c0, uint32_t delta_c,
	Oracle &&oracle,
	uint64_t &out_rk48) {
	const uint32_t y_p = inv_perm_p(delta_p);
	const uint32_t y_c = inv_perm_p(delta_c);

	vector<uint8_t> sbox_cands[8];
	for (int s = 0; s < 8; s++) {
		const uint32_t e_p = extract_e_chunk(r_p0, s);
		const uint32_t e_c = extract_e_chunk(l_c0, s);
		const uint32_t out_p = (y_p >> (28 - 4 * s)) & 0xfu;
		const uint32_t out_c = (y_c >> (28 - 4 * s)) & 0xfu;

		for (uint32_t ks = 0; ks < 64; ks++) {
			if (eval_sbox(s, e_p ^ ks) == out_p && eval_sbox(s, e_c ^ ks) == out_c) {
				sbox_cands[s].push_back(static_cast<uint8_t>(ks));
			}
		}
		if (sbox_cands[s].empty()) {
			return false;
		}
	}

	auto dfs = [&](auto &self, int s, uint64_t rk48) -> bool {
		if (s == 8) {
			uint64_t rk_packed[no_of_rounds];
			const uint64_t packed = des_pack_rk(rk48);
			for (int r = 0; r < no_of_rounds; r++) {
				rk_packed[r] = packed;
			}
			if (des_encrypt_block(p0, rk_packed) == c0 &&
			    des_encrypt_block(p1, rk_packed) == c1) {
				const uint64_t verify_p = 0x0123456789ABCDEFULL;
				if (des_encrypt_block(verify_p, rk_packed) == oracle(verify_p)) {
					out_rk48 = rk48;
					return true;
				}
			}
			return false;
		}
		for (uint8_t ks : sbox_cands[s]) {
			const uint64_t next_rk = rk48 | (static_cast<uint64_t>(ks) << (42 - 6 * s));
			if (self(self, s + 1, next_rk)) {
				return true;
			}
		}
		return false;
	};

	return dfs(dfs, 0, 0ULL);
}

/* Parallel sort of SetAEntry by l_c0 using chunk sorting + multi-way merge. */
void parallel_sort_set_a(vector<SetAEntry> &set_a, unsigned num_threads) {
	auto cmp = [](const SetAEntry &a, const SetAEntry &b) {
		return a.l_c0 < b.l_c0;
	};
	const size_t n = set_a.size();
	if (num_threads <= 1 || n < (1u << 14)) {
		sort(set_a.begin(), set_a.end(), cmp);
		return;
	}

	vector<pair<size_t, size_t>> ranges;
	ranges.reserve(num_threads);
	for (unsigned t = 0; t < num_threads; t++) {
		size_t begin = (n * t) / num_threads;
		size_t end = (n * (t + 1)) / num_threads;
		if (begin < end) {
			ranges.emplace_back(begin, end);
		}
	}

	vector<thread> workers;
	workers.reserve(ranges.size());
	for (auto [begin, end] : ranges) {
		workers.emplace_back([&, begin, end]() {
			sort(set_a.begin() + begin, set_a.begin() + end, cmp);
		});
	}
	for (auto &w : workers) {
		w.join();
	}

	while (ranges.size() > 1) {
		vector<pair<size_t, size_t>> next_ranges;
		vector<thread> mergers;
		for (size_t i = 0; i + 1 < ranges.size(); i += 2) {
			size_t b = ranges[i].first;
			size_t m = ranges[i].second;
			size_t e = ranges[i + 1].second;
			next_ranges.emplace_back(b, e);
			mergers.emplace_back([&, b, m, e]() {
				inplace_merge(set_a.begin() + b, set_a.begin() + m, set_a.begin() + e, cmp);
			});
		}
		if (ranges.size() & 1u) {
			next_ranges.push_back(ranges.back());
		}
		for (auto &m : mergers) {
			m.join();
		}
		ranges = move(next_ranges);
	}
}

/*
 * Multi-threaded birthday-paradox slide attack exploiting DES's Feistel structure:
 *   In IP-space, a slid pair satisfies:
 *     IP(P0) = (L_P0, c),           IP(P1) = (c, L_P0 ^ f(c, k))
 *     IP(C0) = (L_C0, R_C0),        IP(C1) = (R_C0 ^ f(L_C0, k), L_C0)
 *   Choosing M = 2^17 entries in Set A = {(L_i, c)} and Set B = {(c, R_j')}
 *   yields M^2 = 2^34 candidate pairs (expected 4 slid pairs per batch, >98%
 *   chance per batch) using 2^18 oracle queries per batch, then filters via
 *   R_C1 == L_C0 in O(M log M) time.
 *   Oracle must be safe for concurrent invocation across threads.
 */
template <typename Oracle>
AttackResult run_slide_attack(
	Oracle &&oracle,
	unsigned num_threads,
	uint64_t seed,
	size_t max_batches = 16) {
	constexpr size_t M = 1u << 17;  // 131,072 entries per set
	constexpr size_t CHUNK = 1024;
	if (num_threads == 0) {
		num_threads = 1;
	}

	mt19937_64 rng(seed);
	AttackResult res;
	vector<SetAEntry> set_a(M);

	for (size_t batch = 1; batch <= max_batches; batch++) {
		res.batches = batch;
		const uint32_t c = static_cast<uint32_t>(rng());
		const uint32_t l_offset = static_cast<uint32_t>(rng());
		const uint32_t r_offset = static_cast<uint32_t>(rng());

		// 1. Parallel Set A generation: IP(P0) = (L_i, c)
		{
			vector<thread> workers;
			workers.reserve(num_threads);
			for (unsigned t = 0; t < num_threads; t++) {
				const size_t begin = (M * t) / num_threads;
				const size_t end = (M * (t + 1)) / num_threads;
				workers.emplace_back([&, begin, end]() {
					for (size_t i = begin; i < end; i++) {
						const uint32_t l_p0 = permute32(static_cast<uint32_t>(i) ^ l_offset);
						const uint64_t p0 = des_ip_inv((static_cast<uint64_t>(l_p0) << 32) | c);
						const uint64_t c0 = oracle(p0);
						const uint64_t ip_c0 = des_ip(c0);
						set_a[i] = {
							static_cast<uint32_t>(ip_c0 >> 32),
							static_cast<uint32_t>(ip_c0),
							l_p0
						};
					}
				});
			}
			for (auto &w : workers) {
				w.join();
			}
			res.queries += M;
		}

		// 2. Parallel sort of Set A by l_c0
		parallel_sort_set_a(set_a, num_threads);

		// 3. Parallel Set B generation + lookup + S-box key recovery with atomic early stop
		atomic<size_t> next_j{0};
		atomic<bool> found{false};
		atomic<uint64_t> batch_queries{0};
		atomic<size_t> batch_cands{0};
		mutex res_mutex;

		{
			vector<thread> workers;
			workers.reserve(num_threads);
			for (unsigned t = 0; t < num_threads; t++) {
				workers.emplace_back([&]() {
					uint64_t local_queries = 0;
					size_t local_cands = 0;

					while (!found.load(memory_order_relaxed)) {
						const size_t begin = next_j.fetch_add(CHUNK, memory_order_relaxed);
						if (begin >= M) {
							break;
						}
						const size_t end = min(begin + CHUNK, M);

						for (size_t j = begin; j < end; j++) {
							if (found.load(memory_order_relaxed)) {
								break;
							}
							const uint32_t r_p1 = permute32(static_cast<uint32_t>(j) ^ r_offset);
							const uint64_t p1 = des_ip_inv((static_cast<uint64_t>(c) << 32) | r_p1);
							const uint64_t c1 = oracle(p1);
							local_queries++;
							const uint64_t ip_c1 = des_ip(c1);
							const uint32_t l_c1 = static_cast<uint32_t>(ip_c1 >> 32);
							const uint32_t r_c1 = static_cast<uint32_t>(ip_c1);

							auto it = lower_bound(
								set_a.begin(), set_a.end(), r_c1,
								[](const SetAEntry &entry, uint32_t target) { return entry.l_c0 < target; });

							while (it != set_a.end() && it->l_c0 == r_c1) {
								local_cands++;
								const uint64_t p0 = des_ip_inv((static_cast<uint64_t>(it->l_p0) << 32) | c);
								const uint64_t c0 = des_ip_inv((static_cast<uint64_t>(it->l_c0) << 32) | it->r_c0);
								const uint32_t delta_p = it->l_p0 ^ r_p1;
								const uint32_t delta_c = it->r_c0 ^ l_c1;

								uint64_t rk48 = 0;
								if (recover_round_key_from_pair(p0, c0, p1, c1, c, delta_p, it->l_c0, delta_c, oracle, rk48)) {
									lock_guard<mutex> lock(res_mutex);
									if (!found.exchange(true, memory_order_relaxed)) {
										res.found = true;
										res.recovered_rk48 = rk48;
										res.p0 = p0;
										res.c0 = c0;
										res.p1 = p1;
										res.c1 = c1;
									}
									break;
								}
								++it;
							}
						}
					}

					batch_queries.fetch_add(local_queries, memory_order_relaxed);
					batch_cands.fetch_add(local_cands, memory_order_relaxed);
				});
			}
			for (auto &w : workers) {
				w.join();
			}
		}

		res.queries += batch_queries.load(memory_order_relaxed);
		res.candidate_pairs += batch_cands.load(memory_order_relaxed);
		if (res.found) {
			return res;
		}
	}

	return res;
}

void print_attack_report(
	const char *label,
	unsigned num_threads,
	uint64_t expected_rk48,
	const AttackResult &res,
	double elapsed_ms) {
	cout << "=== " << label << " (" << num_threads << " threads) ===\n";
	cout << "Expected 48-bit round key : 0x" << hex << setw(12) << setfill('0') << expected_rk48 << "\n";
	if (res.found) {
		cout << "Recovered 48-bit round key: 0x" << setw(12) << setfill('0') << res.recovered_rk48
		     << (res.recovered_rk48 == expected_rk48 ? "  [MATCH]" : "  [MISMATCH]") << "\n";
		cout << "Slid pair P0 -> C0        : 0x" << setw(16) << res.p0 << " -> 0x" << setw(16) << res.c0 << "\n";
		cout << "Slid pair P1 -> C1        : 0x" << setw(16) << res.p1 << " -> 0x" << setw(16) << res.c1 << "\n";
	} else {
		cout << "Attack failed to find a slid pair within batch limit.\n";
	}
	cout << dec
	     << "Batches / Oracle queries  : " << res.batches << " / " << res.queries << "\n"
	     << "Filtered candidate pairs  : " << res.candidate_pairs << "\n"
	     << "Elapsed time              : " << fixed << setprecision(2) << elapsed_ms << " ms\n\n";
}

}  // namespace

int main(int argc, char **argv) {
	static constexpr uint64_t DES_WEAK_KEYS[4] = {
		0x0101010101010101ULL,
		0xFEFEFEFEFEFEFEFEULL,
		0xE0E0E0E0F1F1F1F1ULL,
		0x1F1F1F1F0E0E0E0EULL
	};

	random_device rd;
	uint64_t time_seed = static_cast<uint64_t>(
		chrono::high_resolution_clock::now().time_since_epoch().count());
	seed_seq seq{rd(), rd(), static_cast<unsigned>(time_seed), static_cast<unsigned>(time_seed >> 32)};
	mt19937_64 run_rng(seq);

	unsigned hw_threads = thread::hardware_concurrency();
	unsigned num_threads = hw_threads ? hw_threads : 4u;
	uint64_t weak_key = DES_WEAK_KEYS[run_rng() & 3ULL];
	uint64_t secret_rk48 = run_rng() & 0xFFFFFFFFFFFFULL;

	int pos_arg = 0;
	for (int i = 1; i < argc; i++) {
		if ((strcmp(argv[i], "-t") == 0 || strcmp(argv[i], "--threads") == 0) && i + 1 < argc) {
			unsigned parsed = static_cast<unsigned>(strtoul(argv[++i], nullptr, 10));
			if (parsed >= 1) {
				num_threads = parsed;
			}
		} else {
			if (pos_arg == 0) {
				weak_key = strtoull(argv[i], nullptr, 16);
			} else if (pos_arg == 1) {
				secret_rk48 = strtoull(argv[i], nullptr, 16) & 0xFFFFFFFFFFFFULL;
			}
			pos_arg++;
		}
	}

	// 1. Attack on unmodified standard DES (des() from des.h) with a randomly selected DES weak key
	uint64_t weak_rk_packed[no_of_rounds];
	des_set_key(weak_key, weak_rk_packed);
	const uint64_t expected_weak_rk48 = des_unpack_rk(weak_rk_packed[0]);
	const uint64_t seed1 = run_rng();
	const uint64_t seed2 = run_rng();

	cout << "Selected random 64-bit DES weak key: 0x"
	     << hex << setw(16) << setfill('0') << weak_key << dec << "\n";
	auto t0 = chrono::steady_clock::now();
	AttackResult res_weak = run_slide_attack([weak_key](uint64_t p) -> uint64_t {
		return static_cast<uint64_t>(des(static_cast<long>(p), static_cast<long>(weak_key)));
	}, num_threads, seed1);
	auto t1 = chrono::steady_clock::now();
	double ms_weak = chrono::duration<double, milli>(t1 - t0).count();
	print_attack_report("Slide Attack on Standard DES (Weak Key)", num_threads, expected_weak_rk48, res_weak, ms_weak);

	// 2. Attack on self-similar 16-round DES (random 48-bit round key repeated across all 16 rounds)
	uint64_t fixed_rk_packed[no_of_rounds];
	const uint64_t packed = des_pack_rk(secret_rk48);
	for (int r = 0; r < no_of_rounds; r++) {
		fixed_rk_packed[r] = packed;
	}

	auto t2 = chrono::steady_clock::now();
	AttackResult res_fixed = run_slide_attack([&fixed_rk_packed](uint64_t p) -> uint64_t {
		return des_encrypt_block(p, fixed_rk_packed);
	}, num_threads, seed2);
	auto t3 = chrono::steady_clock::now();
	double ms_fixed = chrono::duration<double, milli>(t3 - t2).count();
	print_attack_report("Slide Attack on 16-Round Self-Similar DES (Arbitrary 48-bit Round Key)", num_threads, secret_rk48, res_fixed, ms_fixed);

	return (res_weak.found && res_weak.recovered_rk48 == expected_weak_rk48 &&
	        res_fixed.found && res_fixed.recovered_rk48 == secret_rk48) ? 0 : 1;
}
