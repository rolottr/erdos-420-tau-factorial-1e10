// Engine A for Erdos #420: Exact census of F(f, n) = tau((n + floor(f(n)))!) / tau(n!)
// for f(n) = ln(n) (C=1, bands k=1..22 complete up to N = ceil(e^23)-1 = 9,744,803,446),
// PLUS simultaneous exact dyadic minima for f(n) = (ln n)^2 (C=2) and f(n) = (ln n)^3 (C=3)!
// Method: Telescoping g(m) = log(tau(m!)/tau((m-1)!)) via zero-division segmented product sieve
// with carried v_p(m!) counters (lazily initialized on entry via Legendre's formula) +
// fast exact log1p(1/v) table/Taylor + long double prefix sums + exact big-int rational checks.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using i64 = int64_t;
using u128 = __uint128_t;

static constexpr u64 CEIL_EK[24] = {
    1ULL,
    3ULL, 8ULL, 21ULL, 55ULL, 149ULL, 404ULL, 1097ULL, 2981ULL,
    8104ULL, 22027ULL, 59875ULL, 162755ULL, 442414ULL, 1202605ULL,
    3269018ULL, 8886111ULL, 24154953ULL, 65659970ULL, 178482301ULL,
    485165196ULL, 1318815735ULL, 3584912847ULL, 9744803447ULL
};

static constexpr int HIST_MAX = 1000;
static constexpr int HIST_BINS = (HIST_MAX - 1) * 1000;
static constexpr size_t SEG = 1 << 18;       // 262,144
static constexpr size_t PAD = 12400;         // floor((ln(9.75e9))^3) = 12167 < 12400
static constexpr size_t INV_TAB = 65536;

static double INV_LOG[INV_TAB];

static inline double fast_log1p_inv(u64 v) {
    if (v < INV_TAB) return INV_LOG[v];
    double x = 1.0 / (double)v;
    return x * (1.0 - x * (0.5 - x * (1.0 / 3.0 - 0.25 * x)));
}

static inline u64 legendre(u64 n, u32 p) {
    u64 s = 0;
    while (n >= p) { n /= p; s += n; }
    return s;
}

static inline u64 splitmix64(u64 x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static int exact_cmp_ratio(u64 n, int h, u64 p_num, u64 p_den, const std::vector<u32>& primes) {
    std::vector<u64> p_list;
    p_list.reserve(128);
    for (int j = 1; j <= h; ++j) {
        u64 m = n + (u64)j;
        for (u32 p : primes) {
            if ((u64)p * p > m) break;
            if (m % p == 0) {
                p_list.push_back(p);
                while (m % p == 0) m /= p;
            }
        }
        if (m > 1) p_list.push_back(m);
    }
    std::sort(p_list.begin(), p_list.end());
    p_list.erase(std::unique(p_list.begin(), p_list.end()), p_list.end());

    auto mul_limb = [](std::vector<u32>& a, u64 m) {
        u64 carry = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            u128 cur = (u128)a[i] * m + carry;
            a[i] = (u32)(cur % 1000000000ULL);
            carry = (u64)(cur / 1000000000ULL);
        }
        while (carry > 0) {
            a.push_back((u32)(carry % 1000000000ULL));
            carry /= 1000000000ULL;
        }
    };
    std::vector<u32> lhs = {(u32)(p_den % 1000000000ULL)};
    if (p_den >= 1000000000ULL) lhs.push_back((u32)(p_den / 1000000000ULL));
    std::vector<u32> rhs = {(u32)(p_num % 1000000000ULL)};
    if (p_num >= 1000000000ULL) rhs.push_back((u32)(p_num / 1000000000ULL));

    for (u64 p : p_list) {
        u64 v0 = 0, v1 = 0, t0 = n, t1 = n + (u64)h;
        while (t0 >= p) { t0 /= p; v0 += t0; }
        while (t1 >= p) { t1 /= p; v1 += t1; }
        mul_limb(lhs, v1 + 1);
        mul_limb(rhs, v0 + 1);
    }
    if (lhs.size() != rhs.size()) return lhs.size() < rhs.size() ? -1 : 1;
    for (size_t i = lhs.size(); i-- > 0;) {
        if (lhs[i] != rhs[i]) return lhs[i] < rhs[i] ? -1 : 1;
    }
    return 0;
}

static long double exact_logF(u64 n, int h, const std::vector<u32>& primes) {
    // Fast exact evaluation of log(tau((n+h)!)/tau(n!)) even for h ~ 12000:
    // Sieve [n+1, n+h] once!
    std::vector<u64> rem(h);
    for (int j = 0; j < h; ++j) rem[j] = n + (u64)j + 1;
    long double s = 0.0L;
    u64 mL = n + 1, mR = n + (u64)h;
    for (u32 p : primes) {
        if ((u64)p * p > mR) break;
        u64 r0 = mL % p;
        u64 off = r0 ? (p - r0) : 0;
        if (off >= (u64)h) continue;
        u64 v0 = legendre(n, p);
        u64 delta = 0;
        for (u64 idx = off; idx < (u64)h; idx += p) {
            while (rem[idx] % p == 0) { rem[idx] /= p; ++delta; }
        }
        if (delta > 0) s += std::log1p((long double)delta / (long double)(v0 + 1));
    }
    // Any rem[j] > 1 is a prime > sqrt(mR) (could appear multiple times if h > p, so sort!)
    std::vector<u64> bigs;
    for (int j = 0; j < h; ++j) if (rem[j] > 1) bigs.push_back(rem[j]);
    std::sort(bigs.begin(), bigs.end());
    for (size_t i = 0; i < bigs.size(); ) {
        u64 p = bigs[i];
        size_t j = i + 1;
        while (j < bigs.size() && bigs[j] == p) ++j;
        u64 delta = (u64)(j - i);
        u64 v0 = n / p; // since p > sqrt(mR), p^2 > mR >= n
        s += std::log1p((long double)delta / (long double)(v0 + 1));
        i = j;
    }
    return s;
}

struct BandStat {
    u64 count = 0, cnt_ge2 = 0, cnt_lt32 = 0;
    long double min_logF = 1e18L; u64 min_n = 0;
    long double max_logF = -1.0L; u64 max_n = 0;
    long double sum_logF = 0.0L;
};
struct DyadStat { long double min_logF = 1e18L; u64 min_n = 0; };
struct WorkerOut {
    BandStat bands[24];
    DyadStat dyad1[36], dyad2[36], dyad3[36];
    std::vector<u32> hist;
    u64 exact_checks = 0;
    WorkerOut() : hist(HIST_BINS, 0) {}
};
static inline int dyad_idx(u64 n) { return 63 - __builtin_clzll(n); }

int main(int argc, char** argv) {
    int max_k = (argc >= 2) ? std::atoi(argv[1]) : 22;
    if (max_k < 1 || max_k > 22) { std::fprintf(stderr, "max_k in 1..22\n"); return 1; }
    u64 N = CEIL_EK[max_k + 1] - 1;
    u64 M_END = N + PAD;

    for (size_t i = 1; i < INV_TAB; ++i) INV_LOG[i] = std::log1p(1.0 / (double)i);

    u32 P_LIM = (u32)std::sqrt((long double)M_END) + 100;
    std::vector<uint8_t> is_comp(P_LIM + 1, 0);
    std::vector<u32> primes;
    for (u32 i = 2; i <= P_LIM; ++i) {
        if (!is_comp[i]) {
            primes.push_back(i);
            if ((u64)i * i <= P_LIM) {
                for (u32 j = i * i; j <= P_LIM; j += i) is_comp[j] = 1;
            }
        }
    }

    // Exact thresholds for h2 = floor((ln n)^2) and h3 = floor((ln n)^3)
    // thr2[h] = ceil(exp(sqrt(h))), thr3[h] = ceil(exp(cbrt(h)))
    static constexpr int MAX_H2 = 550;
    static constexpr int MAX_H3 = 12350;
    std::vector<u64> thr2(MAX_H2), thr3(MAX_H3);
    for (int h = 0; h < MAX_H2; ++h) thr2[h] = (u64)std::ceil(std::exp(std::sqrt((long double)h)));
    for (int h = 0; h < MAX_H3; ++h) thr3[h] = (u64)std::ceil(std::exp(std::cbrt((long double)h)));

    const long double LOG2_LD = std::log(2.0L);
    const long double LOG32_LD = std::log(1.5L);

    auto t0 = std::chrono::steady_clock::now();
    std::printf("ENGINE=A max_k=%d N=%llu primes_up_to=%u n_primes=%zu\n",
                max_k, (unsigned long long)N, P_LIM, primes.size());
    std::fflush(stdout);

    u64 mid = (3 + N) / 2;
    u64 ranges[2][2] = {{3, mid}, {mid + 1, N}};
    WorkerOut wout[2];

    auto run_chunk = [&](int tid) {
        u64 start_n = ranges[tid][0];
        u64 end_n   = ranges[tid][1];
        if (start_n > end_n) return;
        WorkerOut& out = wout[tid];

        const size_t np = primes.size();
        std::vector<u64> vp(np, 0);
        size_t active_np = 0; // all pi < active_np have up-to-date vp[pi] = v_p((mL-1)!)

        std::vector<u64> prod(SEG + PAD);
        std::vector<double> g_win(SEG + PAD);
        std::vector<long double> pref(SEG + PAD + 1);

        auto sieve_block = [&](u64 mL, size_t len, double* g_dst) {
            u64 mR = mL + len - 1;
            for (size_t i = 0; i < len; ++i) { prod[i] = 1ULL; g_dst[i] = 0.0; }
            for (size_t pi = 0; pi < np; ++pi) {
                u32 p = primes[pi];
                if ((u64)p * p > mR) break;
                if (pi >= active_np) {
                    vp[pi] = legendre(mL - 1, p);
                    active_np = pi + 1;
                }
                u64 rem0 = mL % p;
                u64 off = rem0 ? (p - rem0) : 0;
                if (off >= len) continue;
                u64 v = vp[pi];
                u64 m_first = mL + off;
                u64 q_first = m_first / p;
                u32 cnt_p2 = (u32)(p - (q_first % p));
                if (cnt_p2 == p) cnt_p2 = 0;

                for (size_t idx = (size_t)off; idx < len; idx += p) {
                    if (cnt_p2 != 0) {
                        --cnt_p2;
                        prod[idx] *= p;
                        u64 v1 = ++v;
                        g_dst[idx] += fast_log1p_inv(v1);
                    } else {
                        cnt_p2 = p - 1;
                        u64 m = mL + idx;
                        u64 pw = (u64)p * p;
                        u64 t = m / pw;
                        u32 a = 2;
                        while (t % p == 0) { t /= p; pw *= p; ++a; }
                        prod[idx] *= pw;
                        g_dst[idx] += std::log1p((double)a / (double)(v + 1));
                        v += a;
                    }
                }
                vp[pi] = v;
            }
            for (size_t i = 0; i < len; ++i) {
                u64 m = mL + i;
                if (prod[i] < m) {
                    g_dst[i] += fast_log1p_inv(prod[i]);
                }
            }
        };

        size_t init_len = (size_t)std::min<u64>(PAD, end_n + PAD - start_n);
        sieve_block(start_n + 1, init_len, g_win.data());
        u64 next_m = start_n + 1 + init_len;

        int cur_k = 1;  while (cur_k <= 22 && CEIL_EK[cur_k + 1] <= start_n) ++cur_k;
        int cur_h2 = 0; while (cur_h2 + 1 < MAX_H2 && thr2[cur_h2 + 1] <= start_n) ++cur_h2;
        int cur_h3 = 0; while (cur_h3 + 1 < MAX_H3 && thr3[cur_h3 + 1] <= start_n) ++cur_h3;

        for (u64 nL = start_n; nL <= end_n; nL += SEG) {
            u64 nR = std::min<u64>(end_n, nL + SEG - 1);
            size_t nlen = (size_t)(nR - nL + 1);
            u64 need_end = nR + PAD;
            if (next_m <= need_end) {
                size_t slen = (size_t)(need_end - next_m + 1);
                sieve_block(next_m, slen, g_win.data() + (next_m - (nL + 1)));
                next_m = need_end + 1;
            }
            size_t tot_g = nlen + PAD;
            pref[0] = 0.0L;
            for (size_t i = 0; i < tot_g; ++i) pref[i + 1] = pref[i] + (long double)g_win[i];

            for (size_t i = 0; i < nlen; ++i) {
                u64 n = nL + i;
                while (cur_k <= 22 && n >= CEIL_EK[cur_k + 1]) ++cur_k;
                while (cur_h2 + 1 < MAX_H2 && n >= thr2[cur_h2 + 1]) ++cur_h2;
                while (cur_h3 + 1 < MAX_H3 && n >= thr3[cur_h3 + 1]) ++cur_h3;

                long double lf1 = pref[i + cur_k] - pref[i];
                BandStat& bs = out.bands[cur_k];
                bs.count++;
                bs.sum_logF += lf1;

                bool ge2;
                if (std::fabs(lf1 - LOG2_LD) < 1e-10L) {
                    out.exact_checks++;
                    ge2 = (exact_cmp_ratio(n, cur_k, 2, 1, primes) >= 0);
                } else ge2 = (lf1 >= LOG2_LD);
                if (ge2) bs.cnt_ge2++;

                bool lt32;
                if (std::fabs(lf1 - LOG32_LD) < 1e-10L) {
                    out.exact_checks++;
                    lt32 = (exact_cmp_ratio(n, cur_k, 3, 2, primes) < 0);
                } else lt32 = (lf1 < LOG32_LD);
                if (lt32) bs.cnt_lt32++;

                if (lf1 < bs.min_logF) { bs.min_logF = lf1; bs.min_n = n; }
                if (lf1 > bs.max_logF) { bs.max_logF = lf1; bs.max_n = n; }

                if (lf1 < 6.90775528L) {
                    double Fval = std::exp((double)lf1);
                    if (Fval >= 1.0 && Fval < (double)HIST_MAX) {
                        double scaled = (Fval - 1.0) * 1000.0;
                        i64 bin = (i64)scaled;
                        if (std::fabs(scaled - std::round(scaled)) < 1e-6) {
                            i64 b_near = (i64)std::llround(scaled);
                            if (b_near >= 0 && b_near <= HIST_BINS) {
                                out.exact_checks++;
                                int cmp = exact_cmp_ratio(n, cur_k, (u64)(1000 + b_near), 1000ULL, primes);
                                bin = (cmp < 0) ? (b_near - 1) : b_near;
                            }
                        }
                        if (bin >= 0 && bin < HIST_BINS) out.hist[(size_t)bin]++;
                    }
                }

                int d = dyad_idx(n);
                if (lf1 < out.dyad1[d].min_logF) { out.dyad1[d].min_logF = lf1; out.dyad1[d].min_n = n; }
                long double lf2 = pref[i + cur_h2] - pref[i];
                if (lf2 < out.dyad2[d].min_logF) { out.dyad2[d].min_logF = lf2; out.dyad2[d].min_n = n; }
                long double lf3 = pref[i + cur_h3] - pref[i];
                if (lf3 < out.dyad3[d].min_logF) { out.dyad3[d].min_logF = lf3; out.dyad3[d].min_n = n; }
            }

            if (nR < end_n) {
                std::memmove(g_win.data(), g_win.data() + nlen, PAD * sizeof(double));
            }
        }
    };

    std::thread ta(run_chunk, 0), tb(run_chunk, 1);
    ta.join(); tb.join();

    BandStat bands[24];
    DyadStat dyad1[36], dyad2[36], dyad3[36];
    u64 exact_checks = wout[0].exact_checks + wout[1].exact_checks;
    for (int k = 1; k <= max_k; ++k) {
        for (int t = 0; t < 2; ++t) {
            bands[k].count += wout[t].bands[k].count;
            bands[k].cnt_ge2 += wout[t].bands[k].cnt_ge2;
            bands[k].cnt_lt32 += wout[t].bands[k].cnt_lt32;
            bands[k].sum_logF += wout[t].bands[k].sum_logF;
            if (wout[t].bands[k].min_n != 0 &&
                (bands[k].min_n == 0 || wout[t].bands[k].min_logF < bands[k].min_logF ||
                 (wout[t].bands[k].min_logF == bands[k].min_logF && wout[t].bands[k].min_n < bands[k].min_n))) {
                bands[k].min_logF = wout[t].bands[k].min_logF; bands[k].min_n = wout[t].bands[k].min_n;
            }
            if (wout[t].bands[k].max_n != 0 &&
                (bands[k].max_n == 0 || wout[t].bands[k].max_logF > bands[k].max_logF ||
                 (wout[t].bands[k].max_logF == bands[k].max_logF && wout[t].bands[k].max_n < bands[k].max_n))) {
                bands[k].max_logF = wout[t].bands[k].max_logF; bands[k].max_n = wout[t].bands[k].max_n;
            }
        }
    }
    for (int d = 1; d < 36; ++d) {
        for (int t = 0; t < 2; ++t) {
            if (wout[t].dyad1[d].min_n && (dyad1[d].min_n == 0 || wout[t].dyad1[d].min_logF < dyad1[d].min_logF))
                dyad1[d] = wout[t].dyad1[d];
            if (wout[t].dyad2[d].min_n && (dyad2[d].min_n == 0 || wout[t].dyad2[d].min_logF < dyad2[d].min_logF))
                dyad2[d] = wout[t].dyad2[d];
            if (wout[t].dyad3[d].min_n && (dyad3[d].min_n == 0 || wout[t].dyad3[d].min_logF < dyad3[d].min_logF))
                dyad3[d] = wout[t].dyad3[d];
        }
    }
    u64 hist_hash = 0, hit_bins = 0;
    int first_empty_bin = -1;
    for (int b = 0; b < HIST_BINS; ++b) {
        u32 c = wout[0].hist[b] + wout[1].hist[b];
        if (c > 0) hit_bins++;
        else if (first_empty_bin < 0) first_empty_bin = b;
        hist_hash ^= splitmix64(((u64)b << 32) ^ (u64)c);
    }

    for (int k = 1; k <= max_k; ++k) {
        long double ex_min = std::exp(exact_logF(bands[k].min_n, k, primes));
        long double ex_max = std::exp(exact_logF(bands[k].max_n, k, primes));
        std::printf("A_BAND k=%2d cnt=%llu ge2=%llu lt32=%llu min=%.12Lf@%llu max=%.12Lf@%llu mean_logF=%.9Lf\n",
                    k, (unsigned long long)bands[k].count,
                    (unsigned long long)bands[k].cnt_ge2, (unsigned long long)bands[k].cnt_lt32,
                    ex_min, (unsigned long long)bands[k].min_n,
                    ex_max, (unsigned long long)bands[k].max_n,
                    bands[k].sum_logF / (long double)bands[k].count);
    }
    for (int d = 1; d < 36; ++d) {
        if (dyad1[d].min_n == 0) continue;
        long double ln1 = std::log((long double)dyad1[d].min_n);
        long double ln2 = std::log((long double)dyad2[d].min_n);
        long double ln3 = std::log((long double)dyad3[d].min_n);
        int h1 = (int)std::floor(ln1);
        int h2 = (int)std::floor(ln2 * ln2);
        int h3 = (int)std::floor(ln3 * ln3 * ln3);
        long double lf1 = exact_logF(dyad1[d].min_n, h1, primes);
        long double lf2 = exact_logF(dyad2[d].min_n, h2, primes);
        long double lf3 = exact_logF(dyad3[d].min_n, h3, primes);
        std::printf("A_DYAD d=%2d C1=%.9Lf@%llu C2=%.6Lf@%llu C3_log=%.12Lf@%llu\n",
                    d, std::exp(lf1), (unsigned long long)dyad1[d].min_n,
                    std::exp(lf2), (unsigned long long)dyad2[d].min_n,
                    lf3, (unsigned long long)dyad3[d].min_n);
    }
    auto t1 = std::chrono::steady_clock::now();
    std::printf("A_DONE max_k=%d N=%llu first_empty=%.3f hit_bins=%llu hist_hash=%016llx exact_checks=%llu total_s=%.3f\n",
                max_k, (unsigned long long)N,
                first_empty_bin >= 0 ? (1.0 + first_empty_bin / 1000.0) : (double)HIST_MAX,
                (unsigned long long)hit_bins, (unsigned long long)hist_hash,
                (unsigned long long)exact_checks,
                std::chrono::duration<double>(t1 - t0).count());
    return 0;
}
