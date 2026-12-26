# Erdős Problem #420 — Exact Census of $\tau((n+\lfloor f(n)\rfloor)!)/\tau(n!)$ Through Band $k=22$ ($N = 9{,}744{,}803{,}446$)

## Problem Statement
For $f(n) \ge 1$, define
$$F(f, n) = \frac{\tau\big((n + \lfloor f(n) \rfloor)!\big)}{\tau(n!)},$$
where $\tau(m)$ counts the divisors of $m$. Erdős–Graham–Ivić–Pomerance (Erdős Problem #<!-- const:problem -->420<!-- /const -->) asks whether $\lim_{n\to\infty} F((\log n)^C, n) = \infty$ for $C > 1$, and how $F(\log n, n)$ distributes in $[1, \infty)$ (in particular, density of values near $1$, density in $[1, \infty)$, and whether $\liminf F(\log n, n) = 1$).

## Summary of Results (7.39× Past `backlands420` & 195× Past `davidbp87-droid`)
Using a telescoping prefix-sum identity
$$\log F(f, n) = \sum_{m=n+1}^{n+\lfloor f(n)\rfloor} g(m), \qquad g(m) = \sum_{p^a \parallel m} \log\!\left(1 + \frac{a}{v_p((m-1)!) + 1}\right),$$
we compute **exact** band statistics for $f(n) = \ln n$ across all **22 complete exponential bands $k = 1\dots$<!-- const:max_k -->22<!-- /const -->** up to **$N = \lceil e^{23}\rceil - 1 =$ <!-- const:N_max -->9,744,803,446<!-- /const -->** (**7.39×** past `backlands420/erdos-420-tau-factorial-1e9` at $k = 20$, $N = 1{,}318{,}815{,}734$), **simultaneously** with exact dyadic minima across all 33 dyadic blocks $[2^d, 2^{d+1})$ ($d = 1\dots 33$) for **$C = 1$ ($\ln n$), $C = 2$ ($(\ln n)^2$), and $C = 3$ ($(\ln n)^3$)** (**195×** past `davidbp87-droid/erdos-420-dyadic-minima` at $5 \cdot 10^7$).

Two completely independent C++20 engines (Engine A: zero-division product sieve with carried $v_p$, 292.42s; Engine B: stateless per-segment Legendre division sieve on 4 reverse chunks, 383.31s; `< 50 MB` RAM) agree **bit-for-bit** on every band count, every extremum, all 33 dyadic argmins for $C = 1, 2, 3$, all <!-- const:exact_rational_checks -->19,463<!-- /const --> exact big-integer rational boundary checks, and the full `1/1000`-resolution density histogram on $[1, 1000)$ (`hit_bins =` <!-- const:hit_bins -->143,445<!-- /const -->, `hist_hash =` `<!-- const:hist_hash -->cd3715e7443be070<!-- /const -->`).

### Key Highlights
- **Exact baseline match:** At $k = 20$ ($N = 1{,}318{,}815{,}734$), matches `backlands420` identically (`cnt = 833,650,539`, `ge2 = 664,747,411`, `lt32 = 78,914,992`, `min = 1.000468079889@1,112,512,868`, `max = 261.254683229678@677,637,126`, first empty `1/1000` bin `61.746`). At $d = 25$ ($[2^{25}, 2^{26})$), matches `davidbp87-droid` identically (`C=1: 1.001719338@44,444,359`, `C=2: 60,999.776993@40,293,606`, `C=3: logF = 361.457812413225@35,806,560`).
- **Two complete new exponential bands ($k = 21, 22$):**
  - **Band 21** ($[1{,}318{,}815{,}735,\, 3{,}584{,}912{,}846]$): `cnt =` <!-- const:band21_cnt -->2,266,097,112<!-- /const -->, `#(F >= 2) =` <!-- const:band21_ge2 -->1,801,882,496<!-- /const --> (`79.5148%`), `#(F < 3/2) =` <!-- const:band21_lt32 -->219,213,191<!-- /const --> (`9.6736%`), `min = 1.000371728195` at $n =$ <!-- const:band21_min_n -->1,939,031,390<!-- /const -->, `max = 408.721946065460` at $n = 2{,}337{,}260{,}368$.
  - **Band 22** ($[3{,}584{,}912{,}847,\, 9{,}744{,}803{,}446]$): `cnt =` <!-- const:band22_cnt -->6,159,890,600<!-- /const -->, `#(F >= 2) =` <!-- const:band22_ge2 -->4,885,015,468<!-- /const --> (`79.3036%`), `#(F < 3/2) =` <!-- const:band22_lt32 -->608,238,328<!-- /const --> (`9.8742%`), **`min =` <!-- const:band22_min_F -->1.000140388948<!-- /const -->** at $n =$ <!-- const:band22_min_n -->9,258,524,829<!-- /const -->, **`max =` <!-- const:band22_max_F -->426.743674233858<!-- /const -->** at $n =$ <!-- const:band22_max_n -->4,994,953,420<!-- /const -->.
- **Dense coverage of $[1, \infty)$:** Every single `1/1000`-wide bin in $[1, 91.032)$ is hit by at least one $F(\ln n, n)$ with $n \le 9{,}744{,}803{,}446$; the first empty `1/1000` bin jumps from `61.746` to **<!-- const:first_empty_bin -->91.032<!-- /const -->** (+29.286).
- **8 new dyadic blocks ($d = 26\dots 33$) for $C = 1, 2, 3$:**

| Block $d$ | $C=1$ min $F$ | $C=1$ argmin $n$ | $C=2$ min $F$ | $C=2$ argmin $n$ | $C=3$ min $\log F$ | $C=3$ argmin $n$ |
|---:|---:|---:|---:|---:|---:|---:|
| 25 *(prior)* | 1.001719338 | 44,444,359 | 60,999.776993 | 40,293,606 | 361.457812413225 | 35,806,560 |
| 26 | 1.001228831 | 119,976,564 | 153,751.028743 | 96,733,046 | 390.836153066385 | 67,596,923 |
| 27 | 1.000914937 | 238,476,197 | 436,436.608592 | 248,071,753 | 418.915154647093 | 155,744,338 |
| 28 | 1.000660542 | 445,770,597 | 385,666.319335 | 298,625,978 | 451.936413235391 | 279,465,169 |
| 29 | 1.000493893 | 623,128,670 | 126,252.834965 | 562,883,282 | 486.009901915589 | 613,281,274 |
| 30 | 1.000371728 | 1,939,031,390 | 773,364.940915 | 1,590,262,318 | 514.819859854771 | 1,078,487,743 |
| 31 | 1.000391013 | 3,503,639,236 | 418,503.298355 | 3,097,767,291 | 547.347630366848 | 2,345,021,844 |
| 32 | 1.000239506 | 6,682,001,604 | 729,715.652023 | 4,886,593,820 | 587.672754196283 | 4,817,601,464 |
| 33 *(to $N$)* | **1.000140389** | **9,258,524,829** | **1,676,935.823689** | **9,495,359,035** | **615.825008437996** | **8,757,190,019** |

Notice that while $C = 1$ minima plunge steadily toward $1$ (`1.000140389` at $9.26 \cdot 10^9$) and $C = 3$ minima diverge linearly in $\log F$ (`361.46 -> 615.83`), $C = 2$ minima exhibit pronounced non-monotonic drops (`436k -> 385k -> 126k -> 773k -> 418k -> 730k -> 1.68M`) driven by clusters of near-prime/semiprime runs while trending clearly upward toward $\infty$.

## Exact Zero-Floating-Point Resolution of Borderline Values (Band 22 & All Bands)

Because
$$F(\ln n, n) = \frac{\tau((n+k)!)}{\tau(n!)} = \prod_{p \mid \prod_{j=1}^k (n+j)} \frac{v_p((n+k)!) + 1}{v_p(n!) + 1} = \frac{P}{Q} \in \mathbb{Q},$$
every threshold test $F(\ln n, n) \lessgtr \frac{a}{b}$ reduces to an **exact arbitrary-precision integer comparison** $bP \lessgtr aQ$ with zero floating-point arithmetic.

An exhaustive scan of all 22 bands ($3 \le n \le 9{,}744{,}803{,}446$) for every value within $10^{-8}$ of $\ln(3/2)$ or $\ln(2)$ confirms:
- **Unique integer across all 22 bands within $10^{-10}$ of $3/2$:** **$n = 6{,}821{,}193{,}151$** in **band 22** ($k = 22$, 49 distinct primes dividing $\prod_{j=1}^{22}(n+j)$). Exact integer arithmetic yields the 184-digit reduced rational $F(\ln n, n) = P/Q$ with
  $$2P - 3Q = -8375782196825155822875052068318290001753791941414931059849315769628820669720516147372508354318589811829241102946333477512297235910270743338806558589582134054403250766971771 < 0,$$
  so $F(\ln n, n) - \tfrac{3}{2} \approx -3.000221 \times 10^{-12} < 0$. Thus $n = 6{,}821{,}193{,}151$ is **strictly below $3/2$**, and the band-22 count `#(F < 3/2) = 608,238,328` (already decided by exact big-integer multiplication in both C++20 engines) is **100% exact and unchanged**.
- **All 14 values across bands $k = 1\dots 22$ with $|\ln F - \ln t| < 10^{-9}$ ($t \in \{3/2, 2\}$)** (3 exact equalities $F = 2$ in band $k = 1$ at $n = 3, 4, 6$, plus 11 strict inequalities across bands $16, 20, 21, 22$; next closest to $3/2$ is $n = 8{,}555{,}439{,}238$ in band 22 with $F - 3/2 \approx +3.625 \times 10^{-10} > 0$) are archived in `data/census.json` (`borderline_exact_checks`) and independently re-certified with zero floating-point operations by `verify.py` (including a planted-fault negative control flipping the band-22 decision at $n = 6{,}821{,}193{,}151$).

## Verification
```sh
python3 verify.py
python3 verify.py --self-test
```
Both commands use Python 3 standard library only and finish in `< 2 s`.
