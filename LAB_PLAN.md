# LAB_PLAN — SVP via Mid-point Hessian

> Reproducing arXiv:2608.02478v2 (Hhan, "Solving the Shortest Vector Problem in 2^0.6039n Time via
> Mid-point Hessian") module by module, in Python first, learning each mechanism via working code
> before any Rust port. Full plan/rationale: `/var/home/fraser/.claude/plans/curried-percolating-breeze.md`.
> Expected to run over several sessions/weeks, checkpointed like `gp_engine/vector_ann_lab`.

## Hypothesis

The paper's central claim — that the Hessian of the periodic Gaussian function, evaluated at the
midpoint of a shortest vector, has a top eigenvector that converges to the shortest vector's
direction as sample count grows — is empirically demonstrable on small toy lattices with a
practical (rejection-sampling) discrete Gaussian sampler, without needing the paper's asymptotically
efficient DGS or preprocessed BDD oracle. Each subsequent module (§4 batching, §5 coset narrowing,
§6 importance sampling) is a genuine, separately-testable speedup on top of that core mechanism,
verifiable by measuring wall-clock/success-rate against the same brute-force oracle.

## Files

- `research/` — paper summary, prior-algorithm context, non-crypto SVP survey, synthesis (done,
  see below).
- `prototype/common/` — shared lattice generator, brute-force shortest-vector oracle, discrete
  Gaussian sampler, used by every module.
- `prototype/module{1..5}_*/` — one Python module per paper section, each with its own
  `RESULTS.md` (measured correctness/perf) and `REUSE_NOTES.md` (what's generic, where else it
  could apply). Module 5 (`module5_dgs_sampler/`) is a lab-motivated addition beyond the original
  paper-section-per-module plan — an efficient coset sampler built in response to `pipeline_full.py`'s
  findings, not itself a numbered paper section.
- The quantum stretch (§6.8) remains notes-only, no quantum hardware/simulator budget — never
  became its own directory.
- `prototype/pipeline_full.py` — assembles modules 1-4, benchmarks vs. Module-1-only baseline.
- `engine/` — Rust port (started only after `pipeline_full.py` is validated).
- `demo/` — `build_notebook.py` + generated `svp_hessian_demo.ipynb`.

## Risks / honesty checks carried forward

- **This is a randomized algorithm.** Every module's `RESULTS.md` must report success rate over
  repeated trials, not a single cherry-picked success — occasional single-trial misses are expected
  and normal (the paper itself only claims "probability at least 2/3").
- **Our substitutes are not the paper's exact primitives.** Rejection sampling instead of an
  efficient DGS, Babai's nearest-plane instead of a preprocessed BDD oracle — call this out in
  every module's write-up rather than implying we've reproduced the paper's exact asymptotics.
- **Correctness ground truth is brute-force enumeration**, valid only at small n (roughly ≤16-20).
  Speedup claims at that scale are illustrative of the *mechanism*, not a demonstration of the
  paper's actual exponential advantage (which only manifests at large n, infeasible to brute-force
  check).
- **No premature Rust.** Per Fraser's explicit instruction, do not start `engine/` until
  `pipeline_full.py` (all of modules 1-4 assembled) is working and validated in Python.

## Phase log

### Phase 0 — Research (done, 2026-08-13)
Wrote `research/01_paper_summary.md` (mechanism, both Hessian representations, complexity table),
`research/02_prior_svp_algorithms.md` (enumeration vs. sieving, ADRS'15 baseline, why the
spectral-estimation paradigm here is a genuine departure), `research/03_nonlattice_svp_uses.md`
(MIMO sphere decoding, GNSS LAMBDA ambiguity resolution, PSLQ integer relation detection,
crystallographic cell reduction, LLM weight lattice quantization — citations recalled from
training knowledge, flagged as not independently re-verified this session), and
`research/RESEARCH.md` (synthesis: why build this without an immediate application, what's
individually reusable, where it could plug in later).

### Phase 1 — Module 1: core Hessian mechanism (§3, Thm 3.7) — DONE (2026-08-13)
Built `prototype/common/` (`lattice.py`: random integer lattice generator, Gram-Schmidt, hand-
rolled LLL reduction, brute-force shortest-vector oracle, Babai nearest-plane decoder;
`gaussian.py`: 1D discrete-Gaussian rejection sampler + GPV/Klein lattice sampler),
`module1_core_hessian/hessian_direction.py` (validates eigenvector-alignment, Lemma 3.6) and
`full_pipeline.py` (closes the loop with Babai decoding, Theorem 3.7's full mechanism given a
known parity class). **Real bug caught and fixed**: the dual-sampling Gaussian width was guessed
ad hoc twice (both wrong — near-chance-level cosine similarity, no crash to flag it) before reading
§3.1-3.3 in full and finding the exact formula (`ξ_t`, Eq. 4). After the fix: **144/144 trials
(n=4,6,8) achieved mean cosine similarity ≥0.999** between the estimated and true shortest-vector
direction, and **48/48 full-pipeline trials (n=4,6,8,10) exactly recovered the true shortest
vector**, even at the smallest tested sample counts. Full write-up:
`prototype/module1_core_hessian/RESULTS.md`; generic-reuse notes:
`prototype/module1_core_hessian/REUSE_NOTES.md`. Module 1 is solid — proceeding to Module 2.

### Phase 2 — Module 2: batch Hessian estimation (§4, Walsh-Hadamard) — DONE (2026-08-13)
Built `module2_batch_hessian/walsh_hadamard.py` (matrix-valued FWHT, Lemma 4.1) and
`batch_estimation.py`, which removes Module 1's "we already know the parity class" assumption
entirely — draws one shared sample batch and evaluates the Hessian estimator for **all 2^n
parity classes at once**. **Correctness**: batched-FWHT output matches a naive per-class direct
summation to ~1e-15 (exact reindexing identity, not a statistical claim) across n=4,6,8.
**Speed**: batching beats the naive per-class loop by 4.4x (n=6) up to **101.7x (n=10,
N_t=40,000)**, growing with both n and sample count exactly as the paper's O(2^n·N_t) →
O(N_t+n·2^n) complexity argument predicts. **Full unassisted solve**: 18/18 trials (n=4,6,8)
exactly recovered the true shortest vector with *no* oracle information about which parity class
to check — searching all 2^n classes itself. This is the lab's first genuinely complete SVP
solver (Module 1 needed to be told the answer's class in advance; this module finds it). Full
write-up: `module2_batch_hessian/RESULTS.md`; reuse notes: `REUSE_NOTES.md`. Proceeding to
Module 3.

### Phase 3 — Module 3: random sublattice coset Hessians (§5) — DONE (2026-08-13)
Built `common/f2linalg.py` (GF(2) Gauss-Jordan inversion + random invertible matrix sampler) and
`module3_coset_hessian/coset_hessian.py`, which shrinks Module 2's full 2^n search down to
2^ell=2^{(1-chi)n} by sampling from one random coset of an index-2^h sublattice of L* instead of
the whole dual lattice (fixing j=0, since Lemma 5.3's near-uniformity guarantee holds for every j
simultaneously once P is random — a legitimate simplification). Worked through and implemented
the paper's Eq. 21 identity: a coset-restricted sample average still "sees" the true shortest
vector's contribution with an unknown +-1 sign regardless of which coset was picked, so the
algorithm never has to guess the right coset — it only checks both extreme eigenvalues at every
theta (Lemma 5.7). **19/19 trials (n=6,8,10; chi=0.3,0.5) exactly recovered the true shortest
vector**, with the candidate-count reduction matching theory exactly (2^h), and the coset-sampling
rejection overhead also matching theory (~2^h raw draws per accepted sample) — both sides of the
trade-off measured, not just the win. Full write-up: `module3_coset_hessian/RESULTS.md`; reuse
notes: `REUSE_NOTES.md`. Proceeding to Module 4.

### Phase 4 — Module 4: importance sampling + sparsification (§6.1-6.7) — DONE (2026-08-15)
Built `module4_importance_sampling/importance_sampling.py` (samples from a wider, cheaper Gaussian
and reweights by the importance ratio w(X)=rho_xir(X)/rho_xiR(X), reusing Module 3's coset sampler
and Module 2's FWHT batching unchanged) and `sparsification.py` (Bernoulli-selects a sparse subset
of importance-weighted samples, reweighted by 1/pi(X) to stay unbiased). **Honest finding**: the
paper's stated efficiency motivation for wide sampling (their DGS algorithm degrades below a width
threshold) doesn't transfer to our own GPV/Klein sampler, which has no such threshold — no
meaningful wall-clock win observed from wide-vs-narrow sampling in our own solves, stated plainly
rather than implied. What DOES hold: **importance-sampling accuracy is comparable to Module 3's
direct narrow sampling** (cosine similarity 0.95-0.99 vs 0.96-0.98), **14/14 full solves succeed**
with importance sampling alone, **sparsification is empirically unbiased** (relative Frobenius
diff ≤1.5% even at aggressive 10%-target sparsification, 150 repeats), and **14/14 full solves
still succeed using only the sparsified samples**, with a real measured ~2x reduction in samples
processed at target_keep=0.25. A real bug was caught and fixed along the way: a hand-derived
"correct theta*" computation hit a basis-convention mismatch and gave near-chance similarities;
replaced with a search-all-theta-take-the-max check, which sidesteps the whole convention question
and fixed it immediately. Full write-up: `module4_importance_sampling/RESULTS.md`; reuse notes:
`REUSE_NOTES.md`. **This completes Modules 1-4 (the paper's full non-quantum mechanism, §3-§6.7).**
Module 5 (quantum minimum-finding, §6.8) remains notes-only per the original scope (no quantum
hardware/simulator budget).

### Phase 5 — pipeline_full.py: assembly + benchmark — DONE (2026-08-16)
Built `pipeline_full.py`, benchmarking Modules 2 (full search), 3 (+coset), and 4
(+importance+sparsify) head-to-head on the same lattice distribution (Module 1 included only as a
labeled reference floor — it's told the parity class, not a fair competitor), plus an empirical
chi sweep mirroring the paper's Theorem 6.11 exponent balancing. **Honest negative finding, stated
plainly rather than smoothed over**: at this lab's toy scale (n=6,8) and with this lab's practical
GPV/Klein sampler (not the paper's asymptotically-efficient DGS), **Modules 3 and 4 are SLOWER
than Module 2's plain full search, not faster** (n=8: full search 4.19s vs. coset 7.24s vs.
+importance/sparsify 7.65s), and the chi sweep shows time growing monotonically with chi (2.96s at
chi=0 to 28.74s at chi=0.5) instead of the paper's predicted balance point. Root-caused (not just
observed) to two already-documented simplifications compounding: the coset sampler's real ~2^h
rejection overhead (Module 3's own finding) dominates at small n before the 2^{(1-chi)n}
search-space reduction pays for itself, and the GPV/Klein sampler's lack of a narrow-width
efficiency cliff (Module 4's own finding) means importance sampling adds bookkeeping cost without
buying anything back. All 52 full-solve trials in this phase still succeeded — this is a wall-clock
finding, not a correctness regression. Full write-up: `prototype/RESULTS_PIPELINE_FULL.md`.
**Superseded in part by Phase 6 below** — the "efficiency crossover" gap this phase attributed to
the missing efficient DGS sampler turned out to be addressable directly, and Phase 6 confirms the
diagnosis by fixing it. Per the original plan, the Rust port was scoped to begin only once the
Python pipeline was validated; see Phase 6 for the current state of that decision.

### Phase 6 — Module 5: efficient coset sampler (lab-motivated, not a numbered paper section) — DONE (2026-08-17)
Fraser: "build a real DGS sampler as another module... no rush to port to Rust until we are fully
ready." Built `module5_dgs_sampler/`, targeting the SPECIFIC bottleneck `pipeline_full.py`
diagnosed (coset-sampling rejection overhead), not the paper's Theorem 2.7 (narrow-width
efficiency, which Module 4 already found our sampler didn't need): constructs an explicit integer
basis for the target sublattice `Lambda_0` directly (new `f2_kernel_basis` in `common/f2linalg.py`
+ `sublattice_sampler.py`), so every sample generated is automatically in-coset — zero rejection,
by construction, verified via determinant (=2^h) and direct per-sample membership re-checks
(200/200 in-coset, 10 configurations, n=5..10).

**A real bug was caught building this**: the sublattice construction failed its own correctness
check immediately, tracing to `B.T @ X` vs `X @ B.T` — Module 3's parity-label formula was wrong
for this lab's row-vector basis convention (confirmed empirically: residuals from nearest integer
~0.5 vs. the correct formula's ~1e-15). Module 2 had it right all along; Module 3 didn't. Fixed
with a single canonical `common/lattice.parity_label`, now imported everywhere. Investigated
whether this invalidated Module 3/4's reported results: it doesn't (a real argument, not luck — a
random `P` composed with any fixed relabeling is still uniformly random for search-based methods),
but Module 5's non-search-based exact construction had no such robustness, which is exactly why it
caught the bug and Modules 3/4's own search-based tests never did. Erratum notes added to
`module3_coset_hessian/RESULTS.md`.

**A second, independent finding surfaced during the same investigation**: search-based "did any of
many candidates succeed" is a weak verification signal at toy n — 512+ purely random directions
(no Hessian) also recovered the shortest vector 8/8 times at n=8. The confound-free control
(single-shot, no search): random direction 6/30=20% vs. Module 1's Hessian-derived eigenvector
48/48=100% — confirms the mechanism carries real signal, cleanly separated from search-breadth
luck. `benchmark.py`'s `null_model_random_search` is now a permanent tool for this check.

**The efficient sampler's payoff, measured**: 4-13x fewer raw samples needed (matches the `~2^h`
overhead Module 3 predicted, now eliminated), and — the headline result — **re-running
`pipeline_full.py`'s own chi sweep with the fixed sampler REVERSES its trend**: time now
*decreases* with chi (1.76s→1.35s, chi=0.125→0.5) instead of increasing (2.96s→28.74s as
originally found), matching the paper's predicted direction, all 20/20 solves still succeeding.
This confirms Phase 5's root-cause diagnosis directly, with a working fix, not just a plausible
explanation. Full write-up: `module5_dgs_sampler/RESULTS.md`; reuse notes: `REUSE_NOTES.md`;
update note added to `prototype/RESULTS_PIPELINE_FULL.md`.

**Where this leaves the Rust-port decision**: the Python prototype is now on solid footing on both
axes Phase 5 left open — correctness (Modules 1-4, verified) and the *reason* for the earlier
efficiency gap (identified and fixed by Module 5, with the paper's predicted trend now visible).
Remaining honest gaps before a Rust port would be reproducing anything close to the paper's actual
asymptotic constants: Theorem 2.7's efficient DGS (still not attempted — Module 4 found no
evidence our sampler needs it, but that finding was at toy n only), and the paper's exact optimized
parameters (r, R, χ) from §6.1's Kabatiansky-Levenshtein bound machinery (Module 4 used
illustrative values instead). Per Fraser's direction, no rush to Rust — next steps (extend the
sampler further, attempt Theorem 2.7, or move to Rust) are open for a future session.

### Phase 7 — Module 6: attempting Theorem 2.7's efficient DGS — DONE, partial (2026-08-18)
Fraser: "Attempt Theorem 2.7's efficient DGS sampler next." We don't have the cited source paper
([2], the Aggarwal-Stephens-Davidowitz line of work) locally, so `research/04_efficient_dgs_theorem27.md`
reconstructs the mechanism's mathematically interesting core from general knowledge, flagged
explicitly as not a citation-backed reproduction. Core identity: two independent same-coset
discrete Gaussian samples, averaged, are exactly distributed at width narrowed by sqrt(2) —
**verified exactly via closed-form 1D brute-force enumeration** before writing any sampling code.

**Two real, distinct bugs found and resolved while implementing this** (both documented in
`module6_dgs_combination/RESULTS.md` and its `combination_sampler.py` docstrings, not smoothed
over): (1) the first implementation bucketed a sample pool by coset and paired everyone within
each bucket (zero waste) — confirmed WRONG (~2x too much mass on non-zero cosets on a Z^2 test),
because this weights each coset LINEARLY in its bucket size where the true identity needs
QUADRATIC weighting (both samples must independently land there). Fixed via random-pair-the-whole-
pool-then-reject-mismatches, which matches closed-form theory almost exactly. (2) A second,
Module-5-inspired attempt to make this efficient (directly generate a coset-matched partner via a
centered Klein sample on 2*Lambda, avoiding rejection) was ALSO found wrong, by a different
mechanism (implicitly reweights by each coset's inverse mass) — kept in the code as a documented
negative result, not deleted.

**What was ultimately confirmed working**: the correct (rejection-based) sampler, verified on
real lab lattices (not just Z^2) via this lab's own central diagnostic — Hessian-eigenvector
cosine similarity to the true shortest vector — nearly indistinguishable from direct GPV sampling
(0.9995 vs 0.9995 at n=4 single-trial; 0.996/0.985 vs 0.999/0.992 across n=4,5 multi-trial).
**What was initially thought NOT achieved**: a practical multi-round sampler at n=6-10, since the
measured rejection acceptance (~2^-n per round) makes more than 1-2 rounds impractical. This phase
originally concluded that fixing it "would need a cleverer construction than either of the two
attempted here."

### Phase 7b — review pass: that conclusion was wrong, and is now fixed (2026-08-14)
Fraser asked for a review of Module 6. Reviewing it surfaced that **the two bugs were the same
bug** — both weight cosets linearly (p_c) where the identity needs quadratically (p_c^2) — and a
bias that can be named that precisely is not a barrier but a **density ratio you divide out**.
Importance-weighting each sample by its coset mass p_c makes the zero-rejection version exactly
correct while discarding nothing. The apparent obstacle (p_c is a theta-function sum with no closed
form on a general lattice) dissolved too: **Klein's algorithm already computes it internally** as
the product of its per-coordinate 1D normalizers, and simply wasn't returning it —
`common/gaussian.klein_sample` gained `return_log_normalizer=True`.

Built `module6_dgs_combination/weighted_combination.py` + **`test_weighted.py` (committed,
5 tests, exits non-zero on failure)** — the latter also closing a review finding that the module's
most valuable verification only ever existed as throwaway shell one-liners. Results: Klein
normalizer vs closed-form coset mass **2.2e-16**; one weighted round vs closed-form theory
**3.4e-4**; unweighted regression guard correctly flags the old bias (**0.071** off); two chained
rounds **7.1e-4**; real n=6 lattice Hessian alignment **0.9996-1.0000** vs direct GPV 0.9991-0.9999.
**Efficiency (3 trials/n, ranges since spread is real): rejection acceptance 0.224-0.453 (n=4),
0.032-0.056 (n=6), 0.006-0.012 (n=8) vs weighted ESS/N 0.658-0.788, 0.482-0.744, 0.330-0.728 —
a 1.6x → 8.6-23.6x → 26.8-119.4x improvement, growing with n because it removes an exponential
factor, not a constant.**

Still NOT claimed: this is not a reproduction of Theorem 2.7's 2^{n/2+o(n)} complexity — one
exponential factor (coset-matching rejection) was removed, but the wide-width base pool still comes
from GPV/Klein and the construction inherits Klein's approximation (exact on Z^2's orthogonal
basis, hence the 2.2e-16 agreement; only approximate on a general LLL basis, unquantified at larger
n). Module 4's conclusion stands: GPV/Klein remains this lab's practical choice for the SVP
pipeline. What changed is that the combination technique is now genuinely usable rather than a
documented curiosity. Also fixed in this pass: `research/04_efficient_dgs_theorem27.md`
misattributed reference [2] — checked the bibliography directly, it is **Aggarwal, Dadush, Regev,
Stephens-Davidowitz, STOC 2015** (the same ADRS'15 paper `02_prior_svp_algorithms.md` already names
as the baseline), not a separate later work.

Full write-up: `module6_dgs_combination/RESULTS.md` § Resolution; reuse notes (now carrying the
sharper "diagnose a bias precisely enough and it becomes a correction term" lesson):
`REUSE_NOTES.md`.

### Phase 7c — closing the review's two open items, and an unplanned finding (2026-08-14)
Both items the review left open are now closed, and chasing the smaller one turned up the more
important result of the two.

**(a) The n=5 covariance spread — explanation verified, then superseded.**
`verify_covariance_noise.py` runs the control the original write-up skipped: two INDEPENDENT
direct-GPV batches at the same pool size, measuring the pure Monte Carlo noise floor. At n=5, N=68
that floor is 0.639, so the original 0.498 was indeed inside noise — the assertion was correct.
**But** sweeping pool size revealed the n=5 weighted error *plateaus* (0.417 → 0.314 → 0.278 →
0.256) instead of decaying like n=4 and n=6 do, i.e. a systematic disagreement with the direct-GPV
reference — which cannot arbitrate, being direct GPV itself.

**(b) Ground truth by enumeration — direct Klein was the biased one.** `verify_against_exact.py`
computes the EXACT covariance by enumerating a coefficient box (tail mass ≤ 6.6e-3), giving a
neutral referee. Result across 9 lattices: on 6 they are comparable (~0.03-0.05), but on 3 the
combination sampler is decisively closer — **n=5/seed 205: direct 0.3247 ± 0.0290 vs combination
0.0487 ± 0.0079, a 6.7x accuracy advantage** (5 repeats; also 3.1x and 1.9x on two others). So the
plateau was direct Klein being systematically wrong at narrow width, not combination-sampler bias
— exactly the effect the technique exists to deliver (sample wide where Klein is accurate, narrow
via an exact identity). **This refines Module 4's conclusion**, which found no evidence our sampler
needs a narrow-width fix and which this lab has repeated since: the correct statement is that
direct Klein at narrow width is *usually* fine but *sometimes* substantially biased,
lattice-dependently, while the combination sampler is consistently accurate — its value is
**robustness**, not uniform improvement. Module 4's wall-clock claim stands; its generalization to
accuracy does not, and an erratum has been added to that module's `RESULTS.md`. Mechanism NOT
explained: Gram-Schmidt skew was the obvious suspect and does not correlate (seed 205 has the
lowest skew and the worst error) — left open rather than guessed at.

**(c) End-to-end SVP solve** (`solve_end_to_end.py`) — the last module in this lab to get one.
Full unassisted solve (all 2^n classes via FWHT, no oracle hint) sourcing samples from the
weighted-combination sampler, head-to-head against direct sampling on the same lattices:
**32/32 solves succeed for both**, combination ~3.5x slower in wall-clock (3x the Klein calls).
Reported plainly: **the solve task saturates at these toy dimensions and therefore cannot
discriminate between the samplers** — the accuracy advantage in (b) is real but is only visible in
the covariance-vs-exact measurement. This is the weak-signal trap Module 5's null-model control
identified, this time anticipated rather than stumbled into.

### Phase 7d — root-causing the narrow-width Klein failure (2026-08-14)
Fraser: "investigate why narrow-width Klein fails on some lattices; maybe review the Gram-Schmidt
skew discrepancy as well?" Both answered, and the answer came with a fix. Full write-up:
`module6_dgs_combination/FINDING_klein_bias.md`; script `investigate_klein_failure.py` (18
lattices, n=4,5,6, against exactly-enumerated ground truth).

**Why skew failed**: it is SCALE-INVARIANT, and Klein's difficulty is not. Klein draws coordinate i
at 1D width s_i = sigma/||b*_i||; what matters is whether those widths are large in ABSOLUTE terms,
not whether they resemble each other. A lattice with perfectly uniform GS norms (skew ~ 1) is
starved on every coordinate if all of them are large relative to sigma — which is exactly seed 205,
the worst lattice, carrying the LOWEST skew in its group. The review's "discrepancy" was skew being
the wrong statistic, not an anomaly.

**The real mechanism**: Klein's output law is exactly rho(v-t)/prod_i Z_i (the GS decomposition
makes rho factor exactly), while the target has a CONSTANT normalizer — so Klein is exact iff
prod_i Z_i is path-independent, and it isn't, because Z_i depends on the running center. The
variation is governed by s_i (large s_i -> Z_i ~ s_i regardless of center; small s_i -> Z_i swings
wildly). Predicted and confirmed: **std(log prod_i Z_i) IS Klein's error, Pearson r = +0.955**,
versus skew's -0.338 (weak, wrong sign) and min_i s_i's -0.524 (right sign, crude proxy). This
doubles as a **free diagnostic** — it needs no ground truth.

**The fix falls out of the mechanism**: the density ratio is w(v) = P*/P_K proportional to
prod_i Z_i(v), a quantity Klein already computed and was throwing away. Importance-weighting Klein's
own samples by it makes **direct Klein unbiased**: mean relative covariance error 0.0696 -> 0.0398
and **worst case 0.3217 -> 0.0540** across the 18 lattices; and on the worst lattice it decays as
1/sqrt(N) (0.164/0.079/0.040/0.020 at N=500/2k/8k/32k) where the raw version PLATEAUS at ~0.32 —
i.e. genuinely unbiased, not merely better. Productized as
`common/gaussian.sample_discrete_gaussian_lattice_weighted`, with the raw sampler now pointing at
it.

**Consequences.** Weighted Klein is CHEAPER than Module 6's combination sampler (~1/3 the Klein
calls) and equally accurate (0.0398 vs 0.0421 mean, 0.0540 vs 0.0535 worst), so it becomes the
lab's accuracy-preferred sampler; the combination sampler retains its purpose as the faithful
implementation of the paper's own technique. Modules 1-4 used raw Klein and so carry a slight bias
in principle — flagged honestly in their write-ups, but it did not affect their conclusions (the
top-eigenvector DIRECTION, which is what they measure, is far more robust than the covariance
entries this study probes; Module 1 hit cos_sim 0.999+). **Third instance in this lab of the same
lesson** — diagnose a bias precisely enough to express it as a density ratio and it becomes a
correction term — and the second time the needed quantity was already being computed internally and
discarded. Honest limits: 18 toy-dimension lattices only; the correction addresses Klein's
path-dependence, not the tail-truncation approximation.

### Phase 7e — retesting Modules 1-4 with Klein's bias correction (2026-08-14)
Fraser: "Now retest Modules 1-4 with the weighted sampler." Modules 1-4 all sample with raw Klein,
and their write-ups ASSERTED the bias didn't matter because they measure an eigenvector direction.
This phase measures it. Added opt-in `klein_weighted=` flags to Modules 1-4 (default False, so all
prior results stay exactly reproducible); harness `module6_dgs_combination/retest_modules_1_to_4.py`,
write-up `RETEST_modules_1_to_4.md`.

**Test design deliberately avoided the saturation trap** (`solve_end_to_end.py`'s lesson): lattices
selected by Klein hostility (std(log prod Z_i)), Module 1 scored on ANGULAR error (resolves past
where cosine similarity saturates), sample counts pushed down into the unsaturated regime.

**The surprise, and its resolution.** Scored against the true shortest vector v, the correction
looked WORSE on the Klein-hostile lattice (raw 0.00126 vs weighted 0.00494 at N=1000). A
bias/variance decomposition ruled out variance (raw bias-only 0.00081 vs weighted 0.00397), and an
N-sweep ruled out self-normalized-IS ratio bias (both plateau). Computing the **exact Hessian by
enumeration** explained it: on seed 205 the exact Hessian's own top eigenvector sits **0.004402
away from v** — that is Lemma 3.6's residual, which no sampler can remove — and the weighted
estimator's plateau IS that value, i.e. it converges correctly. Raw Klein's bias happens to push
toward v, landing "better than exact" by luck. **Scored against what the estimator actually
estimates (the exact Hessian), weighted wins 5/6 lattices, by 14-46x precisely on the Klein-hostile
ones.**

**For the SVP task itself: no difference at all.** Modules 2/3/4 full solves at budgets far below
their defaults (N=25/60/150): **216/216 solves succeed, raw and weighted alike** — every
configuration saturates, since Babai plus the scale grid absorbs angular errors of order 1e-3.

**Conclusions.** (1) Modules 1-4's conclusions stand, now measured rather than asserted; no rework
warranted. (2) Direction-robustness quantified: a 0.32 covariance bias moves the recovered
direction ~2e-3 and the SVP outcome not at all. (3) **Corrected an over-broad claim from Phase 7d**
— `FINDING_klein_bias.md` called weighted Klein "the lab's accuracy-preferred sampler"; the right
scope is "use it when the ESTIMATE must be unbiased (moments/covariance), skip it in the solve
path." Erratum added there and in `common/gaussian.py`. (4) Methodological lesson: scoring an
estimator against the thing you ultimately WANT (v) rather than the thing it actually ESTIMATES
(the exact Hessian) can invert the ranking — and did.

### Phase 8 — Rust engine (2026-08-14)
Fraser: "lets proceed to the Rust port." Built `engine/` — a std-only crate (zero
dependencies, deliberate: keeps the PRNG reproducible for cross-language parity, avoids a LAPACK
build dep for 20x20-at-most eigenproblems, and keeps the supply-chain surface at zero for a crate
whose job is numerical trust). Applied the `rust-error-harness` skill throughout.

**Scope, selected by our own measurements rather than by ambition**: ported paper §3 (mid-point
Hessian) + §4 (Walsh-Hadamard batching over all 2^n classes) — the configuration
`RESULTS_PIPELINE_FULL.md` and Module 6 identified as fastest-correct at these dimensions. §5/§6
deliberately NOT ported (measured slower here); they stay in Python for study. Documented as a
decision with evidence, not an omission.

**Performance**: 31-49x faster than the Python prototype on identical lattices with identical
parameters, both verified against brute force (`bench_vs_python.py`): n=6 goes 2.58s -> 0.05s.
That headroom raises the practical ceiling — n=12 solves in 2.35s / 7 MB, n=14 in 14.25s / 28 MB,
where Python was strained past n=8.

**A real cross-language bug, caught by the parity fixtures on first run**: Python's `round()` and
numpy's `rint` use BANKER'S rounding (half-to-even); Rust's `f64::round` rounds half AWAY FROM
ZERO. LLL's size-reduction evaluates `round(mu)` with `mu = +-0.5` constantly (it is the reduction
boundary), so the two languages silently produced different-but-valid reduced bases. Fixed via
`linalg::round_half_even`, applied at all three rounding sites (LLL, Babai, parity labels). This is
exactly what a parity suite exists to find and it found it immediately.

**Error harness**: `Lattice::new` is the single integrity gate (shape, finiteness, rank,
dimension). The dimension gate is the load-bearing one — the batched solver allocates 2^n matrices,
so an unvalidated n from an untrusted file is an uncatchable multi-GB abort, not a reportable
error; it now rejects n=22 before allocating anything. `src/` contains no unwrap/expect/panic!/
`let _ =`; crate is `#![forbid(unsafe_code)]`. Every gate was FIRED for real (singular basis,
garbage tokens, ragged rows, missing file, oversized dimension) and confirmed to exit non-zero with
an actionable message — per the skill's "a harness that has never seen its failure fire is a
hypothesis."

**Tests (25, no external data)**: cross-language parity vs Python-generated fixtures; oracle
equivalence vs exhaustive enumeration on procedurally generated lattices; seed reproducibility; a
truncation + bit-flip corruption sweep that must never panic; degenerate-input contracts (n=1,
never return zero, never return shorter-than-minimum); and a test pinning Phase 7e's finding that
Klein weighting does not change solve outcomes. Docs: `engine/README.md`.

**Not done**: PyO3/maturin bindings for notebook use. Flagged with its own harness implication —
adding `extern` exports introduces an FFI boundary needing a `catch_unwind` panic fence, since
unwinding across `extern` is UB. No extern surface today, so no fence today.

### Phase 9 — PyO3 bindings + demo notebook (2026-08-14)
Fraser: "add the PyO3 bindings with the panic fence; then build out a Jupyter notebook..."

**Bindings** (`engine/src/python.rs`, optional `python` feature so the core crate stays
zero-dependency by default; `pyproject.toml` + maturin). Exports `solve`, `brute_force`,
`hessian_direction` (paper §3 in isolation, for demonstrating the core claim), `reduce_basis`, `t0`,
`MAX_DIM`. Domain errors map to ValueError (bad input) / RuntimeError (numerical).

**The panic fence, with two honest caveats rather than overselling**: every export wraps its whole
body in `catch_unwind` and raises a typed Python exception. (1) PyO3 ALREADY fences —
`#[pyfunction]` converts panics to PanicException — so ours is defence in depth plus a more
actionable message, not load-bearing alone. (2) `panic = "abort"` silently makes BOTH fences
no-ops, which is a real way to lose the protection, so it is rejected at COMPILE time via
`#[cfg(panic = "abort")] compile_error!` rather than left as a comment. The genuinely load-bearing
protections are `#![forbid(unsafe_code)]`, no raw pointer handles crossing the boundary (no
use-after-free contract to get wrong, which catch_unwind could not catch anyway), and
`Lattice::new` validating before any allocation. `_panic_for_testing()` exists so the fence is
FIRED, not merely asserted — verified to raise RuntimeError and leave the interpreter usable.
**14 Python-side tests** (`engine/tests/test_bindings.py`), all passing.

**Notebook** (`demo/svp_hessian_demo.ipynb`, script-generated by `build_notebook.py` per this
codebase's convention; 22 cells, executed, 0 errors, 2 figures). Covers: the paper with citation;
the mathematics briefly (periodic Gaussian, both Hessian representations, the mid-point trick,
Lemma 3.6, xi_t, parity classes); live examples against the Rust engine (first solve vs oracle;
eigenvector alignment vs sample count — 0.9998 at 5k samples; unassisted solve n=2..8, 7/7 correct,
with the 2^n work curve); the Rust-vs-Python table; **a findings section covering all nine
discoveries** (the silent xi_t scale, FWHT exactness, the pipeline negative result and its
resolution, the two-bugs-one-cause coset weighting, "the quantity you need is already computed",
GS skew being the wrong statistic, the exact-Hessian twist that inverted a ranking, the null-model
control showing success rates can be near-worthless evidence, and the banker's-rounding
cross-language bug); the guarded boundary demonstrated live including firing the panic fence; and
an honest-limits section. Also notes the non-crypto SVP/CVP applications and the shared shape with
mixed-precision iterative refinement.

### Phase 10 — Module 7: deriving the paper's optimized §6.1 parameters (2026-08-14)
Fraser: "close the last gap: derive the paper's optimized §6.1 parameters." Done —
`prototype/module7_optimal_parameters/`. This was the only remaining item where the lab used
values the paper had tuned but we had hand-picked.

**Built §6.1's machinery from the ground up**: Kabatiansky-Levenshtein exponent B_KL(phi) ->
beta (log2 beta = B_KL(pi/3)) -> t_0 = beta^2/(4e ln2) -> g(t) -> K_2(x) -> g_2(R) (Eq. 24's sup)
-> iota(r,R) (Eq. 29) -> objective max{1/2, iota+2r, 1-chi} (Eq. 30), plus all nine constraints
from Lemmas 6.4/6.5/6.7/6.9. **Nothing is copied from the PDF except as an assertion target.**

**Results.** beta = 2^0.4014135461 and t_0 = 0.2314702079 both match the paper (note: Module 1 has
used t_0 since day one, but as a number lifted from the paper — it is now derived). The paper's own
parameters verify exactly: s = 0.1537683785 and iota = 0.1593947534 to 10 dp, objective 0.6038669
< 0.603867, all nine constraints satisfied. **Independent optimization recovers the paper's
parameters to ~1e-7 without being told them** (r 0.2222354 vs 0.2222355; R 0.4006130 vs 0.4006130;
chi 0.3961343 vs 0.3961331) — at the optimum three constraints bind simultaneously (chi = g_2(R)
and iota+2r = 1-chi), which is why the values look arbitrary written down. Same code independently
reproduces **Remark 6.10's variant (0.6040346 vs 0.604035)** and the **quantum §6.8 exponent
(0.5410518 vs 0.54106)** — three separate targets from one implementation, much stronger than
matching one.

**A transcription error caught by the computation**: our iota disagreed with a value transcribed by
eye from the PDF (0.1593497534); re-reading page 28 showed the TRANSCRIPTION had two digits
swapped and the computation was right. That is the entire argument for deriving rather than
copying — a copied constant cannot tell you it is wrong.

**Fed back into the pipeline** (`run_with_paper_params.py`): the illustrative parameters
(r=0.24, R=0.40, chi=0.30) were **valid** — satisfying every constraint — but substantially
suboptimal, exponent **0.700 vs 0.604**. Nothing errored; the deficiency was purely asymptotic and
therefore invisible without this machinery. Passing a feasibility check is not evidence of a good
choice. And with the paper's parameters the pipeline solves **48/48 at n=6 but runs ~2x SLOWER**,
because chi rises 0.30 -> 0.396, growing the ~2^h coset-rejection overhead Module 3 measured —
the third time this project has seen an asymptotically-better configuration lose at measurable
scale. Full write-up: `module7_optimal_parameters/RESULTS.md`; reuse notes (derive-don't-transcribe;
eliminate monotone dimensions before optimising; valid != good): `REUSE_NOTES.md`. Notebook updated
(§7.9) and its now-false "illustrative parameters" limitation removed.

**The lab is now complete against the paper as written**: all of §3-§6 implemented and verified,
§6.8 quantum documented with its exponent reproduced, parameters derived, Rust engine ported with
PyO3 bindings, and a demo notebook. Remaining known gaps are the deliberate ones (Babai stands in
for the preprocessed BDD oracle; Klein for the efficient DGS; correctness verified only where
brute force can reach, n <= 14).
