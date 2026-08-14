# Prior SVP algorithms — what this paper improves on

Brief context, not a full literature review — enough to place the mid-point Hessian result.

## The two families of worst-case exact SVP algorithms

**Enumeration.** Build a reduced basis (LLL, or the stronger but exponential-time HKZ/BKZ),
enumerate lattice points inside a search ball via a search tree over basis coordinates, pruning
branches whose partial norm already exceeds the current best. Runs in **2^O(n²) or 2^O(n log n)**
time in the worst case depending on the pruning strategy — superexponential unless the ball is
generously pruned, and correctness of aggressive pruning has its own analysis. Enumeration is what
production tools (fpylll, the `enum` module in fplll) actually run for small-to-moderate n, because
its space is polynomial — the trade-off is that it's superexponential in time.

**Sieving.** Maintain a large population of lattice vectors (initially long, random combinations
of the basis), repeatedly combine pairs of similar-length vectors to produce shorter ones (a
"reduce" step), until the population converges toward the shortest vector. The key result this
paper's predecessor line builds on:

- **[Aggarwal-Dadush-Regev-Stephens-Davidowitz, STOC 2015] ("ADRS").** First worst-case
  **2^(n+o(n))-time, 2^(n/2+o(n))-space** algorithm for exact SVP, via discrete Gaussian sampling —
  sample many points from a discrete Gaussian over the lattice (itself a nontrivial algorithmic
  problem when the Gaussian is narrow), then combine/sieve them down toward the shortest vector.
  This was the standing best worst-case bound for a decade and is the paper's direct point of
  comparison ("improving the previous best algorithm running in 2^(n+o(n)) time and space of
  space of Aggarwal, Dadush, Regev, and Stephens-Davidowitz [STOC'15]").
- **[Aggarwal-Stephens-Davidowitz, later work]** gave time-space trade-offs and quantum speedups
  on top of ADRS, including 2^1.669n time / 2^(n/2)-space and quantum variants (2^0.950n without
  QRAM, 2^0.835n with QRAM) — the paper's Remark 1.2 places itself against these too.
- **Concurrent work** (cited in the paper's Remark 1.2, arXiv refs [16, 23]) obtains a close but
  different-derivation ≈2^0.7134n classical / 2^0.5n-space bound around the same time — evidence
  this specific complexity regime was an active frontier in mid-2026, not a solved problem this
  paper alone stumbled onto.

## Why the mid-point Hessian result is a genuine improvement, not just a rehash

Both ADRS and this paper use discrete Gaussian sampling as the core primitive, but the *use* of
the samples is fundamentally different:

- **ADRS-style sieving** uses samples as literal candidate lattice vectors, iteratively combined —
  the shortest vector must eventually appear in the sample population itself (or be produced by
  combining vectors that did).
- **This paper** uses samples only to **estimate a second-moment statistic (a Hessian)** whose
  *eigenvector* — not any sampled point itself — points toward the answer. The actual shortest
  vector is then recovered via a separate, cheap decode step (BDD), not by ever directly sampling
  it. This is a meaningfully different algorithmic paradigm: spectral estimation instead of direct
  search-and-combine. It's also why the "mid-point Hessian, echoes GMRES-IR" structural comparison
  in this lab's `01_paper_summary.md` is apt — a cheap statistical/randomized stage narrows the
  problem to something a small expensive exact stage can finish.

## Approximate SVP vs. exact SVP

Worth noting for scope: much of practical lattice cryptanalysis (and all of LLL/BKZ as normally
run) targets **approximate** SVP (find *a* short vector within some approximation factor of
optimal), which is polynomial-time for constant approximation factors via LLL and subexponential
for better factors via BKZ. This paper (and ADRS before it) targets **exact** SVP, a strictly
harder worst-case problem — the paper notes its algorithm's improvement carries over to the
approximate/gap versions "in the same time and space complexity" as a direct corollary, and that it
also improves the best known polynomial-space approximate-SVP time bound with a constant-factor
gain, but exact SVP is the primary object of study.
