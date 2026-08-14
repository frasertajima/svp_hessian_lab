# Paper summary — Solving the Shortest Vector Problem in 2^0.6039n Time via Mid-point Hessian

**Source:** Minki Hhan (KAIST), arXiv:2608.02478v2 [cs.DS], 4 Aug 2026.
PDF: `/run/media/fraser/ows/Downloads/2608.02478v2.pdf` (removable drive — may be unmounted).

## The problem

Given a full-rank lattice L = L(b_1,...,b_n) ⊂ ℝⁿ (integer combinations of a basis), the
**(search) Shortest Vector Problem (SVP)** asks for a nonzero v ∈ L minimizing ‖v‖. This is the
worst-case computational problem most post-quantum cryptographic hardness assumptions ultimately
reduce to (via LWE, NTRU, etc.). Exact SVP is NP-hard under randomized reductions; the best prior
worst-case algorithm ([Aggarwal-Dadush-Regev-Stephens-Davidowitz, STOC'15], "ADRS") ran in
2^(n+o(n)) time and 2^(n/2+o(n)) space. This paper improves that to **2^0.6039n classically**,
**2^0.5411n quantumly**, both still at 2^0.5n space.

## The core idea: the periodic Gaussian and its Hessian

Define the periodic Gaussian function F_s: ℝⁿ → ℝ,

    F_s(z) := ρ_s(L + z) / ρ_s(L)

where ρ_s(x) = exp(-π‖x‖²/s²) is the (unnormalized) Gaussian weight and ρ_s(A) sums it over a set
A. F_s is L-periodic. It has two useful representations (differentiating twice):

1. **Primal-side sum** (Eq. 1): ∇²F_s(z) in terms of a sum over lattice points y ∈ L, weighted by
   (y-z)(y-z)ᵀ and a Gaussian falloff in ‖y-z‖.
2. **Dual-side expectation** (Eq. 2): ∇²F_s(z) = -4π² · E_{X~D_{L*,1/s}}[XXᵀ e^{2πi⟨X,z⟩}], an
   expectation over the discrete Gaussian on the **dual** lattice L*. This is the form that's
   actually *estimable* — sample X's from D_{L*,1/s} and average XXᵀe^{2πi⟨X,z⟩}.

**The key observation:** let v be a shortest vector, ‖v‖ = λ. Evaluate the Hessian at the
**midpoint** z = v/2. The primal-side sum (Eq. 1) is then dominated by the y=0 and y=v terms (all
other lattice points are much farther from v/2 than ‖v/2‖ = λ/2, so their Gaussian weight is
exponentially smaller). This means

    ∇²F_s(v/2) + aI ≈ (const) · vvᵀ

for an appropriate scalar a — i.e. **the top eigenvector of the Hessian at the half-shortest-vector
points almost exactly along v itself.** Formalized: for the right choice of Gaussian width s, the
top eigenvector v̄ of ∇²F_s(v/2) is inverse-polynomially close to v/‖v‖.

## Turning "closeness" into an exact answer

Given v̄ (a good direction guess) and a guess of λ = ‖v‖ (only polynomially many candidates need
checking), the target point λv̄ is *close* to the true lattice point v — close enough to be a
**Bounded Distance Decoding (BDD)** instance. A preprocessed BDD solver (from prior work, [ADRS'15]
building block) can then decode the exact v in subexponential time per query, after a one-time
2^(n/2+o(n))-time preprocessing step.

So the algorithm's shape is: **(1) cheaply estimate a Hessian via random Gaussian sampling → (2)
extract its eigenvector as a direction guess → (3) refine that (inexpensive) guess into an exact
answer via an expensive decode step.** This is the structural echo Fraser noticed with our own
MPDOK GMRES-IR solver (cheap FP32 bulk solve + expensive FP64 correction) — a coarse, cheap,
randomized/low-precision stage does almost all the work of narrowing the search; a small, expensive,
exact stage finishes the job.

## Why one Hessian isn't enough, and how the paper narrows the search from there

The catch: you don't know v in advance, so you don't know where "the midpoint" is. The paper
indexes candidate midpoints by **parity classes** L/2L ≅ 𝔽₂ⁿ — v's own parity class v+2L has a
representative w, and computing the Hessian at w/2 for the *right* class w gives the same
eigenvector-alignment property. Naively this means checking all 2ⁿ parity classes (Theorem 3.7's
2^1.463n version already beats this naive 2ⁿ bound by batching the Hessian estimation itself, i.e.
reusing the same 2^(n/2)-scale set of discrete Gaussian samples across the eigen-estimation for one
class rather than resampling per class). The rest of the paper (§4-6) is a series of increasingly
clever ways to avoid paying 2ⁿ for the parity-class search:

- **§4 — Walsh-Hadamard batching.** Because parity classes are indexed by 𝔽₂ⁿ and the Hessian
  estimator involves e^{2πi⟨X,z⟩} terms that become ±1 signs on binary parity vectors, a **fast
  Walsh-Hadamard transform** computes the batched Hessian estimator for *all* 2ⁿ classes at once
  from one set of samples, in 2^(n+o(n)) total time (down from the naive per-class loop).
- **§5 — random sublattice coset Hessians.** Instead of searching all of L/2L, choose a random
  invertible linear map and condition on h of the n coordinates, restricting to one of 2^h affine
  cosets of an index-2^h sublattice. Because Hessian sampling is "collectively" still almost
  uniform across cosets, this shrinks the effective search space by 2^h while paying only a smaller
  overhead to estimate the coset-restricted Hessian, and the shortest vector's contribution
  provably survives inside one of the 2^ℓ (ℓ=n-h) remaining coset Hessians. Balancing h vs. the
  residual search gives 2^0.73147n.
- **§6 — importance sampling.** The discrete Gaussian sampler used is only efficient for width ≥
  some threshold; sampling directly at the narrower width needed for the final estimate is
  wasteful. §6 samples from a *wider*, cheaper-to-sample Gaussian on the same coset and reweights
  each sample by an importance weight w(X) = ρ_narrow(X)/ρ_wide(X) to recover unbiased statistics
  for the narrow target width — a standard change-of-measure trick, but combined carefully with the
  coset structure. This, further combined with a **sparsification** step (randomly dropping most
  samples with a per-sample keep-probability proportional to the importance weight, which reduces
  space without changing the time complexity) gives the paper's final classical bound, 2^0.60387n
  time at 2^0.5n space (Theorem 6.14), and — using **quantum minimum finding** (§6.8) to cut the
  number of repetitions needed across cosets from 2^(ℓ-b) to its square root — a 2^0.5411n quantum
  time algorithm (Theorem 6.15).

## Complexity summary

| Result | Time | Space | Notes |
|---|---|---|---|
| Prior best [ADRS'15] | 2^(n+o(n)) | 2^(n/2+o(n)) | baseline this paper beats |
| Thm 3.7 (this paper, §3) | 2^1.463n | 2^0.5n | naive per-class Hessian estimation |
| Thm 4.2 (§4, Walsh-Hadamard) | 2^(n+o(n)) | 2^0.5n | batches all parity classes at once |
| Thm 5.8 (§5, random coset) | 2^0.73147n | 2^0.5n | narrows search via random sublattice cosets |
| Thm 6.11 (§6, importance sampling) | 2^0.60387n | 2^(2r+ι)n (larger) | final classical bound |
| Thm 6.14 (§6.6, + sparsification) | 2^0.60387n | 2^0.5n | space reduced back down, same time |
| Thm 6.15 (§6.8, + quantum min-finding) | 2^0.5411n | 2^0.5n | quantum, needs QRAM of size 2^0.3604n |

## What this project will and won't attempt

We are reproducing the *mechanism* of each stage (§3-§6) as working, correctness-verified code on
toy lattices — not chasing the paper's exact asymptotic constants, which depend on delicate
concentration-inequality arguments and an efficient discrete Gaussian sampler (from prior work,
[ADRS'15]/[Aggarwal-Stephens-Davidowitz]) we are not reimplementing at full rigor. Where our
practical substitutes differ from the paper (e.g. rejection sampling instead of the paper's
efficient DGS, Babai's nearest-plane algorithm instead of a preprocessed BDD oracle), that is
called out explicitly in each module's `RESULTS.md`, not glossed over. §6.8 (quantum) is
documentation-only unless a cheap classical stand-in proves feasible — we have no quantum
hardware or simulator budget for this lab.
