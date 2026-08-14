"""Generate `svp_hessian_demo.ipynb`.

Script-generated rather than hand-edited, matching this codebase's convention
(cf. tiny_pointers' build_notebook.py). Regenerate with:

    python3 build_notebook.py && jupyter nbconvert --execute --to notebook \
        --inplace svp_hessian_demo.ipynb

Requires the Rust engine's Python bindings:
    cd ../engine && maturin develop --release
"""
import os

import nbformat as nbf

NB = nbf.v4.new_notebook()
C = []


def md(text):
    C.append(nbf.v4.new_markdown_cell(text.strip()))


def code(text):
    C.append(nbf.v4.new_code_cell(text.strip()))


# ───────────────────────────────────────────────────────────── title
md(r"""
# Solving the Shortest Vector Problem via the Mid-point Hessian

A walkthrough of **Minki Hhan, _"Solving the Shortest Vector Problem in
$2^{0.6039n}$ Time via Mid-point Hessian"_**, [arXiv:2608.02478v2](https://arxiv.org/abs/2608.02478)
(KAIST, 4 Aug 2026) — reimplemented from scratch, verified against brute force,
and ported to Rust.

This notebook covers three things:

1. **The mathematics**, briefly — why a Hessian knows where the shortest vector is.
2. **Working examples**, run live against our Rust engine.
3. **What we actually learned building it** — including several bugs, two
   overturned conclusions, and one result that was wrong in a genuinely
   instructive way.

> **Scope, stated honestly up front.** This is a faithful implementation of the
> paper's *mechanism* at small dimension, verified against exhaustive
> enumeration. It is **not** a competitive lattice solver and does not reproduce
> the paper's asymptotic complexity: we substitute Babai's nearest-plane
> algorithm for the paper's preprocessed BDD oracle, and a heuristic Klein
> sampler for its asymptotically efficient discrete Gaussian sampler.
""")

# ───────────────────────────────────────────────────────────── problem
md(r"""
## 1. The problem

A **lattice** $\mathcal{L} \subset \mathbb{R}^n$ is the set of all integer
combinations of $n$ independent basis vectors $b_1,\dots,b_n$. The **Shortest
Vector Problem (SVP)** asks for a non-zero $v \in \mathcal{L}$ of minimum
Euclidean norm, $\lambda_1(\mathcal{L})$.

Easy to state, and hard: exact SVP is NP-hard under randomized reductions, and
it is the foundation most post-quantum cryptography rests on. The best known
*worst-case* algorithm ran in $2^{n+o(n)}$ time (Aggarwal–Dadush–Regev–
Stephens-Davidowitz, STOC 2015). This paper improves that to $2^{0.6039n}$.

The catch that makes it interesting: the difficulty is that the answer is hidden
in an exponentially large discrete search space, with no gradient to follow.
""")

# ───────────────────────────────────────────────────────────── math
md(r"""
## 2. The mathematics, in brief

### The periodic Gaussian

For width $s>0$ let $\rho_s(x) = e^{-\pi\|x\|^2/s^2}$, and define the
**periodic Gaussian**

$$F_s(z) \;=\; \frac{\rho_s(\mathcal{L}+z)}{\rho_s(\mathcal{L})}.$$

$F_s$ is $\mathcal{L}$-periodic. By Poisson summation it has a second,
*dual-side* representation as an expectation over a discrete Gaussian on the
dual lattice $\mathcal{L}^*$ — which is what makes it **estimable by sampling**:

$$F_s(z) = \mathbb{E}_{X \sim D_{\mathcal{L}^*,1/s}}\!\left[e^{2\pi i \langle X, z\rangle}\right].$$

### The mid-point trick

Differentiate twice. The Hessian likewise has both a primal-side sum over
lattice points and a dual-side expectation (paper Eqs. 1–2). Now evaluate it at
the **midpoint of a shortest vector**, $z = v/2$:

$$\nabla^2 F_s(v/2) + aI \;=\; \frac{4\pi^2}{s^4\rho_s(\mathcal L)}\left(\frac{vv^{T}}{2}e^{-\pi\lambda^2/4s^2} \;+\; \underbrace{\textstyle\sum_{y\neq 0,v}(\cdots)}_{\text{exponentially smaller}}\right).$$

Every lattice point other than $0$ and $v$ sits *much* farther from $v/2$ than
$\|v/2\|$ does, so its Gaussian weight is exponentially suppressed. What is left
is dominated by a rank-one term $vv^{T}$ — meaning:

> **The top eigenvector of the Hessian at $v/2$ points along $v$.**

Formally (Lemma 3.6), the unit top eigenvector $q$ satisfies
$\min_{\sigma\in\{\pm1\}}\|q - \sigma v/\lambda\| = O(n^{-1/2})$.

### From a direction to the exact answer

A direction plus a length estimate gives a point close to $v$ — close enough to
be a **Bounded Distance Decoding** instance, which a decoder recovers exactly.
So the algorithm's shape is:

$$\textbf{cheap randomized estimate} \;\to\; \textbf{direction} \;\to\; \textbf{one expensive exact decode}.$$

The sampling width is not free to choose — it is pinned by the paper's Eq. 4:

$$\xi_t = \sqrt{\frac{4nt\ln 2}{\pi d^2}}, \qquad t_0 = \frac{\beta^2}{4e\ln 2} \approx 0.23147, \qquad t_0 < t < \tfrac14 .$$

### Finding the midpoint you don't know

You don't know $v$, so you don't know where to evaluate. Candidate midpoints are
indexed by **parity classes** $\mathcal{L}/2\mathcal{L} \cong \mathbb{F}_2^n$ —
$2^n$ of them. §4 evaluates the estimator for *all* classes at once with a fast
**Walsh–Hadamard transform**; §5–§6 shrink the search further with random
sublattice cosets and importance sampling.
""")

# ───────────────────────────────────────────────────────────── setup
md("""
## 3. The engine

Everything below runs against our Rust implementation through its PyO3
bindings. Build it with `cd ../engine && maturin develop --release`.
""")

code("""
import math, time
import numpy as np
import matplotlib.pyplot as plt
import svp_hessian as sh

plt.rcParams.update({"figure.figsize": (9, 4), "axes.grid": True,
                     "grid.alpha": .3, "font.size": 10})

print("engine:", sh.__doc__)
print("MAX_DIM =", sh.MAX_DIM, " t0 =", round(sh.t0(), 6))
""")

md("""
### A first solve

The classic sanity check: solve, then verify against exhaustive enumeration.
""")

code("""
B = [[3., 1., 4.],
     [1., 5., 9.],
     [2., 6., 5.]]

res = sh.solve(B, samples=800)
oracle_norm, oracle_vec = sh.brute_force(B, 2)

print(f"solver      : norm {res['norm']:.9f}  vector {res['vector']}")
print(f"brute force : norm {oracle_norm:.9f}  vector {oracle_vec}")
print(f"candidates examined: {res['candidates']}")
print("MATCH" if abs(res['norm'] - oracle_norm) < 1e-9 else "MISMATCH")
""")

# ───────────────────────────────────────────────────────────── mechanism
md(r"""
## 4. The core claim, demonstrated

Does the Hessian's top eigenvector really point at the shortest vector? We
evaluate at $z=w/2$ for a representative $w$ of $v$'s parity class (deliberately
*not* $v$ itself — the mechanism must work for any representative) and measure
alignment as sample count grows.
""")

code("""
def midpoint_for(basis, seed=0):
    \"\"\"A midpoint z = w/2 where w is *some* representative of v's parity class.\"\"\"
    lll, _ = sh.reduce_basis(basis)
    lam, v = sh.brute_force(basis, 2)
    v = np.array(v); lll = np.array(lll)
    rng = np.random.default_rng(seed)
    nudge = rng.integers(-1, 2, size=len(v))          # w = v + 2*(lattice point)
    w = v + 2 * (nudge @ lll)
    return w / 2.0, lam, v / np.linalg.norm(v)

z, lam, v_unit = midpoint_for(B)
counts = [25, 50, 100, 250, 500, 1000, 2500, 5000]
align = []
for N in counts:
    q = np.array(sh.hessian_direction(B, list(z), lam, samples=N, seed=7))
    align.append(abs(float(q @ v_unit)))

fig, ax = plt.subplots(1, 2)
ax[0].semilogx(counts, align, "o-")
ax[0].axhline(1.0, ls="--", c="k", lw=.8)
ax[0].set(xlabel="discrete Gaussian samples", ylabel="|cos| with true shortest vector",
          title="Hessian eigenvector alignment")
ax[1].loglog(counts, [1 - a for a in align], "o-", c="crimson")
ax[1].set(xlabel="samples", ylabel="angular error  1 - |cos|",
          title="the same, as error (log-log)")
plt.tight_layout(); plt.show()

print(f"with {counts[-1]} samples: |cos| = {align[-1]:.6f}  "
      f"(angular error {1-align[-1]:.2e})")
""")

md("""
A few hundred samples already give better than 0.99 alignment. That is the whole
paper in one plot: **a cheap random average knows which way the answer lies.**
""")

# ───────────────────────────────────────────────────────────── unassisted
md("""
## 5. The full solver, with no hints

Above we told the estimator which parity class to look at. The real solver
doesn't get that: it searches all $2^n$ classes, batched via the
Walsh–Hadamard transform. Here it is across dimensions, each verified against
brute force.
""")

code("""
def random_basis(n, seed):
    rng = np.random.default_rng(seed)
    while True:
        M = rng.integers(-4, 5, size=(n, n)).astype(float)
        if abs(np.linalg.det(M)) > 1e-6:
            return M.tolist()

rows = []
for n in range(2, 9):
    Bn = random_basis(n, seed=100 + n)
    t0_ = time.perf_counter(); r = sh.solve(Bn, samples=600); dt = time.perf_counter() - t0_
    o_norm, _ = sh.brute_force(Bn, 2)
    rows.append((n, r["norm"], o_norm, abs(r["norm"] - o_norm) < 1e-6 * max(o_norm, 1),
                 r["candidates"], dt))

print(f"{'n':>2} {'solver':>12} {'oracle':>12} {'ok':>4} {'candidates':>11} {'time':>8}")
for n, s, o, ok, c, dt in rows:
    print(f"{n:2d} {s:12.6f} {o:12.6f} {str(ok):>4} {c:11d} {dt:7.3f}s")
print(f"\\nall correct: {all(r[3] for r in rows)}")
""")

code("""
ns  = [r[0] for r in rows]
ts  = [r[5] for r in rows]
cs  = [r[4] for r in rows]
fig, ax = plt.subplots(1, 2)
ax[0].semilogy(ns, ts, "o-"); ax[0].set(xlabel="dimension n", ylabel="seconds",
                                        title="solve time (log scale)")
ax[1].semilogy(ns, cs, "s-", c="darkorange")
ax[1].semilogy(ns, [2**n * 2 for n in ns], "--", c="grey", label="$2^n\\\\cdot 2$ classes×signs")
ax[1].set(xlabel="dimension n", ylabel="candidates decoded",
          title="work grows as $2^n$"); ax[1].legend()
plt.tight_layout(); plt.show()
""")

md("""
The straight line on a log axis is the $2^n$ parity-class search — exactly the
cost §5 and §6 of the paper exist to reduce.
""")

# ───────────────────────────────────────────────────────────── rust vs python
md("""
## 6. Rust vs the Python prototype

We prototyped in Python first (six modules, every paper section), then ported
the measured-best configuration to Rust. Same lattices, same parameters, both
verified.

| n | Python | Rust | speedup |
|---|---|---|---|
| 4 | 1.35 s | 0.04 s | 32× |
| 5 | 2.10 s | 0.06 s | 37× |
| 6 | 2.58 s | 0.05 s | **49×** |
| 7 | 3.17 s | 0.09 s | 34× |
| 8 | 2.56 s | 0.08 s | 31× |

That headroom is what moves the practical ceiling from about $n=8$ to $n=14$
(14 s, 28 MB). Reproduce with `python3 ../engine/bench_vs_python.py`.
""")

# ───────────────────────────────────────────────────────────── findings
md(r"""
## 7. What we actually learned

The implementation was the easy part. These are the things that only surfaced
because we built it, measured it, and checked our own claims.

### 7.1 The width parameter is silently load-bearing

Our first estimator guessed the dual sampling width ad hoc. It produced
plausible matrices, no errors, no crashes — and **cosine similarity
indistinguishable from random chance**. Nothing failed loudly; the signal simply
wasn't there. The fix was reading §3.1 closely enough to use the paper's actual
$\xi_t$ (Eq. 4), after which alignment jumped straight to >0.999.

*Lesson: when a paper pins a constant, take the constant. A wrong scale in a
statistical estimator doesn't error — it just quietly returns noise.*

### 7.2 Batching gave the predicted asymptotic win

§4's Walsh–Hadamard reformulation is an *exact reindexing*, so its test is exact
equality against the naive sum (agreement ~1e-15), not a statistical check. The
speedup grew with both $n$ and sample count exactly as
$O(2^n N) \to O(N + n2^n)$ predicts — up to **101×** at $n=10$, $N=40{,}000$.

### 7.3 A negative result, then its resolution

Assembling the full pipeline produced an uncomfortable finding: the paper's
later refinements (§5 cosets, §6 importance sampling) made our implementation
**slower**, and time grew monotonically with the coset parameter $\chi$ — the
opposite of the theory.

We reported it as-is, then root-caused it: our coset sampler used rejection
sampling, paying a real $\sim2^h$ overhead that swamped the search-space savings
at small $n$. Building a sampler that constructs the sublattice basis *directly*
(zero rejection) **reversed the trend** — time now decreases with $\chi$, as the
paper predicts.

*Lesson: a negative result against a published claim is usually a fact about
your implementation. Publish it, then go find which.*

### 7.4 Two bugs that were the same bug

Reimplementing the discrete-Gaussian combination identity, we wrote a sampler
that bucketed samples by coset and paired within buckets. It gave the wrong
distribution (≈2× too much mass off-centre). A second, cleverer "zero-rejection"
fix gave *the same wrong answer by a different route*.

Both weighted each coset **linearly** in its mass where the identity requires
**quadratic** weighting. Once named that precisely, the bias stopped being a
barrier and became a **density ratio you divide out** — one importance weight,
and the fast sampler is exactly correct, 14–46× more accurate than the naive one.

### 7.5 The quantity you need is often already computed

That correction needed each coset's Gaussian mass — a theta-function sum with no
closed form. It turned out **Klein's algorithm computes it internally** as a
by-product and simply wasn't returning it.

The same pattern then recurred: Klein's sampler is itself biased (up to 0.32
relative error vs exactly-enumerated ground truth, and it *doesn't* vanish with
more samples). The mechanism is that Klein's output law is
$\rho(v-t)/\prod_i Z_i$, exact only if $\prod_i Z_i$ is path-independent — so
$\mathrm{std}(\log \prod_i Z_i)$ **is** its error, correlating at $r=+0.955$.
Weighting by that same quantity makes Klein unbiased.

*Three times in one project: diagnose a bias precisely enough to write it as a
ratio of densities, and it converts from a correctness barrier into a correction
term.*

### 7.6 Gram–Schmidt skew was the wrong statistic

We first suspected Klein failed on lattices with skewed Gram–Schmidt profiles.
It doesn't correlate ($r=-0.338$, wrong sign) — because **skew is
scale-invariant and Klein's difficulty is not.** A lattice with perfectly uniform
GS norms is starved on *every* coordinate if all of them are large relative to
$\sigma$. The worst lattice we found had the *lowest* skew.

### 7.7 The most instructive wrong answer

We then retested the whole pipeline with the bias correction on. Scored against
the true shortest vector it looked **worse**. Variance? No. Ratio bias? No —
both plateaued.

Computing the **exact** Hessian by enumeration explained it: on that lattice the
exact Hessian's own top eigenvector sits $0.0044$ away from $v$ — that is Lemma
3.6's residual, which no sampler can remove. The corrected estimator converges
to *exactly that*. The uncorrected one errs **toward** $v$ by luck, landing
"better than exact."

Scored against what the estimator actually estimates, the correction wins 5/6
lattices by 14–46×.

*Lesson: score an estimator against the thing it estimates, not the thing you
ultimately want. We had those confused, and it inverted the ranking.*

### 7.8 Success rates can be near-worthless evidence

A control we almost didn't run: at $n=8$, **512 purely random directions** —
no Hessian at all — also recovered the true shortest vector 8/8 times. Babai
decoding plus enough tries is simply forgiving at these dimensions.

The honest comparison is single-shot, no search: random guessing **20%**, the
Hessian mechanism **100%**. The mechanism is real — but "our solver found it
every time" was never the evidence that showed it.

### 7.9 Derived constants catch what copied constants cannot

The last gap we closed was the paper's optimized parameters $(r, R, \chi)$,
which come out of §6.1's Kabatiansky–Levenshtein sphere-packing machinery. We
built that chain — $B_{KL} \to \beta \to t_0 \to g_2 \to \iota$ — and then
**optimised from scratch**, recovering the paper's values to $\sim10^{-7}$
without being told them:

| | $r$ | $R$ | $\chi$ | exponent |
|---|---|---|---|---|
| our optimizer | 0.2222354 | 0.4006130 | 0.3961343 | 0.6038657 |
| paper §6.5 | 0.2222355 | 0.4006130 | 0.3961331 | 0.603867 |

The same code independently reproduces Remark 6.10's variant (0.604035) and the
quantum exponent (0.54106) — three separate targets from one implementation.

Two things fell out. First, our computed $\iota$ disagreed with a value we had
transcribed by eye from the PDF, and **the transcription was wrong** (two digits
swapped), not the computation. A derived constant can tell you it disagrees; a
copied one cannot. Second, the illustrative parameters we had been using were
*valid* — they satisfied every constraint — but gave exponent **0.700 vs 0.604**.
Nothing errored. Passing a feasibility check is not evidence of a good choice.

And when we fed the optimal parameters back in, the pipeline got **~2× slower**
at $n=6$, because larger $\chi$ means more coset-rejection overhead that only
amortises asymptotically. Third time this project has seen an asymptotically
better configuration lose at measurable scale.

### 7.10 A cross-language bug the port caught immediately

Python's `round()` and numpy's `rint` use **banker's rounding** (half-to-even);
Rust's `f64::round` rounds half **away from zero**. LLL's size-reduction step
evaluates `round(mu)` where $\mu = \pm0.5$ is exactly the reduction boundary and
therefore constant — so the two languages silently produced *different valid*
reduced bases. The parity fixtures caught it on their first run.
""")

# ───────────────────────────────────────────────────────────── robustness
md("""
## 8. Engineering: the boundary is guarded

The engine is a library that reads files it did not write, so every failure is a
typed error rather than a panic. The load-bearing check is **dimension**: the
batched solver allocates $2^n$ matrices, so an unvalidated $n$ from a file is an
*uncatchable multi-gigabyte abort*, not a reportable error.
""")

code("""
bad_inputs = [
    ("singular basis",   [[1., 2.], [2., 4.]]),
    ("ragged rows",      [[1., 0.], [0.]]),
    ("NaN entry",        [[float('nan'), 0.], [0., 1.]]),
    ("empty",            []),
    ("dimension gate",   [[1. if i == j else 0. for j in range(25)] for i in range(25)]),
]
for label, bad in bad_inputs:
    try:
        sh.solve(bad)
        print(f"  {label:16s} -> NOT REJECTED (bad!)")
    except Exception as e:
        print(f"  {label:16s} -> {type(e).__name__}: {str(e)[:64]}...")
""")

md("""
And the FFI boundary itself. Unwinding a Rust panic across `extern` is undefined
behaviour — in practice a segfault that takes the interpreter with it. The
bindings fence every export, so a panic arrives as an ordinary Python exception.

The cell below **deliberately triggers a panic inside Rust**. A fence that has
never fired is a hypothesis, not a harness.
""")

code("""
try:
    sh._panic_for_testing()
except RuntimeError as e:
    print("caught as a Python exception:")
    print(" ", str(e)[:150], "...")

print("\\ninterpreter still alive:", sh.solve(B, samples=200)['norm'] > 0)
""")

# ───────────────────────────────────────────────────────────── limits
md(r"""
## 9. Honest limits

- **Not the paper's complexity.** Babai stands in for the preprocessed BDD
  oracle; Klein stands in for the efficient DGS. We reproduce the *mechanism*,
  not the $2^{0.6039n}$ bound.
- **Toy dimensions.** Ground truth is exhaustive enumeration, so correctness is
  only ever verified at $n \lesssim 14$. Nothing here says the behaviour
  persists at cryptographic dimensions ($n$ in the hundreds).
- **Parameters now derived, but untestable here.** $(r, R, \chi)$ come from the
  paper's own optimisation (§7.9) rather than being hand-picked — but they
  optimise an *asymptotic exponent* and make no measurable difference, indeed a
  measurable slowdown, at $n \le 8$.
- **§5/§6 measured, not ported.** They are implemented and studied in the Python
  prototype; the Rust engine ports §3+§4 because that is what measured fastest
  *here*. At the paper's asymptotic scale the ranking would differ.
- **Sample sizes.** Several findings rest on 6–18 lattices at $n \le 6$. The
  correlations are strong but the samples are small.

## 10. Where this could matter beyond cryptography

SVP and its sibling CVP show up in places with no cryptographic content at all:
**MIMO sphere decoding** in 5G/WiFi receivers, **GNSS carrier-phase ambiguity
resolution** (the LAMBDA method), **integer relation detection** (PSLQ — the BBP
formula for $\pi$ was found this way), **crystallographic cell reduction**, and
**lattice vector quantization** for LLM weight compression (QuIP#, AQLM).

We built this to understand a technique, not to serve an application. But
"cheap randomized estimate → direction → one expensive exact step" is a shape
worth recognising — it is the same shape as mixed-precision iterative refinement
in numerical linear algebra, arrived at from a completely different direction.
""")

md("""
---

**Sources and code**

- Paper: [arXiv:2608.02478v2](https://arxiv.org/abs/2608.02478) — Minki Hhan, KAIST, 2026
- Prior best: Aggarwal, Dadush, Regev, Stephens-Davidowitz, *STOC 2015*
- Python prototype: `../prototype/` (modules 1–6, one per paper section plus two lab-motivated additions)
- Rust engine: `../engine/` — `cargo test` (25 tests) and `python3 tests/test_bindings.py` (14 tests)
- Parameter derivation: `../prototype/module7_optimal_parameters/`
- Full phase-by-phase log with every measurement: `../LAB_PLAN.md`
""")

NB["cells"] = C
NB["metadata"] = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python"},
}

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "svp_hessian_demo.ipynb")
with open(out, "w") as f:
    nbf.write(NB, f)
print("wrote", out, f"({len(C)} cells)")
