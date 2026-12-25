# PC-15825: optimal probe geometry just below d² rays

**Problem.** [PC-15825](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15825), optimal pure-state certification ensembles where no equiangular tight frame (ETF) exists.

**Contributor:** JIANG HAN (SKKU SAINT)

**Status: partial result.** It settles the value of the supremum for infinitely many pairs (d,N) without an ETF, including (3,8), (4,14), (4,15) and every (d, d²−1) with d ≥ 3 a prime power. It does not settle (3,5) and does not classify the optimizers.

## Result

For unit vectors ψ_1,…,ψ_N in C^d and weights w_k ≥ 0, Σw_k = 1, put P_k = |ψ_k⟩⟨ψ_k| and

Q(A) = Σ_k w_k ( ‖Aψ_k‖² − |⟨ψ_k|A|ψ_k⟩|² ),  μ_S = min { Q(A) : tr A = 0, tr A†A = 1 }.

This is the μ_S of the problem (w_k = 1/N), because ‖(I−P_k)Aψ_k‖² = ‖Aψ_k‖² − |⟨ψ_k|A|ψ_k⟩|².

**Theorem 1.** Let d ≥ 3 and N < d². For all rays and all weights, **μ_S ≤ (d−1)/d²**. More generally this holds whenever the P_k do not span the Hermitian d×d matrices.

**Theorem 2.** Let D = {a_1,…,a_d} ⊂ Z_N have d(d−1) distinct nonzero differences a_i − a_j (i ≠ j), i.e. let D be a Sidon set. Then the N rays

ψ_k = d^(−1/2) ( e^{2πi k a_1/N}, …, e^{2πi k a_d/N} ),  k ∈ Z_N,

with equal weights have μ_S = (d−1)/d² exactly, and they are distinct if N < d².

**Consequences.**

1. If d ≥ 3, N < d² and Z_N has a d-element Sidon set, then sup μ_S = (d−1)/d², and it is attained. The leading coefficient of 1−F_e is then 1/(dμ_S) = d/(d−1).
2. Bose's Sidon sets (q elements modulo q²−1) give this for (d,N) = (d, d²−1), every prime power d ≥ 3.
3. Small cases without an ETF:

| d | N | D | optimal μ_S | previous upper bound (N−d)/(d(N−1)) |
|---|---|---|---|---|
| 3 | 8 | {0,1,3} | 2/9 = 0.2222 | 5/21 = 0.2381 |
| 4 | 14 | {0,1,4,6} | 3/16 = 0.1875 | 5/26 = 0.1923 |
| 4 | 15 | {0,1,3,7} | 3/16 = 0.1875 | 11/56 = 0.1964 |
| 5 | 23 | {0,1,3,8,14} | 4/25 = 0.16 | 9/55 = 0.1636 |
| 5 | 24 | {0,1,3,9,20} | 4/25 = 0.16 | 19/115 = 0.1652 |
| 6 | 35 | {0,1,3,7,12,20} | 5/36 = 0.1389 | 29/204 = 0.1422 |

4. (N−d)/(d(N−1)) > (d−1)/d² exactly when N > d²−d+1. So Theorem 1 improves the known bound on the whole range d²−d+1 < N < d², and it gives another proof that no ETF exists there (an ETF would attain the larger value).

For N ≤ d²−d+1 the known bound is at least as strong and Theorem 1 adds nothing.

## Proof of Theorem 1

**Setup.** The conditions ⟨ψ_k|R|ψ_k⟩ = 0 (k = 1..N) are N < d² real linear equations on the d²-dimensional real space of Hermitian matrices. So there is a Hermitian R ≠ 0 satisfying all of them. Let R = Σ_i r_i |e_i⟩⟨e_i| and t = Σ r_i. For each ray put p_i = |⟨e_i|ψ_k⟩|². Then p_i ≥ 0, Σp_i = 1 and Σ r_i p_i = 0.

For i ≠ j the operator A_ij = |e_i⟩⟨e_j| is traceless with norm 1, and Q(A_ij) is the w-average over rays of p_j(1−p_i). Hence for any c_ij ≥ 0 (i ≠ j), not all zero,

μ_S ≤ [ w-average of F(p) ] / Σ_{i≠j} c_ij,  F(p) = Σ_{i≠j} c_ij p_j (1−p_i).

It is enough to choose c_ij with F(p) ≤ ((d−1)/d²) Σc_ij for every such p.

**Main case.** Let λ = −(d−1)t/(d(d−2)), u_i = r_i + λ, s_i = sign(u_i) ∈ {−1,0,1}. Suppose the s_i are not all equal. Take

c_ij = (1 − s_i s_j) ( (d−1)|u_i| + |u_j| ) ≥ 0.

These vanish for i = j, so all sums may run over all i, j. Also u_i s_i = |u_i|, so c_ij = (d−1)|u_i| + |u_j| − (d−1)u_i s_j − s_i u_j. Write U = Σu_i, a = Σ|u_i|, δ = Σs_i, m = Σ|u_i|p_i, σ = Σs_i p_i. From Σr_i p_i = 0 we get Σu_i p_i = λ, and U = t + dλ satisfies (d−1)U = dλ. Then

- Σ_{ij} (d−1)|u_i| p_j(1−p_i) = (d−1)(a−m),
- Σ_{ij} |u_j| p_j(1−p_i) = (d−1)m,
- Σ_{ij} (d−1)u_i s_j p_j(1−p_i) = (d−1)(U−λ)σ,
- Σ_{ij} s_i u_j p_j(1−p_i) = λ(δ−σ).

So F = (d−1)a − σ[(d−1)U − dλ] − λδ = (d−1)a − λδ, independent of p. And Σc_ij = d(d−1)a + da − (d−1)Uδ − δU = d²a − dUδ = (d²/(d−1)) [ (d−1)a − λδ ]. Since the s_i are not all equal, some c_ij > 0, so this is positive and the ratio is exactly (d−1)/d².

**Remaining case: all s_i equal.** If all u_i = 0 then R is a multiple of I, and ⟨ψ_k|R|ψ_k⟩ = 0 forces R = 0, a contradiction. Replacing R by −R if needed, let all u_i > 0. Then U > 0, λ = (d−1)U/d > 0 and t < 0. Because Σr_i p_i = 0, some r_k ≥ 0, i.e. u_k ≥ λ = (d−1)U/d. For j ≠ k, u_j < U − u_k ≤ U/d < λ, so r_j < 0.

- If r_k = 0, then p_j = 0 for all j ≠ k and every ray, so every ψ is e_k. Then Q(|e_i⟩⟨e_j|) = 0 for j ≠ k, and μ_S = 0.
- If r_k > 0, scale R so that r_k = 1. Take c_kj = (d−2) − 2(d−1)r_j > 0 for j ≠ k, and all other c zero. Using Σ_{j≠k} r_j p_j = −p_k,

 F = (1−p_k) [ (d−2)(1−p_k) + 2(d−1)p_k ] = (1−p_k)(d−2+d p_k) ≤ (d−1)²/d,

 a concave quadratic with maximum at p_k = 1/d. Also Σc = (d−2)(d−1) − 2(d−1)(t−1) ≥ d(d−1) because t ≤ 0. The ratio is at most (d−1)/d². ∎

## Proof of Theorem 2

The k-average of (ψ_k)_i conj((ψ_k)_j) is δ_ij/d, since a_i ≠ a_j mod N. So S = Σ_k P_k/N = I/d and the k-average of ‖Aψ_k‖² is 1/d for every normalized A.

For traceless A, ⟨ψ_k|A|ψ_k⟩ = (1/d)Σ_{i≠j} A_ij e^{2πi k(a_j−a_i)/N}; the diagonal part contributes tr A/d = 0. The d(d−1) frequencies are distinct mod N, so by orthogonality of characters the k-average of |⟨ψ_k|A|ψ_k⟩|² is d^(−2) Σ_{i≠j}|A_ij|² ≤ d^(−2), with equality for A = |e_1⟩⟨e_2|. Hence μ_S = 1/d − 1/d² = (d−1)/d². The rays are distinct when N < d² (the range used here). If ψ_k and ψ_l are the same ray with n = k−l ≠ 0 in Z_N, then n(a_i−a_j) = 0 for all i, j, so all differences lie in the proper subgroup {x : nx = 0}, which has at most N/2 elements. It contains 0 and d(d−1) distinct nonzero differences, so N ≥ 2(d²−d+1) > d², a contradiction. ∎

## What is not settled

- **(3,5)**: numerical optimization (2,599 random starts) gives μ_S ≈ 0.14464994, against the upper bound 1/6. This is numerical evidence for a lower value only: no closed form and no matching upper bound is proved.
- Pairs with N < d²−d+1 and no ETF, in general.
- Pairs with d²−d+1 < N < d² where Z_N has no d-element Sidon set, e.g. (5,22), (6,32), (6,33), (6,34). Theorem 1 holds, attainment is open here (non-cyclic groups and non-group sets were not examined).
- A classification of all optimizers.

## Reproduce

    python submission/verify.py      # Python 3 + numpy, a few seconds; output in check_output.txt

Part A checks the weight identities in exact rational arithmetic. Part B checks the Sidon property and distinctness in integers and the gap in floating point. Part C tests random ensembles. The proofs above do not depend on the script. No official checking program exists for this problem.

## Sources and prior work

- K. Mayer, E. Knill, *Quantum Process Fidelity Bounds from Sets of Input States*, https://arxiv.org/abs/1805.04491 (origin of the design problem; abstract read).
- *Probe Geometry and the Cost of Quantum Gate Certification*, https://arxiv.org/abs/2611.40682. Theorem 2 there: μ_S ≤ (N−d)/(d(N−1)), with equality exactly for uniform ETFs.
- *The Singer-Zauner gap for equiangular tight frames*, https://arxiv.org/abs/2605.28738 (no ETF for d²−d+1 < N < d²; abstract read).
- *Removing up to d−2 lines from a SIC is optimal*, https://zenodo.org/records/24655098. It treats a different objective, coherence, on the same range of N.
- J. Iosue et al., *Projective toric designs, quantum state designs, and mutually unbiased bases*, https://arxiv.org/abs/2311.13479. The link between Sidon sets and toric 2-designs is known from there; the rays of Theorem 2 are such designs. What is claimed as new here is Theorem 1 and the resulting optimality for μ_S.
- Bose's theorem (a q-element Sidon set modulo q²−1 exists for every prime power q) is used as a known result; its original paper was not opened. Only consequence 2 depends on it. The table cases are checked directly.

The novelty statement rests on the searches listed in log.md, not on an exhaustive review.

## Tools

Proof, code and text were produced by Claude Opus 5.6 in Claude Code. No independent human check has been made yet.
