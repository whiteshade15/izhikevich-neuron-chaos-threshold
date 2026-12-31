# Topological chaos in the Izhikevich neuron model: a threshold and exact entropy values

**Cyrus White (whiteshade15)**. 30 December 2026. Not refereed.

*AI disclosure.* The proof, the programs and this text were produced by an AI assistant (Claude, by Anthropic) at the author's request, and re-checked by separate instances of the same assistant acting as reviewers. No human has checked the proof or refereed this note.

## 1. Model and question

v′ = 0.04v² + 5v + 140 − u + I, u′ = a(bv − u); when v reaches 30, v is reset to c and u to u + d. We take a = 1/5, b = 2, c = −56, I = −99 exactly, and let d vary. The setting d = −16 is given in [N15], which attributes it to Izhikevich [I04].

Ψ(x) is the value of u at the first passage v = 30, starting from (v, u) = (−56, x), and Φ_d = Ψ + d is the spike-to-spike map. The flow does not depend on d: only the translation does. Let u_c = −113.56, the only x with v′ = 0 on the line v = −56.

*Entropy.* With L, ℓ, d1, d2, d3 as in Theorem 1, put m = min(ℓ + d, Φ_d(L + d)) and J = J_d = [m, L + d]. J is invariant for −17.96 ≤ d ≤ 0 (part G of `theorems.py`). Cut J at d1, d2, u_c, d3. A word of length n is *admissible* if it lists the branches visited by x, Φ_d(x), …, Φ_d^{n−1}(x) for some x in J whose orbit avoids these points. Then h(d) = lim (1/n) ln(number of admissible words). *Topological chaos* means h > 0. It does not mean that the chaos is visible in a simulation.

**Question.** For which d is h(d) > 0, and what is its value?

## 2. Results (computer-assisted)

**Theorem 1.** The vector field has two equilibria, a repelling focus F and a saddle S. For x ≤ 60 the trajectory from (−56, x) never spikes if and only if x is one of three points d1 < d2 < u_c < d3:
d1 = −115.47117014235…, d2 = −114.01234113201…, d3 = −112.92897337265…
Ψ is continuous and strictly increasing on A = (−∞, d1), B = (d1, d2), C = (d2, u_c), and strictly decreasing on C′ = (u_c, d3), D = (d3, 60]. With L = −31.75604222620…, ℓ = −103.74576703868… and K = Ψ(u_c) = −98.88361886727…: Ψ → L at d1⁻, d2⁻, d3⁺ and Ψ → ℓ at d1⁺, d2⁺, d3⁻.

**Theorem 2.** Let d_b = d3 − ℓ = −9.18320633397378785679…

- h(d) = 0 for all d in [d_b + 10⁻²⁰, 0].
- h(d) = ln((1+√5)/2) for all d in [−10.264, d_b − 10⁻²⁰].
- h(d) = ln(1+√3) for all d in [−11.5, −10.28].
- h(d) > 0 for all d in [−17.96, d_b − 10⁻²⁰]: at least ln((1+√5)/2) on [−11.73, d_b − 10⁻²⁰] and at least ln 2 on [−17.96, −11.727].

So h goes from 0 to ln((1+√5)/2) inside a window of width 2·10⁻²⁰ around d_b. We do not prove that d_b is the exact threshold, nor that h jumps there in one step.

**Theorem 3.** At d = −16, 1.28229267406 ≤ h ≤ 1.28229267407. Enclosures for other values of d are in `expected_output.txt`.

**Theorem 4.** At d = −10, every orbit that starts in I0 = [−112.9, −95.5] stays in D and converges to an attracting fixed point u* ≈ −109.053161 (Φ′ ≈ −0.76). At d = −11 the same holds with I0 = [−112.6, −103.5] and u* ≈ −109.603049 (Φ′ ≈ −0.88). Regular firing is thus stable there, although h > 0.

*Numerical observation, not proved.* In a reviewer's experiment (script not included), 300 random starts out of 300 in J ended in this regular firing, for d = −10 and for d = −11.

**Not proved:** that the chaos is observable (an absolutely continuous invariant measure) at d = −16; that almost every orbit is regular on the two plateaus; anything for d outside [−17.96, 0]; the exact value of h for d in (−10.28, −10.264) or below −11.5 (only lower bounds, and enclosures at a few values of d); anything for other a, b, c, I.

## 3. Proof of Theorem 1

Write p(v) = v²/25 + 5v + 41, so v′ = p(v) − u.

1. *Bounds.* While v ≤ 30, u′ ≤ (60 − u)/5, so u ≤ max(u(0), 60). On v = 30, v′ = 227 − u > 0 if u < 227: the passage is transverse. If u ≤ 60 and v ≤ −130, then v′ ≥ p(−130) − 60 = 7 > 0; so v is bounded below, and then u is bounded below. A trajectory with x ≤ 60 that never spikes is bounded.
2. *Equilibria.* p(v) = 2v, that is v²/25 + 3v + 41 = 0, gives v_S ≈ −17.97 (negative determinant: saddle) and v_F ≈ −57.03 (positive trace, negative discriminant: repelling focus).
3. *Repelling disc.* Let x = v − v_F, y = u − 2v_F, α = (J_F + 1/5)/2 with J_F = p′(v_F), and E = 0.4x² − 2αxy + y². The Jacobian minus half its trace preserves E, so E′ = tr·E + (2/25)x²(P11x + P12y) > 0 for 0 < E < E_max, with P11 = 0.4, P12 = −α and E_max the explicit bound computed in `manifolds.py`. The disc {E < E_max} is attracted to F in backward time, and it does not touch v = −56 (`manifolds.py`).
4. *Manifolds of S.* Series P(θ) = S + Σ p_nθⁿ with λθP′ = f(P), p_1 = (1, J_S − λ), v_n = (1/25) q_n (nλ + 1/5)/det_n, q_n = Σ_{0<i<n} v_i v_{n−i}. Tail: if |v_i| ≤ C rⁱ/(i+1)² for i < n, then, since Σ_{0<i<n} 1/((i+1)²(n−i+1)²) ≤ 8(π²/6 − 1)/(n+2)² < 5.16/(n+1)², |v_n| ≤ (5.16 C/25)·g·C rⁿ/(n+1)² with g ≥ |(nλ + 1/5)/det_n|. The program checks 5.16·C·g/25 ≤ 1 for n > 400, and |u_n| ≤ |v_n|.
5. *Right branch of W^s(S).* Its slope at S, J_S − λ_s, exceeds J_S = p′(v_S), so it starts in G = {v > v_S, u > p(v)}. G is invariant in backward time: on u = p(v) with v > v_S, v′ = 0 and u′ = (2v − p(v))/5 < 0; on v = v_S with u > p(v_S), v′ < 0. So this branch does not meet v = −56.
6. *Left branch.* It is integrated backward with intervals down to the disc around F. It crosses v = −56 exactly three times, which gives d1, d3, d2. On each step that touches v = −56, v′ keeps a strict sign.
7. *No periodic orbit.* Such an orbit in v ≤ 30 surrounds equilibria of total index +1, hence F and not S. The left branch of W^s(S), which goes from F to S, would cross it: contradiction.
8. *Conclusion.* Both branches of W^u(S) spike (computed; they give L and ℓ). A bounded trajectory that never spikes has an ω-limit set without periodic orbit, so it contains an equilibrium (Poincaré–Bendixson). F is excluded, as it repels. So S is in it, and if the trajectory is not in W^s(S), the ω-limit set contains a point of W^u(S)∖{S}, whose trajectory passes v = 30: contradiction.
9. *Monotonicity and limits.* Ψ′(x) = exp(∫div)·v′(start)/v′(end) has the sign of u_c − x. Near d_i the trajectory follows S and then a branch of W^u(S), so the limit is L or ℓ; monotonicity and one certified value at distance 10⁻¹¹ on each side decide which.

Thanks to monotonicity, everything below, except the bound on Φ′ in Theorem 4, uses only values of Ψ at points. They are enclosed by Taylor expansion of order 80 with remainder on an a priori box, at 420 bits (`intervals.py`, on Arb).

## 4. Proof of Theorem 2

For d ≤ 0, L + d ≤ 60.

**h = 0.** Let s = ℓ + d ≥ d3 + 10⁻²⁰; here m > u_c. If m ≥ d3, J lies in D ∪ {d3} and has only the word DDD… Otherwise d ≤ d_a (defined in the program). With y = Φ_d(s), the program checks Ψ(y) > ℓ, so Φ_d([s, y]) = [Φ_d(y), y] ⊂ [s, y] ⊂ D, and Φ_d(C′ ∩ J) ⊂ (s, K + d] ⊂ [s, y]. All words have the form DⁱC′Dʲ or Dⁱ: their number grows at most linearly.

**Trap.** On each piece [p, q] of values of d, the program finds x1 < x2 in D with Φ_d([x1, x2]) inside the interior of I0 = [x1, x2]. Put U = (d3, x1), V = (x2, L + d). Then Φ_d(U) = (Φ_d(x1), L + d) contains V and lies in I0 ∪ V.

**Golden mean.** Here d2 < m, Φ_d(L + d) < d3 and ℓ + d < d3. *Upper bound:* C ∩ J maps into I0; C′ ∩ J into C ∪ C′ ∪ {d3} ∪ U ∪ I0; U into V ∪ I0; V into C ∪ C′ ∪ U ∪ I0; I0 is absorbing. The loops of this graph are C′C′, UV and C′UV, and the first two are disjoint. Its determinant is 1 − z − z² − z³ + z·z² = 1 − z − z², hence the golden mean. *Lower bound:* let P = (max(Φ_d(L + d), ℓ + d, u_c), d3). Then Φ_d(P) ⊇ P ∪ U (the program checks sup > x1), Φ_d(U) ⊇ V and Φ_d(V) ⊇ P ∪ U: the same graph. Words in this graph and words in branches correspond up to a polynomial factor, since Φ_d reverses order on D and the alternation of U, V, I0 is forced. V is not empty, as Φ_d(x2) > x1 > d3 > Φ_d(L + d) gives x2 < L + d. For "≥" alone (parts E1, E2) only the lower bound is used.

**1 + √3.** Here d1 < m, Φ_d(L + d) < d2 and ℓ + d < d2. B ∩ J maps into I0 ∪ V and covers V; the images of C, C′ and V each cover B, C, C′ and U, and otherwise meet only I0, which is absorbing and is not fully covered; U maps into V ∪ I0 and covers V. (In the lower bound, B stands for (max(Φ_d(L + d), ℓ + d), d2).) If b, c, c′, u, v are the growth weights of the branches, then c = c′, b = u, λb = v and λv = u + b + 2c = λc. So λ = 2 + 2/λ, λ² = 2λ + 2 and λ = 1 + √3.

**ln 2.** Here ℓ + d < d1 and Φ_d(L + d) < d1. Then Φ_d(B) ⊇ B ∪ (D ∩ J) and Φ_d(D ∩ J) ⊇ B ∪ (D ∩ J).

## 5. Proofs of Theorems 3 and 4

*Theorem 3.* We use the Hofbauer tower. Its states are the open intervals Φ_d^k(cylinder), whose endpoints are iterates of L + d, ℓ + d, K + d. Paths from J correspond one to one to admissible words. We cut at depth N: deleting the deeper states gives a lower bound, and replacing them by J, which contains them, gives an upper bound. Spectral radii are enclosed by the Collatz–Wielandt inequalities in exact fractions (`entropy.py`).

*Theorem 4.* Φ_d is decreasing on I0 and Φ_d(I0) lies in the interior of I0. We iterate the endpoints down to an interval X of length < 10⁻⁹ with Φ_d(X) ⊂ X and |Φ_d′| < 1 on X (formula of step 9 in intervals, function `dPsi`). So X holds a unique fixed point, which attracts X and hence I0.

## 6. Earlier work

- [N15] and [N17] study this parameter set numerically, with Lyapunov exponents ([N15b] is a related numerical study by the authors of [N15]). They report a tangent bifurcation at d ≈ −11.9, chaos below it apart from periodic windows, and periodic firing above it. Theorem 2 shows that topological chaos already exists for −11.9 < d < −9.19, where these simulations see regular firing. Theorem 4 is consistent with this at d = −10 and −11: it proves that an open set of starts is attracted to regular firing.
- [CE26] studies intermittency for the same parameters, numerically and with approximate analysis. It places the loss of stability of regular firing at d ≈ −11.78 and visible bursts at d ≲ −11.9, which agrees with Φ′ ≈ −0.88 at d = −11. We read the first half of the article and only a summary of the rest.
- [R17a] proves positive topological entropy for spike-to-spike maps under hypotheses, in the continuous case (Theorem 4.7), and [R17b] mostly treats maps with one discontinuity in the invariant interval, lying to the left of the critical point. Here d3 lies to its right, and J contains up to three discontinuities. According to [R17a], [TB09] (which we did not read) gives a condition for periodic orbits of all periods.
- [ZT09] applies Marotto's theorem to another model, a quadratic integrate-and-fire neuron with adaptation, with conditions checked numerically at one set of parameters.

We found no earlier proof of chaos, entropy value or proved threshold for these parameters. **This search is incomplete.** It covered arXiv, OpenAlex, GitHub, the web and Zenodo (30 December 2026). On Zenodo the queries `Izhikevich AND chaos`, `Izhikevich AND entropy`, `Izhikevich AND "invariant measure"`, `"adaptation map" AND neuron` and `"spiking neuron" AND "topological entropy"` returned nothing relevant; `Izhikevich AND certified` and `"integrate-and-fire" AND "topological entropy"` were first refused by the site (error 429), and returned no record when retried the same day. The search was by keywords only, we did not read [I04], and we read [CE26] in part. We therefore do not claim novelty.

## 7. Checks and weak points

- A separate instance of the assistant recomputed d1, d2, d3, L, ℓ, K with another integrator at about 40 digits (`independent/constants.py`), and h by counting laps directly in floating point (`independent/laps.py`). The constants agree on all printed digits, and h on 5 to 8 decimals depending on d.
- The first version of the proof did not test that J_d is invariant. The reviewer found this gap; part G now certifies it for −17.96 ≤ d ≤ 0.
- The weakest point is the written part: steps 7 and 8 of Section 3, and the transition graphs of Section 4. Only an AI reviewer has checked it. Nothing is formalised in a proof assistant.
- The proof relies on the correctness of the Arb library.

## References

- [CE26] J. Colman, S. Elaskar, *Intermittency and reinjection in single-neuron models: Rulkov-map analysis and Izhikevich-model framework*, 2026, doi:10.3389/fsysb.2026.1955157.
- [I04] E. M. Izhikevich, *Which model to use for cortical spiking neurons?*, IEEE Trans. Neural Networks 15 (2004), 1063–1070. Not read; cited through [N15].
- [N15] S. Nobukawa, H. Nishimura, T. Yamanishi, J.-Q. Liu, *Analysis of chaotic resonance in Izhikevich neuron model*, PLoS ONE, 2015, doi:10.1371/journal.pone.0138919.
- [N15b] The same authors, *Chaotic states induced by resetting process in Izhikevich neuron model*, J. Artificial Intelligence and Soft Computing Research 5 (2015), 109–119, doi:10.1515/jaiscr-2015-0023. Known to us from its abstract only.
- [N17] S. Nobukawa, H. Nishimura, T. Yamanishi, *Chaotic resonance in typical routes to chaos in the Izhikevich neuron model*, Scientific Reports, 2017, doi:10.1038/s41598-017-01511-y.
- [R17a] J. E. Rubin, J. Signerska-Rynkowska, J. D. Touboul, A. Vidal, *Wild oscillations in a nonlinear neuron model with resets: (I) Bursting, spike adding and chaos*, arXiv:1611.02740.
- [R17b] The same authors, *Wild oscillations in a nonlinear neuron model with resets: (II) Mixed-mode oscillations*, arXiv:1509.08282.
- [TB09] J. Touboul, R. Brette, *Spiking dynamics of bidimensional integrate-and-fire neurons*, SIAM J. Appl. Dyn. Syst. 8 (2009), 1462–1506. Not read; cited through [R17a].
- [ZT09] G. Zheng, A. Tonnelier, *Chaotic solutions in the quadratic integrate-and-fire neuron with adaptation*, Cognitive Neurodynamics 3, 197–204, doi:10.1007/s11571-008-9069-6.
