# Topological chaos in the Izhikevich neuron model: a threshold and exact entropy values

The Izhikevich model is a standard two-variable model of a spiking neuron. For one published chaotic setting (a = 0.2, b = 2, c = −56, I = −99, with d = −16) chaos had been seen in simulations. This repository gives a computer-assisted proof of where *topological* chaos (positive topological entropy h of the spike-to-spike map) begins when the reset parameter d varies, and exact values of h.

**Author:** Cyrus White (whiteshade15). **Read first:** [NOTE.md](NOTE.md).

> **AI disclosure.** The proof, the programs and the texts were produced by an AI assistant (Claude, by Anthropic) at the author's request, and re-checked by separate instances of the same assistant acting as reviewers. No human has checked the proof or refereed this work.

## Result

With d_b = −9.18320633397378785679…:

| d | entropy h |
|---|---|
| d_b + 10⁻²⁰ to 0 | 0 |
| −10.264 to d_b − 10⁻²⁰ | ln((1+√5)/2) ≈ 0.4812 |
| −11.5 to −10.28 | ln(1+√3) ≈ 1.0051 |
| −17.96 to d_b − 10⁻²⁰ | positive everywhere |
| −16 (published setting) | 1.28229267406…, enclosed within 2·10⁻¹² |

At d = −10 and d = −11 a stable regular firing pattern coexists with positive entropy: there, topological chaos exists although a regular pattern attracts an open set of starts. Published simulations report chaos only for d below about −11.9.

## What is not proved

- That chaos is *observable* (for a set of starts of positive measure). Positive entropy does not say so.
- That d_b is the exact threshold: the proof leaves a window of width 2·10⁻²⁰.
- Anything for d outside [−17.96, 0]; the exact value of h for d in (−10.28, −10.264) or below −11.5 (only lower bounds, and enclosures at a few values of d).
- Anything for other values of a, b, c, I.
- Novelty. We found no earlier proof or entropy value, but our search was by keywords only and is not exhaustive (see NOTE.md, section 6).

## Reproduce

Linux, Python 3 with `python-flint` (tested with 0.9.0) and `scipy`. No randomness. About two to three minutes on four cores.

```
bash run_all.sh > out.txt && diff out.txt expected_output.txt
```

The second column printed by `check.py` comes from SciPy in floating point; its last digits may vary. Everything else is interval arithmetic. `python3 theorems.py A` also prints K and d_b.

`independent/` holds a second program, written by a reviewing agent, with another integrator and another way to count laps. It is in floating point and is a check, not a proof. It needs `gmpy2`, `numpy` and `scipy`: `bash independent/run.sh` (about two more minutes; compare with `independent/expected_output.txt`). Its last digits may vary too, and its comments and messages are partly in French.

## Files

- `intervals.py`: rigorous Taylor integrator. `manifolds.py`: equilibria, invariant manifolds, discontinuities. `theorems.py`: Theorems 2 and 4. `entropy.py`: Theorem 3. `check.py`: preliminary test.

## Licence

Apache License 2.0, see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Corrections and pointers to earlier work are welcome: please open an issue.
