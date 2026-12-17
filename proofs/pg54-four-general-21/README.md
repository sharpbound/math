# `projective-four-general-set-d5-q4`: Independent Verification of $M_3(5, 4) = 21$ (Feulner 2012/2014) and Second Inequivalent 21-Point Set

## Literature Note (Prior Art)

The benchmark `projective-four-general-set-d5-q4` (from Lu, Yang, Fu, and Song, `arXiv:2610.03272v1`, citing Pavese 2025, `DOI:10.1007/s10801-025-01383-w`) lists `21 <= M_3(5, 4) <= 30`, asking for a 22-point 4-general set in $\mathrm{PG}(5, 4)$ — equivalently a parity-check matrix of a linear $[22, 16, \ge 5]_4$ code over $\mathbb{F}_4$.

**Nonexistence of a linear $[22, 16, 5]_4$ code (hence $M_3(5, 4) = 21$) was already proved by Thomas Feulner:**

- Thomas Feulner, *"Classification and nonexistence results for linear codes with prescribed minimum distances"*, *Designs, Codes and Cryptography* **70**(1–2), 127–138 (online June 2012, print January 2014), **Theorem 3**, DOI `10.1007/s10623-012-9700-8` (also reflected in the University of Bayreuth code-bounds table at `n=22, k=16, q=4` with `d_max = 4`).

No priority is claimed for $M_3(5, 4) = 21$. This directory archives:
1. A self-contained, zero-dependency 213-line C17 verifier (`audit.c`) independently re-proving nonexistence of a 22-point 4-general set in $\mathrm{PG}(5, 4)$ in ~18 seconds single-threaded (`87,395` compatible axis-cell pairs, `64,587,189` extension calls, `0` completions), and
2. A second $\mathrm{P\Gamma L}(6, 4)$-inequivalent 21-point 4-general set (`inequivalent_21.json`), directly addressing `arXiv:2610.03272v1` §8's remark that only one orbit was known.

## Inequivalent 21-Point Construction (`inequivalent_21.json`)

| Invariant | Pavese $V_1$ (`baseline.json`) | `inequivalent_21.json` |
| --- | --- | --- |
| Size / verified metric | `21` | `21` |
| $\mathrm{PGL}(6, 4)$ stabilizer order | `126` (transitive) | `9` ($C_3 \times C_3$, non-transitive) |
| Hyperplane intersection counts (sizes `2..9`) | `126, 147, 252, 294, 126, 189, 168, 63` | `120, 156, 288, 189, 216, 180, 144, 72` |
| Dependent 5-subsets | `504` | `513` |

## Reproduction

```sh
clang -std=c17 -O3 -march=native -Wall -Wextra audit.c -o audit
./audit > audit.replay
cmp audit.log audit.replay
./audit control
```

- `audit.c` SHA-256: `33c4219d87a77057de4af669c94e15827a3c3ebc0d14f8522148493163ff094e`
- `audit.log` SHA-256: `054e0019b344237cd4d5cad9f23ba230ea2745a87080788c97ed4a296a795789`
- `inequivalent_21.json` SHA-256: `999d4612389d41c47130ee11aeb81f330c78e624854f9de48ee89cbda3587b62`
