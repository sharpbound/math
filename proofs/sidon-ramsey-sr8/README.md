# Exact Closure Proof: SR(8) = 83

This directory contains a self-contained C17 proof (`audit.c`, 157 lines) showing that `{1, ..., 83}` cannot be partitioned into 8 Sidon sets (all unordered pair sums `a + b` with `a <= b` distinct within each class). Combined with an explicit 8-Sidon partition of `{1, ..., 82}` (e.g., `incumbent_83.json` or `audit_82_0.json`), this establishes the exact Sidon-Ramsey number:

$$\mathrm{SR}(8) = 83$$

closing the published interval `82 <= SR(8) <= 86` (Roldán-Pensado, Raggi, Garibay, `arXiv:2611.41715v2`, updated 2026-12-11).

## Reproducing the Proof (~2 minutes, single-threaded)

```bash
cc -std=c17 -O3 -march=native -Wall -Wextra audit.c -o audit

# Positive control at n = 82 (must find and verify an 8-Sidon cover; writes audit_82_0.json)
./audit 95 control

# Exact upper bound at n = 83 (exhaustive proof; must output NO COVER)
./audit 240
```

## Proof Outline & Verified Invariants

1. **Complete Sidon enumeration (`rulers()`):** Enumerates every Sidon subset of `[0, 82]` of size `k >= 8` via exact positive-difference bitmasks (`sets[8..12] = 1,238,015,314 / 541,678,966 / 24,751,806 / 15,958 / 0`). Because `sets[12] == 0` is verified directly (without relying on external Golomb-ruler tables), every valid 8-Sidon cover of `83` points must contain `h >= 3` classes of size 11 (`83 <= 11h + 10(8 - h)`).
2. **Exhaustive 11-set clique traversal (`enumerate()`):** Traverses every disjoint clique of 11-sets without mass or reflection pruning (`cliques[1..6] = 15,958 / 9,328,232 / 130,576,218 / 15,660,345 / 2,142 / 0`). Since `cliques[6] == 0`, `h in {3, 4, 5}`, leaving exactly four remaining size profiles: `(10,10,10,10,10)`, `(10,10,10,9)`, `(10,10,8)`, and `(10,9,9)`.
3. **Symmetric integer potential & reflection symmetry (`order()`, `complete()`, `split()`):** Assigns symmetric integer weights `weight[i] == weight[82 - i]` with total sum `0` across `[0, 82]`. Exact maximum masses across all `k`-element Sidon sets are:
   - `top[8] = 16,375`
   - `top[9] = 13,846`
   - `top[10] = 8,572`
   - `top[11] = -3,861`
   Reflection `x -> 82 - x` preserves Sidonness, disjointness, sizes, and weights (`used >= reflect(used)` gates only `complete()`, never clique recursion). Sorting all `24,751,806` 10-sets by non-increasing mass yields sound branch-and-bound pruning, reducing the entire search to **1,339 / 10 / 1** terminal `r = 0` leaves for `h = 3, 4, 5` and `24,310` `(9, 9)` splits — terminating with `NO COVER`.

## SHA-256 Checksums

- `audit.c`: `d90118d5c4be0422af434799876bbfc14167f0895d0537b9bf4cbd4a9cb372da`
- `differences.py`: `8b202913ea57a84a0c2d06ad76f681f1717f052e164e5fc521d56f532fb6b900`
- `incumbent_83.json`: `c182f84261caf4b51993712d65c144353ccf442209c3e0935c87e83d33fe40da`
- `audit_82_0.json`: `c28ba6ee0cdb181c19e282e30eda3aa84e5fa2c229bc3a7250ea76d1bd797a9b`
