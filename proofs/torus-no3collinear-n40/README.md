# Exact Resolution: OEIS A400437 at $n = 40$ ($a(40) = 32$)

The maximum size of a no-three-in-line subset of the discrete torus $\mathbb{Z}_{40}^2$ (OEIS [A400437](https://oeis.org/A400437)) is **$a(40) = 32$**.

Previously published lower bounds were $a(40) \ge 27$ (OEIS A400437) and $a(40) \ge 30$ (Zenodo `25098600`), with no published upper bound $\le 33$ or lower bound $\ge 32$.

---

## 1. Lower Bound ($a(40) \ge 32$)

Two affinely inequivalent maximal 32-point subsets of $\mathbb{Z}_{40}^2$ are archived in `../../witnesses/`:

| Witness | File | Size | Mod-5 profile | Central inversions |
| --- | --- | ---: | --- | --- |
| Free | `torus_no3collinear_n40_free_32.json` | `32` | `16` doubles, `9` empties | None (`0`) |
| Structured | `torus_no3collinear_n40_structured_32.json` | `32` | `16` doubles, `9` empties | Unique `(25, 0)` |

Because central-inversion count is invariant under $\mathrm{AGL}(2, \mathbb{Z}_{40})$, the two sets lie in distinct affine orbits. Both are verified by `python3 verify_all.py` over all $72 \times 40 = 2{,}880$ primitive cyclic lines of $\mathbb{Z}_{40}^2$.

---

## 2. Upper Bound ($a(40) \le 32$)

By the Chinese Remainder Theorem, $\mathbb{Z}_{40}^2 \cong \mathbb{Z}_5^2 \times \mathbb{Z}_8^2$, and primitive cyclic lines in $\mathbb{Z}_{40}^2$ are products $L_5 \times L_8$ of a line in $\mathrm{AG}(2, 5)$ and a primitive line in $\mathbb{Z}_8^2$.

1. **Line capacity in $\mathbb{Z}_8^2$:** Exhaustive enumeration gives rooted arc counts for $k = 1 \dots 9$:
   $$1,\; 63,\; 1{,}719,\; 23{,}097,\; 139{,}500,\; 310{,}764,\; 141{,}120,\; 26{,}304,\; 0.$$
   Hence every line $L \subset \mathrm{AG}(2, 5)$ has multiplicity sum $w(L) = \sum_{p \in L} m(p) \le 8$. Summing over the 6 lines through any site $p \in \mathbb{Z}_5^2$ yields $N + 5m(p) \le 48$, so at $N = 33$ every site has $m(p) \le 3$.
2. **Exact $\mathrm{AGL}(2, 5)$ orbit enumeration (`plane.cpp`):** Enumerating all labeled multiplicity boards $m: \mathbb{Z}_5^2 \to \{0,1,2,3\}$ with $\sum m(p) = 33$ and $w(L) \le 8$ and applying Burnside's lemma over all $12{,}000$ elements ($29$ conjugacy classes) of $\mathrm{AGL}(2, 5)$ partitions all $99{,}208{,}000$ labeled boards into **$8{,}487$** orbits:
   - **$1{,}964$** triple-site orbits ($\max m = 3$, $23{,}317{,}000$ labeled boards) — excluded in `19.1 s` (`0` lifts).
   - **$6{,}523$** multiplicity-$\le 2$ orbits ($\max m \le 2$, $75{,}891{,}000$ labeled boards, listed in `boards`).
3. **Exhaustive half-board MITM exclusion (`mitm.cpp`, `core.h`, `fastpart.h`):**
   - All `6,523 / 6,523` multiplicity-$\le 2$ orbits were excluded with `-UNDEBUG` across `11` workers in **`10.42` wall minutes** (`1.903` worker-hours): `3,818,936,807` half-board representatives `X` (matching Burnside counts on all `6,523` boards), `12,503` Exact calls across `800` boards, `0` passing `mod4`, `0` high-bit DFS nodes, **`0` lifts**.
   - Every one of the `6,523` boards was independently double-checked via a second traversal (`5,755` via inverted-bitset `(A, B)` + GF(2) parity and `768` at `dim 16..21` via balanced `AD/BC` MITM), agreeing on all `800 / 800` Exact-positive board IDs with `0` lifts.
   - Independent Z3 SMT checks (zero shared C++ code) confirmed `634 / 634` Exact-stage instances UNSAT across `17` boards spanning all `min_w = 1..5` classes and `41 / 41` SAT on positive controls.

---

## Reproducing

```sh
# Compile the clean-room AGL(2, 5) Burnside orbit enumerator
c++ -std=c++17 -O3 -UNDEBUG plane.cpp -o plane

# Compile the half-board MITM solver and verify any board ID in 1..6523 (e.g. boards 1..5)
c++ -std=c++17 -O3 -UNDEBUG mitm.cpp -o mitm
./mitm 1 2 3 4 5
```
