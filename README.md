# math

Verified explicit constructions and standalone exhaustive proofs in extremal combinatorics, Ramsey theory, coding theory, and sequence design.

Every construction in `witnesses/` is verified from first principles by a single zero-dependency Python script:

```sh
python3 verify_all.py
```

---

## Exact Computational Resolutions

| Problem | Previous Bounds | Exact Value | Proof Artifact | Primary Reference |
| --- | --- | --- | --- | --- |
| Discrete torus no-three-in-line $a(40)$ (OEIS [A400437](https://oeis.org/A400437)) | $a(40) \ge 30$ *(OEIS $\ge 27$, Zenodo `25098600` $\ge 30$)* | **$32$** | [`proofs/torus-no3collinear-n40/`](proofs/torus-no3collinear-n40/) (`mitm.cpp`, `plane.cpp`, `6,523`-orbit manifest; 2 inequivalent 32-point witnesses) | OEIS [`A400437`](https://oeis.org/A400437); Zenodo `25098600` |
| Sidon–Ramsey $SR(8)$ | $82 \le SR(8) \le 86$ | **$83$** | [`proofs/sidon-ramsey-sr8/`](proofs/sidon-ramsey-sr8/) (`audit.c`, 157 lines, ~133 s) | Roldán-Pensado, Raggi & Garibay, [`arXiv:2611.41715`](https://arxiv.org/abs/2611.41715); Espinosa-García & Pellicer (2025) |
| Kendall-$\tau$ permutation code $P(7, 11)$ | $8 \le P(7, 11) \le 9$ | **$8$** | [`proofs/kendall-p-7-11/`](proofs/kendall-p-7-11/) (`audit.py` ~14 s; `exact.c` 0.10 s) | Parvaresh, Sobhani, Abdollahi, Bagherian, Jafari & Khatami, *IEEE Trans. Inf. Theory* 71(6), 2025, [`arXiv:2406.06029`](https://arxiv.org/abs/2406.06029) |
| Four-general sets $M_3(5, 4)$ in $\mathrm{PG}(5, 4)$ *(independent verification + 2nd orbit)* | $21 \le M_3(5, 4) \le 30$ *(prior art: Feulner 2012/2014)* | **$21$** | [`proofs/pg54-four-general-21/`](proofs/pg54-four-general-21/) (`audit.c`, 213 lines, ~18 s; `inequivalent_21.json`) | Priority: Feulner, *DCC* 70(1–2), 2012/2014, Thm. 3, [`10.1007/s10623-012-9700-8`](https://doi.org/10.1007/s10623-012-9700-8). Second $\mathrm{P\Gamma L}(6, 4)$-inequivalent 21-set ($|\mathrm{Aut}_{\mathrm{PGL}}|=9$) refutes [`arXiv:2610.03272v1`](https://arxiv.org/abs/2610.03272v1) §8 |

---

## Constructive Bound Improvements

| Problem | Previous | Verified | Delta | Witness (`SHA-256[:12]`) | Reference |
| --- | ---: | ---: | ---: | --- | --- |
| Discrete torus no-3-in-line $\mathbb{Z}_{40}^2$ *(free)* | `30` | **`32`** | `+2` | [`torus_no3collinear_n40_free_32.json`](witnesses/torus_no3collinear_n40_free_32.json) (`30a9ccc4e945`) | OEIS [`A400437`](https://oeis.org/A400437) *(exact: `32`)* |
| Discrete torus no-3-in-line $\mathbb{Z}_{40}^2$ *(structured)* | `30` | **`32`** | `+2` | [`torus_no3collinear_n40_structured_32.json`](witnesses/torus_no3collinear_n40_structured_32.json) (`6ee8ca22a90c`) | OEIS [`A400437`](https://oeis.org/A400437) *(2nd affine orbit)* |
| Classical Ramsey $R(6, 8)$ | `135` | **`136`** | `+1` | [`ramsey_R_6_8_136.json`](witnesses/ramsey_R_6_8_136.json) (`e8757e694f15`) | Cremer, [`arXiv:2610.12122`](https://arxiv.org/abs/2610.12122) *(CC BY 4.0 adaptation)* |
| Sidon–Ramsey $SR(8)$ | `82` | **`83`** | `+1` | [`sidon_ramsey_SR8_83.json`](witnesses/sidon_ramsey_SR8_83.json) (`c182f84261ca`) | Roldán-Pensado et al., [`arXiv:2611.41715`](https://arxiv.org/abs/2611.41715) |
| Van der Waerden $W(13, 3)$ | `2390` | **`2405`** | `+15` | [`vdw_W_13_3_2405.json`](witnesses/vdw_W_13_3_2405.json) (`7d719f55107c`) | Roldán-Pensado et al., [`arXiv:2611.41715`](https://arxiv.org/abs/2611.41715) |
| Permutation array $M(30, 29)$ | `176` | **`179`** | `+3` | [`perm_array_M_30_29_179.json`](witnesses/perm_array_M_30_29_179.json) (`3539eb426e6d`) | Bereg, Miah & Islam, [`arXiv:2612.06826`](https://arxiv.org/abs/2612.06826) |
| Constant-weight code $A(28, 10, 12)$ | `392` | **`400`** | `+8` | [`cwc_A_28_10_12_400.json`](witnesses/cwc_A_28_10_12_400.json) (`8d30300b6ee5`) | Dzoba, [`arXiv:2610.24025`](https://arxiv.org/abs/2610.24025) *(paper baseline `390`)* |
| LABS sidelobe energy ($N = 118$) | `807` | **`799`** | `-8` | [`labs_n118_799.json`](witnesses/labs_n118_799.json) (`208a6f25c735`) | Zhang et al., [`arXiv:2504.00987v2`](https://arxiv.org/abs/2504.00987v2) *(CC BY 4.0)* |
| LABS sidelobe energy ($N = 114$) | `777` | **`761`** | `-16` | [`labs_n114_761.json`](witnesses/labs_n114_761.json) (`39d810ad47c6`) | Zhang et al., [`arXiv:2504.00987v2`](https://arxiv.org/abs/2504.00987v2) |
| LABS sidelobe energy ($N = 108$) | `670` | **`666`** | `-4` | [`labs_n108_666.json`](witnesses/labs_n108_666.json) (`83e0a9768547`) | Zhang et al., [`arXiv:2504.00987v2`](https://arxiv.org/abs/2504.00987v2) *(CC BY 4.0)* |
| 3D no-four-coplanar grid ($n = 27$) | `56` | **`60`** | `+4` | [`grid3d_no4coplanar_n27_60.json`](witnesses/grid3d_no4coplanar_n27_60.json) (`7578d2359b39`) | Kudriashov, [`arXiv:2609.25133`](https://arxiv.org/abs/2609.25133) |
| 3D no-four-coplanar grid ($n = 22$) | `49` | **`50`** | `+1` | [`grid3d_no4coplanar_n22_50.json`](witnesses/grid3d_no4coplanar_n22_50.json) (`6564dbb69654`) | Kudriashov, [`arXiv:2609.25133`](https://arxiv.org/abs/2609.25133) |
| 3D no-four-coplanar grid ($n = 21$) | `47` | **`48`** | `+1` | [`grid3d_no4coplanar_n21_48.json`](witnesses/grid3d_no4coplanar_n21_48.json) (`abb9e6af604a`) | Kudriashov, [`arXiv:2609.25133`](https://arxiv.org/abs/2609.25133) |
| Binary cyclic covering sequence $(12, 2)$ | `127` | **`101`** | `-26` | [`cyclic_covering_12_2_101.json`](witnesses/cyclic_covering_12_2_101.json) (`dfe9ec85f923`) | Rosin, [`arXiv:2505.23881`](https://arxiv.org/abs/2505.23881) |
| Binary torus window covering $(2 \times 6, r = 2)$ | `156` | **`96`** | `-60` | [`torus_covering_2x6_r2_96.json`](witnesses/torus_covering_2x6_r2_96.json) (`63630610396b`) | Chee, Etzion, Ta & Vu, [`arXiv:2502.08424`](https://arxiv.org/abs/2502.08424) |

---

## Reproducing the Exhaustive Upper-Bound Proofs

```sh
# OEIS A400437 a(40) <= 32 (half-board MITM over 6,523 AGL(2,5) orbits)
cd proofs/torus-no3collinear-n40 && c++ -std=c++17 -O3 -UNDEBUG mitm.cpp -o mitm && ./mitm 1 2 3

# SR(8) <= 83 (~133 s single-threaded)
cd proofs/sidon-ramsey-sr8 && clang -std=c17 -O3 -march=native audit.c -o audit && ./audit 240

# P(7, 11) <= 8 (0.10 s in C17, or ~14 s in Python 3.10+)
cd proofs/kendall-p-7-11 && clang -std=c17 -O3 -march=native exact.c -o exact && ./exact 0 1

# M_3(5, 4) <= 21 (~18 s single-threaded, independent verification of Feulner 2012/2014)
cd proofs/pg54-four-general-21 && clang -std=c17 -O3 -march=native audit.c -o audit && ./audit
```

---

## Provenance & License

- Verification code and proof programs: **MIT**.
- Witness data: **CC BY 4.0**.
  - `ramsey_R_6_8_136.json` retains the 101-vertex Paley core of Cremer's $n = 134$ graph (`arXiv:2610.12122`, CC BY 4.0).
  - `labs_n118_799.json` and `labs_n108_666.json` are exact 1-bit prefix deletions of Zhang et al.'s $N = 119$ ($E = 787$) and $N = 109$ ($E = 658$) sequences (`arXiv:2504.00987v2`, CC BY 4.0).
