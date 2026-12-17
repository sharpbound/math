# Exact Closure Proof: P(7, 11) = 8

This directory contains three independent, self-contained exhaustive verifiers (`audit.py`, `simple.c`, and `exact.c`) proving that no permutation code of length `7` and minimum Kendall-tau distance `11` has size `9`. Combined with the existing 8-codeword construction, this establishes:

$$P(7, 11) = 8$$

closing the published interval `8 <= P(7, 11) <= 10` (Farzad Parvaresh, Reza Sobhani, Alireza Abdollahi, Javad Bagherian, Fatemeh Jafari, and Maryam Khatami, *IEEE Trans. Inf. Theory* **71(6)**, June 2025, pp. 4156–4166, DOI `10.1109/TIT.2025.3561119`, `arXiv:2406.06029`).

## Proof Outline & Verified Counts

1. **Inversion-parity pigeonhole & left-composition (`audit.py`, `simple.c`):** Any 9-clique `C` in the Kendall-tau distance-`>= 11` graph on `S_7` contains at least `ceil(9/2) = 5` codewords of the same inversion parity. Applying the left-composition isometry `p -> c_0^{-1} o p` for a majority-class element `c_0` fixes the identity `id` and maps those `>= 5` elements into an **even 5-clique** containing `id` (`|N(id) cap A_7| = 1,114`). Every unreduced even 5-clique containing `id` is enumerated (`5,870,777` total), and its full common neighborhood across **both** parities (`|N(id)| = 2,520`) is checked exhaustively for any 4-clique extension — yielding **0** 9-cliques.
2. **Edge-orbit symmetry reduction (`exact.c`):** Independently exploits the 4-element edge-orbit symmetry `{p, rho o p o rho, (rho o p o rho)^{-1}, p^{-1}}` (`rho = [6,5,4,3,2,1,0]`) to canonicalize the minimum edge of the even 5-clique, enumerating `643,021` canonical 5-cliques across `304` root edges (`counts: 304 19713 147240 643021 104952 139 0`) and confirming `0` 9-cliques in **~0.1s**.

## Reproducing the Proof

```bash
# 1. Standalone C verifiers (run anywhere, single-threaded)
cc -std=c17 -O3 -march=native simple.c -o simple && ./simple          # ~0.7s, 5,870,777 even 5-cliques -> depth 8 = 0
cc -std=c17 -O3 -march=native exact.c -o exact && ./exact 0 1         # ~0.1s, 304 roots / 643,021 canonical 5-cliques -> 0

#    so relative path 'data/kendall_n7_d11_m8.json' resolves cleanly)
python3 -I -O /path/to/audit.py                                        # ~13s -> "No 9-clique; P(7,11)=8"
```

## SHA-256 Checksums

- `audit.py`: `6b855901cb98ed701b3fcb650e0cce233269c7a1fc19056c2af6ec0b6bb6bdaa`
- `simple.c`: `00115efbe9ddcaa67750c74114e2ba1553d96ee977d1a5bb6932ecfe67618d75`
- `exact.c`: `17fc6af6dc94377e79dff9e5c7295550b0488ed9797944c4906827a39ec2455c`
- `audit.log`: `10b973e39ee580c76be8ff6f1c75297c5b89103d9b6150ffed2f217661fdf468`
- `simple.log`: `1c40cec919e2bb4f856ed220aa40b4f606f7d1763c2967ef1ff853bd11a3d913`
- `full.log`: `09500657ef276fd26dae9d3596647f68625b4d965399f3053b5b03d62ac53107`
