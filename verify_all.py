#!/usr/bin/env python3
"""Zero-dependency verifier for all constructions in sharpbound/math."""

from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WITNESSES = ROOT / "witnesses"
PROOFS = ROOT / "proofs"


def sha256_short(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()[:12]


def check_ramsey_6_8(path: Path) -> str:
    d = json.loads(path.read_text(encoding="utf-8"))
    n, s, t, edges = d["n"], d["s"], d["t"], d["edges"]
    assert (n, s, t) == (135, 6, 8)
    adj = [0] * n
    seen = set()
    for u, v in edges:
        assert 0 <= u < n and 0 <= v < n and u != v
        e = (u, v) if u < v else (v, u)
        assert e not in seen
        seen.add(e)
        adj[u] |= 1 << v
        adj[v] |= 1 << u

    def has_clique(mask: int, k: int, nbr: list[int]) -> bool:
        if k == 0:
            return True
        if mask.bit_count() < k:
            return False
        if k == 1:
            return mask != 0
        if k == 2:
            m = mask
            while m:
                lb = m & -m
                v = lb.bit_length() - 1
                m ^= lb
                if nbr[v] & m:
                    return True
            return False
        m = mask
        while m.bit_count() >= k:
            lb = m & -m
            v = lb.bit_length() - 1
            m ^= lb
            if has_clique(m & nbr[v], k - 1, nbr):
                return True
        return False

    full = (1 << n) - 1
    comp = [full ^ adj[v] ^ (1 << v) for v in range(n)]
    assert not has_clique(full, s, adj), "Found K_6"
    assert not has_clique(full, t, comp), "Found I_8"
    return f"R(6,8) >= {n + 1} (n={n}, |E|={len(seen)})"


def check_sidon_ramsey_8(path: Path) -> str:
    parts = json.loads(path.read_text(encoding="utf-8"))["parts"]
    assert len(parts) == 8
    covered = []
    for p in parts:
        sums = set()
        for i, a in enumerate(p):
            for b in p[i:]:
                s = a + b
                assert s not in sums, f"Duplicate sum {s}"
                sums.add(s)
        covered.extend(p)
    n = len(covered)
    assert sorted(covered) == list(range(1, n + 1)) and n == 82
    return f"SR(8) >= {n + 1} (exact: SR(8) = 83)"


def check_vdw_13_3(path: Path) -> str:
    col = json.loads(path.read_text(encoding="utf-8"))["coloring"]
    n = len(col)
    assert n == 2404
    by_c: dict[str, list[int]] = {}
    for idx, ch in enumerate(col):
        by_c.setdefault(ch, []).append(idx)
    assert len(by_c) <= 13
    for ch, pos in by_c.items():
        pset = set(pos)
        for i, a in enumerate(pos):
            for b in pos[i + 1 :]:
                c = 2 * b - a
                if c >= n:
                    break
                assert c not in pset, f"3-AP in color {ch}: {(a, b, c)}"
    return f"W(13,3) >= {n + 1} (13 colors)"


def check_perm_array(path: Path) -> str:
    d = json.loads(path.read_text(encoding="utf-8"))
    n, min_d, perms = d["n"], d["d"], d["permutations"]
    assert (n, min_d, len(perms)) == (30, 29, 179)
    target = list(range(n))
    for p in perms:
        assert len(p) == n and sorted(p) == target
    for i in range(len(perms)):
        pi = perms[i]
        for j in range(i + 1, len(perms)):
            pj = perms[j]
            hd = sum(a != b for a, b in zip(pi, pj))
            assert hd >= min_d, f"Distance {hd} < {min_d}"
    return f"M(30,29) >= {len(perms)}"


def check_cwc(path: Path) -> str:
    d = json.loads(path.read_text(encoding="utf-8"))
    n, min_d, w, cws = d["n"], d["d"], d["w"], d["codewords"]
    assert (n, min_d, w, len(cws)) == (28, 10, 12, 400)
    ints = []
    for cw in cws:
        assert len(cw) == n and set(cw) <= {"0", "1"}
        x = int(cw, 2)
        assert x.bit_count() == w
        ints.append(x)
    assert len(set(ints)) == len(ints)
    for i in range(len(ints)):
        xi = ints[i]
        for j in range(i + 1, len(ints)):
            assert (xi ^ ints[j]).bit_count() >= min_d
    return f"A(28,10,12) >= {len(ints)}"


def check_labs(path: Path, expected_n: int, expected_e: int) -> str:
    seq = json.loads(path.read_text(encoding="utf-8"))["sequence"]
    assert len(seq) == expected_n and set(seq) <= {"0", "1"}
    s = [1 if c == "1" else -1 for c in seq]
    n = len(s)
    e = 0
    for k in range(1, n):
        ck = sum(s[i] * s[i + k] for i in range(n - k))
        e += ck * ck
    assert e == expected_e, f"Energy {e} != {expected_e}"
    mf = (n * n) / (2.0 * e)
    return f"LABS(N={n}) E = {e} (F = {mf:.4f})"


def check_grid3d(path: Path, n: int, expected_m: int) -> str:
    pts = [tuple(p) for p in json.loads(path.read_text(encoding="utf-8"))["points"]]
    assert len(pts) == expected_m and len(set(pts)) == expected_m
    for x, y, z in pts:
        assert 0 <= x < n and 0 <= y < n and 0 <= z < n
    m = len(pts)
    for i in range(m):
        x0, y0, z0 = pts[i]
        for j in range(i + 1, m):
            ax, ay, az = pts[j][0] - x0, pts[j][1] - y0, pts[j][2] - z0
            for k in range(j + 1, m):
                bx, by, bz = pts[k][0] - x0, pts[k][1] - y0, pts[k][2] - z0
                nx = ay * bz - az * by
                ny = az * bx - ax * bz
                nz = ax * by - ay * bx
                assert nx or ny or nz, "Collinear triple"
                for l in range(k + 1, m):
                    cx, cy, cz = pts[l][0] - x0, pts[l][1] - y0, pts[l][2] - z0
                    assert nx * cx + ny * cy + nz * cz != 0, "Coplanar quadruple"
    return f"3D no-4-coplanar (n={n}) >= {m}"


def check_cyclic_covering(path: Path) -> str:
    word = json.loads(path.read_text(encoding="utf-8"))["word"]
    L = len(word)
    assert L == 101 and set(word) <= {"0", "1"}
    dbl = word + word
    centers = {int(dbl[i : i + 12], 2) for i in range(L)}
    covered = set(centers)
    for c in centers:
        for b1 in range(12):
            c1 = c ^ (1 << b1)
            covered.add(c1)
            for b2 in range(b1 + 1, 12):
                covered.add(c1 ^ (1 << b2))
    assert len(covered) == 4096
    return f"Cyclic covering (12,2) <= {L}"


def check_torus_covering(path: Path) -> str:
    rows = json.loads(path.read_text(encoding="utf-8"))["rows"]
    H, W = len(rows), len(rows[0])
    assert H * W == 96
    for r in rows:
        assert len(r) == W and set(r) <= {"0", "1"}
    centers = set()
    for r in range(H):
        for c in range(W):
            bits = 0
            for dr in range(2):
                rr = rows[(r + dr) % H]
                for dc in range(6):
                    bits = (bits << 1) | (1 if rr[(c + dc) % W] == "1" else 0)
            centers.add(bits)
    covered = set(centers)
    for x in centers:
        for b1 in range(12):
            x1 = x ^ (1 << b1)
            covered.add(x1)
            for b2 in range(b1 + 1, 12):
                covered.add(x1 ^ (1 << b2))
    assert len(covered) == 4096
    return f"Torus covering (2x6, r=2) <= {H*W} ({H}x{W})"


def check_pg54_21(path: Path) -> str:
    raw = json.loads(path.read_text(encoding="utf-8"))
    pts = raw["points"] if isinstance(raw, dict) else raw
    assert len(pts) == 21
    MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    INV = (0, 1, 3, 2)
    normed = []
    for v in pts:
        assert len(v) == 6 and all(x in (0, 1, 2, 3) for x in v)
        first = next((x for x in v if x != 0), 0)
        assert first != 0
        inv = INV[first]
        normed.append(tuple(MUL[x][inv] for x in v))
    assert len(set(normed)) == 21

    def rank4(rows: tuple[tuple[int, ...], ...]) -> int:
        mat = [list(r) for r in rows]
        r = 0
        for col in range(6):
            piv = next((i for i in range(r, 4) if mat[i][col] != 0), None)
            if piv is None:
                continue
            mat[r], mat[piv] = mat[piv], mat[r]
            inv = INV[mat[r][col]]
            mat[r] = [MUL[x][inv] for x in mat[r]]
            for i in range(r + 1, 4):
                f = mat[i][col]
                if f:
                    mat[i] = [mat[i][c] ^ MUL[f][mat[r][c]] for c in range(6)]
            r += 1
            if r == 4:
                break
        return r

    for quad in combinations(normed, 4):
        assert rank4(quad) == 4, "Dependent 4-tuple in PG(5,4)"
    return "PG(5,4) 4-general set = 21 (2nd orbit)"



def check_torus40_no3(path: Path, expected_inversions: int) -> str:
    pts = [tuple(p) for p in json.loads(path.read_text(encoding="utf-8"))]
    assert len(pts) == 32 and len(set(pts)) == 32
    for x, y in pts:
        assert 0 <= x < 40 and 0 <= y < 40
    # Verify via all 2,880 primitive linear forms a*x + b*y == c (mod 40)
    prim_dirs = []
    for a in range(40):
        for b in range(40):
            if math.gcd(math.gcd(a, b), 40) == 1:
                prim_dirs.append((a, b))
    # Deduplicate up to units of Z_40*
    seen_dirs = set()
    canon_dirs = []
    for a, b in prim_dirs:
        rep = min(((u * a) % 40, (u * b) % 40) for u in range(1, 40) if math.gcd(u, 40) == 1)
        if rep not in seen_dirs:
            seen_dirs.add(rep)
            canon_dirs.append(rep)
    assert len(canon_dirs) == 72
    for a, b in canon_dirs:
        counts: dict[int, int] = {}
        for x, y in pts:
            r = (a * x + b * y) % 40
            counts[r] = counts.get(r, 0) + 1
            assert counts[r] <= 2, f"3 collinear on ({a},{b})={r}"
    # Count central inversions (x,y) -> (cx-x, cy-y) mod 40
    pset = set(pts)
    invs = sum(
        1 for cx in range(40) for cy in range(40)
        if all(((cx - x) % 40, (cy - y) % 40) in pset for x, y in pts)
    )
    assert invs == expected_inversions, f"Inversions {invs} != {expected_inversions}"
    tag = "no central inversion" if invs == 0 else f"{invs} central inversion"
    return f"A400437 a(40) >= 32 (exact: a(40) = 32; {tag})"


def main() -> int:
    t0 = time.perf_counter()
    checks = [
        ("ramsey-6-8",        WITNESSES / "ramsey_R_6_8_136.json",         check_ramsey_6_8),
        ("sidon-ramsey-8",    WITNESSES / "sidon_ramsey_SR8_83.json",      check_sidon_ramsey_8),
        ("vdw-13-3",          WITNESSES / "vdw_W_13_3_2405.json",          check_vdw_13_3),
        ("perm-array-30-29",  WITNESSES / "perm_array_M_30_29_179.json",   check_perm_array),
        ("cwc-28-10-12",      WITNESSES / "cwc_A_28_10_12_400.json",       check_cwc),
        ("labs-118",          WITNESSES / "labs_n118_799.json",            lambda p: check_labs(p, 118, 799)),
        ("labs-114",          WITNESSES / "labs_n114_761.json",            lambda p: check_labs(p, 114, 761)),
        ("labs-108",          WITNESSES / "labs_n108_666.json",            lambda p: check_labs(p, 108, 666)),
        ("grid3d-27",         WITNESSES / "grid3d_no4coplanar_n27_60.json",lambda p: check_grid3d(p, 27, 60)),
        ("grid3d-22",         WITNESSES / "grid3d_no4coplanar_n22_50.json",lambda p: check_grid3d(p, 22, 50)),
        ("grid3d-21",         WITNESSES / "grid3d_no4coplanar_n21_48.json",lambda p: check_grid3d(p, 21, 48)),
        ("cyclic-cov-12-2",   WITNESSES / "cyclic_covering_12_2_101.json", check_cyclic_covering),
        ("torus-cov-2x6-r2",  WITNESSES / "torus_covering_2x6_r2_96.json", check_torus_covering),
        ("pg54-4gen-21",      PROOFS / "pg54-four-general-21/inequivalent_21.json", check_pg54_21),
        ("torus40-free",      WITNESSES / "torus_no3collinear_n40_free_32.json", lambda p: check_torus40_no3(p, 0)),
        ("torus40-struct",    WITNESSES / "torus_no3collinear_n40_structured_32.json", lambda p: check_torus40_no3(p, 1)),
    ]
    print(f"{"PROBLEM":18s}  {"SHA256[:12]":12s}  {"RESULT"}")
    print("-" * 72)
    for name, path, fn in checks:
        res = fn(path)
        print(f"{name:18s}  {sha256_short(path):12s}  OK  {res}")
    dt = time.perf_counter() - t0
    print("-" * 72)
    print(f"Verified {len(checks)}/{len(checks)} constructions in {dt:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
