"""Spin-two square-lattice AKLT spectral gap: certified rational enclosure.

Builds on PR #300677 (treybeathard-jpg, Apache-2.0), retaining its core sphere
integration, local ring check, Bareiss PSD test, and history/box builders while
upgrading the quantum star bound, local deletion patches, directional terminal
estimates, memory-10 return-mass transfer, multiscale recursion, and upper
trail enumeration.
"""

import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, pairwise, product
from math import ceil, comb, factorial, floor, gcd, lcm

import numpy as np


def mirror(pattern):
    exit_id, status, ring, tip = pattern
    return (
        (4 - exit_id) % 8,
        tuple(status[(4 - i) % 8] for i in range(8)),
        tuple(ring[(3 - i) % 8] for i in range(8)),
        tuple(tip[(4 - i) % 8] for i in range(8)),
    )


def patterns():
    # Status 0: absent; 1: sphere; 2: mixture. Masks on axial sites
    # keep backward ring bond (1), forward ring bond (2), tip (4).
    # East/north/west must also keep the center if present. South cannot.
    possible = (0, 1, 2, 4, 7)
    answer = set()
    for east, north, west, south in product(possible, possible, possible, (0, 3, 5, 6)):
        live = [east, 0, north, 0, west, 0, south, 0]
        tip = tuple(int(bool(r & 4)) for r in live)
        fixed = [0 if r == 0 else 1 if r == 7 else 2 for r in live]
        # Corners can keep up to two ring bonds in the mixed case.
        # Use both field variables even if some slots are actually missing.
        choices = []
        for i in (1, 3, 5, 7):
            a, b = live[i - 1], live[(i + 1) % 8]
            pair = (int(bool(a & 2)), int(bool(b & 1)))
            opts = [(0, 0, 0)]
            if any(pair):
                opts.append((2, *pair))
                if (not a or pair[0]) and (not b or pair[1]):
                    opts.append((1, *pair))
            choices.append(opts)
        for decisions in product(*choices):
            kinds = fixed[::]
            links = [0] * 8
            for i, (s, a, b) in zip((1, 3, 5, 7), decisions):
                kinds[i] = s
                links[i - 1], links[i] = a, b
            if not (links[5] or links[6] or tip[6]):
                kinds[6] = 0
            for j in (0, 2, 4):
                if kinds[j]:
                    rec = (j, tuple(kinds), tuple(links), tip)
                    answer.add(min(rec, mirror(rec)))
    assert len(answer) == 7962 and sum(p[0] == 2 for p in answer) == 2696
    return sorted(answer)


@lru_cache(None)
def sphere(status, z, u, v):
    # 1, z, x+iy, x-iy. Uniform sphere, possibly mixed with a mass at zero.
    if u != v or z % 2:
        return F(0)
    if z == u == 0:
        return F(1)
    assert status in (1, 2) and z + u + v <= 4
    return (1 if status == 1 else F(3, 5)) * sum(
        F((-1) ** i * comb(u, i), z + 2 * i + 1) for i in range(u + 1)
    )


conj = (0, 1, 3, 2)
denom = (1, 1, 2, 2)


def incoming(status, left, right, center, external, amp):
    prodlist = [
        [(0, F(1)), (1, (1 - 2 * a) * amp)] if a == b else [(2 if a else 3, amp)]
        for a, b in external
    ]
    result = F(0)
    for terms in product(*prodlist):
        d = [conj[left], right, center]
        val = F(1, denom[left])
        for x, weight in terms:
            d.append(x)
            val *= weight
        result += val * sphere(status, d.count(1), d.count(2), d.count(3))
    return result


def terminal_site(status, left, right, a, b, sign):
    # An integrated degree-one corner has a single effective field.
    r = sign * F(1, 2 if status == 1 else 3)
    if left == right == 0:
        return F(int(a == b))
    d = conj[left] if left else right
    if d == 1:
        return (1 - 2 * a) * r * int(a == b)
    return 2 * r * int((a, b) == ((0, 1) if d == 2 else (1, 0))) / denom[left]


@lru_cache(None)
def factor(status, dl, dr, axial, center, tip, sign, reduce):
    # dl and dr are presence flags for the previous and next ring bonds.
    leaf = bool(status and not axial and dl + dr == 1 and reduce)
    count = tip if axial else (1 if leaf else 2) if status else 0
    basis = list(product((0, 1), repeat=count))
    if count == 2 and status == 1:
        basis.remove((1, 0))
    dim = len(basis)
    vals = []
    for h in range(4 if center else 1):
        for a, b in product(basis, repeat=2):
            for l, r in product(range(1 + 3 * dl), range(1 + 3 * dr)):
                if leaf:
                    val = terminal_site(status, l, r, a[0], b[0], sign)
                else:
                    amp = sign * (F(3, 5) if tip else 1)
                    val = incoming(status, l, r, h, zip(a, b), amp)
                vals.append(val)
    scale = lcm(*(v.denominator for v in vals))
    scaled = [scale * x for x in vals]
    assert all(v.denominator == 1 and abs(v) <= 200 for v in scaled)
    arr = np.array([int(v) for v in scaled], dtype=np.int64)
    return (
        tuple(sum(a) for a in basis),
        count,
        arr.reshape((-1, dim * dim, 1 + 3 * dl, 1 + 3 * dr)),
    )


@lru_cache(None)
def block_indices(rows):
    # Enumerate principal representatives with floor(n/2) down spins.
    dims = [len(x) for x in rows]
    n = sum(max(x) for x in rows)
    reps = [
        z
        for z in product(*[range(d) for d in dims])
        if sum(row[i] for row, i in zip(rows, z)) == n // 2
    ]
    t = np.array(reps, dtype=np.int32).T

    def encode(lo, hi):
        code = np.zeros((len(reps), len(reps)), np.int32)
        cap = 1
        for k in range(lo, hi):
            code = code * (dims[k] ** 2) + t[k, :, None] * dims[k] + t[k, None, :]
            cap *= dims[k] ** 2
        assert cap < 2**31
        return code.ravel()

    return encode(0, 4), encode(4, 8), len(reps)


def peak(x):
    return int(np.max(np.abs(x)))


def chain(A, B):
    assert A.shape[-1] == B.shape[-2]
    assert peak(A) * peak(B) * A.shape[-1] < 2**63
    return (A[:, None] @ B[None, :]).reshape(-1, A.shape[-2], B.shape[-1])


def integral(pat, inversions, reduce):
    out, status, links, tips = pat
    pieces = []
    for i, a in enumerate(status):
        pieces.append(
            factor(
                a,
                links[i - 1],
                links[i],
                i % 2 == 0,
                bool(a and i in (0, 2, 4)),
                tips[i],
                -1 if inversions >> i & 1 else 1,
                reduce,
            )
        )
    assert sum(item[1] for item in pieces) <= 11
    ix, iy, d = block_indices(tuple(item[0] for item in pieces))
    t = [item[2] for item in pieces]
    # 30*denominator times the scalar H1 polynomial before clearing local denominators.
    pp, qq = (961, 1000) if out == 2 else (187, 200)
    terms = [((0, 0, 0), 30 * (qq - pp))]
    for i, j in ((0, 2), (0, 4), (2, 4)):
        if not (status[i] and status[j]):
            continue
        wt = 5 * qq - (0 if out in (i, j) else 3 * pp)
        for c in (1, 2, 3):
            h = [0, 0, 0]
            h[i // 2], h[j // 2] = c, conj[c]
            terms.append((tuple(h), wt * (2 // denom[c])))
    # Four two-site products. Center weight can be collected on the left before joining.
    pairs = [[chain(m, t[i + 1][0]) for m in t[i]] for i in range(0, 8, 2)]
    ls = {}
    upper = {}
    for (a, b, c), w in terms:
        left = chain(pairs[0][a], pairs[1][b])
        upper[c] = upper.get(c, 0) + peak(left) * w
        assert upper[c] < 2**63
        if c not in ls:
            ls[c] = left * w
        else:
            ls[c] += left * w
    parts = []
    mag = 0
    for c, m in ls.items():
        right = chain(pairs[2][c], pairs[3][0])
        left = m.reshape(len(m), -1)
        right = right.transpose(0, 2, 1).reshape(len(right), -1)
        assert left.shape[1] == right.shape[1]
        mag += peak(left) * peak(right) * left.shape[1]
        parts.append((left, right))
    assert mag < 2**63
    result = np.zeros((d * d,), dtype=np.int64)
    for left, right in parts:
        for k in range(0, len(ix), 32768):
            sl = slice(k, k + 32768)
            result[sl] += (left[ix[sl]] * right[iy[sl]]).sum(axis=1)
    result = result.reshape(d, d)
    assert (result == result.T).all()
    return result


def positive(matrix):
    # An approximate inverse factor proposes the basis only.
    d = len(matrix)
    h = peak(matrix)
    assert h > 0
    scale = h // (1 << 30) + 1
    q, r = np.divmod(matrix, scale)
    a = (q + (2 * r > scale)).astype(np.int64)
    assert peak(a) <= 1 << 30
    if d == 1:
        assert matrix[0, 0] > 0
        return True
    mat = matrix.astype(float) / h
    try:
        trial = np.linalg.inv(np.linalg.cholesky(mat)).T
    except np.linalg.LinAlgError:
        return False
    if not np.isfinite(trial).all():
        return False
    t = np.rint(trial * (56000 / np.abs(trial).sum(axis=0).max())).astype(np.int64)
    assert t.min() >= -60000 and t.max() <= 60000
    norms = np.abs(t).sum(axis=0)
    assert int(norms.max()) <= 60000
    assert 60000**2 * (1 << 30) < 2**63
    g = t.T @ (a @ t)
    assert (g == g.T).all()
    allnorms = int(norms.sum())
    for i, row in enumerate(g.tolist()):
        margin = 2 * row[i] - sum(map(abs, row))
        cost = int(norms[i]) * allnorms
        if 2 * margin <= cost:
            return False
    return True


def ring_check():
    # Deterministic sign search. A sign shared by the two slots at a
    # corner preserves the exchange symmetry for pure sphere factors.
    choices = (15, 60, 4, 17, 14, 12, 6, 19, 49, 51, 56)
    pats = patterns()
    for k, pat in enumerate(pats):
        for reduce, mask in product((True, False), choices):
            m = integral(pat, mask, reduce)
            if positive(m):
                break
        else:
            raise AssertionError(("local inequality", k, pat))
    print("local rings", len(pats), flush=True)


def site_value(a, b, arcs, scale):
    alts = [
        [(0, F(1)), (1, (1 - 2 * i) * r)] if i == j else [(2 if i else 3, r)]
        for i, j, r in zip(a, b, scale)
    ]
    w = F(0)
    for terms in product(*alts):
        t = list(arcs)
        val = F(1)
        for z, r in terms:
            t.append(z)
            val *= r
        w += val * sphere(1, t.count(1), t.count(2), t.count(3))
    return w


@lru_cache(None)
def site_tensor(t, left, right, up, down, mark):
    basis = list(product((0, 1), repeat=len(t)))
    shape = (len(basis) ** 2, 4**left, 4**right, 4 ** (up + down), 4**mark)
    vals = []
    for a, b in product(basis, repeat=2):
        for l, r, k, h in product(*(range(z) for z in shape[1:])):
            v = site_value(a, b, (conj[l], r, conj[k] if down else k, h), t)
            vals.append(v / (denom[l] * (denom[k] if down else 1)))
    D = lcm(*(v.denominator for v in vals))
    scaled = [v * D for v in vals]
    assert all(x.denominator == 1 and abs(x) < 1000000 for x in scaled)
    A = [int(x) for x in scaled]
    return tuple(sum(a) for a in basis), np.array(A, dtype=np.int64).reshape(shape)



def bareiss_psd(m):
    a = m.tolist()
    last, rank = 1, 0
    for i, row in enumerate(a):
        b = row[i]
        assert b >= 0
        if b == 0:
            assert not any(row[i:])
            continue
        rank += 1
        for j in range(i + 1, len(a)):
            r = a[j]
            off = row[j]
            for k in range(j, len(a)):
                u, v = divmod(b * r[k] - off * row[k], last)
                assert v == 0
                r[k] = u
        last = b
    return rank




D = ((1, 0), (-1, 0), (0, 1), (0, -1))
Z = 1 << 26


def up(a):
    return ceil(a * Z)


def histories(m):
    """Reachable suffixes. State zero is used only as a sentinel in the matrix."""
    keys = [((0, 0),)]
    index = {keys[0]: 0}
    table, flags = [], []
    for path in keys:
        r = (0, 0) in path[1:]
        block = set()
        for i, j in pairwise(path):
            if i == (0, 0):
                block.add(j)
            if j == (0, 0):
                block.add(i)
        to, ty = [], []
        for dx, dy in D:
            if (dx, dy) in block:
                to.append(0)
                ty.append(3)
                continue
            nxt = [(0, 0)]
            for k, (x, y) in enumerate(path, 1):
                x -= dx
                y -= dy
                if k + abs(x) + abs(y) > m:
                    break
                nxt.append((x, y))
            h = tuple(nxt)
            if h not in index:
                index[h] = len(keys)
                keys.append(h)
            to.append(index[h])
            ty.append(2 if r else 0 if len(path) > 1 and path[1] == (-dx, -dy) else 1)
        table.append(to)
        flags.append(ty)
    start = tuple(table[0])
    table[0] = [0] * 4
    flags[0] = [3] * 4
    return (
        keys,
        start,
        np.asarray(table, dtype=np.int32),
        np.asarray(flags, dtype=np.int32),
    )



def marks(paths, kind, h, alpha, beta):
    """κ multiplied by 10000, with one of four neighbors possibly removed."""
    k = np.zeros((5, len(paths), 4), dtype=np.int64)
    for i, path in enumerate(paths[1:], 1):
        back = D.index(path[1])
        for j in range(4):
            if kind[i, j] >= 2:
                continue
            for mask in range(5):
                for b, c in combinations(range(4), 2):
                    if back in (b, c) or mask in (b, c):
                        continue
                    wt = (beta if j in (b, c) else alpha) * (1 if b ^ c == 1 else h)
                    assert (wt * 10000).denominator == 1
                    k[mask, i, j] += int(wt * 10000)
    return k


def boxes(R):
    points = list(product(range(-R, R + 1), repeat=2))
    idx = {p: i for i, p in enumerate(points)}
    n = len(points)
    dest = np.empty((4, n), np.int32)
    wall = np.empty((4, n), bool)
    miss = np.full(n, 4, np.int32)
    for i, (x, y) in enumerate(points):
        for j, (dx, dy) in enumerate(D):
            b, c = x + dx, y + dy
            dest[j, i] = idx[max(-R, min(R, b)), max(-R, min(R, c))]
            wall[j, i] = x * dx + y * dy == -R
            if b == c == 0:
                miss[i] = j
    return points, idx, dest, [np.flatnonzero(row) for row in wall], miss



def series(x, n=28):
    assert x >= 0
    return sum(F(x) ** j / factorial(j) for j in range(n + 1))


def mean(a, b, c):
    a, b, c = map(F, (a, b, c))
    return ((a + b + c) / 3 + a * b * c / 5) / (1 + (a * b + b * c + c * a) / 3)




def star():
    """Certify s >= 17/360 for the five-spin star via exact Bareiss PSD."""
    states = [t for t in product(range(5), repeat=5) if sum(t) == 10]
    ind = {s: i for i, s in enumerate(states)}
    n = len(states)
    assert n == 381
    a = np.ones(n, dtype=object)
    B = np.zeros((n, n), dtype=object)
    for i, s in enumerate(states):
        for r in s:
            a[i] *= comb(4, r)
        for j in range(1, 5):
            k = s[0] + s[j]
            v, r = divmod(280 * comb(4, s[0]) * comb(4, s[j]), comb(8, k))
            assert r == 0
            for d in range(max(0, k - 4), min(4, k) + 1):
                t = list(s)
                t[0], t[j] = d, k - d
                B[ind[tuple(t)], i] += v
    assert (B >= 0).all() and (B.sum(axis=1) == 1120).all()
    assert (a[:, None] * B == a * B.T).all()
    # 9*(280 H)^2 - 119*(280 H) >= 0  <=>  H^2 >= (119/2520) H = (17/360) H.
    mat = a[:, None] * (9 * (B @ B) - 119 * B)
    assert (mat.T == mat).all()
    sw1 = np.array([ind[x, z, y, t, w] for x, y, z, t, w in states])
    sw2 = np.array([ind[x, y, z, w, t] for x, y, z, t, w in states])
    for p in (sw1, sw2):
        assert (mat[p][:, p] == mat).all()
    total = 0
    rank = 0
    for s1, s2 in product((-1, 1), repeat=2):
        rows = []
        for i in range(n):
            ids = [i, sw1[i], sw2[i], sw2[sw1[i]]]
            if min(ids) != i:
                continue
            v = np.zeros(n, dtype=object)
            for j, w in zip(ids, (1, s1, s2, s1 * s2)):
                v[j] += w
            if v.any():
                rows.append(v)
        P = np.asarray(rows, dtype=object)
        sec = P @ mat @ P.T
        assert (sec.T == sec).all()
        r = bareiss_psd(sec)
        print("star", s1, s2, len(rows), r, flush=True)
        total += len(rows)
        rank += r
    assert total == n and rank == 337
    print("star certified s >= 17/360, rank", rank, flush=True)


@lru_cache(None)
def sym2_site_tensor(sign, left, right, up, down, mark):
    """Exact integer tensor for a site with two identical unit exterior fields
    reduced to the symmetric 3-state basis (00, 01, 11)."""
    basis = [(0, 0), (0, 1), (1, 1)]
    r_pair = (sign * F(1), sign * F(1))
    shape = (9, 4**left, 4**right, 4 ** (up + down), 4**mark)
    vals = []
    for a, b in product(basis, repeat=2):
        for l, r_i, k, h in product(*(range(z) for z in shape[1:])):
            v = site_value(a, b, (conj[l], r_i, conj[k] if down else k, h), r_pair)
            vals.append(v / (denom[l] * (denom[k] if down else 1)))
    D_lcm = lcm(*(v.denominator for v in vals))
    scaled = [v * D_lcm for v in vals]
    assert all(x.denominator == 1 and abs(x) < 1000000 for x in scaled)
    return (0, 1, 2), np.array([int(x) for x in scaled], dtype=np.int64).reshape(shape)

def towers(sign, r=F(3, 5), s=F(4, 9), u=F(3, 5), sym_u=False):
    a, b, c, d, e, f, g, h, i = sign
    s2 = (
        sym2_site_tensor(d, 0, 1, 0, 1, 0)
        if sym_u
        else site_tensor((d * u, d * u), 0, 1, 0, 1, 0)
    )
    s6 = (
        sym2_site_tensor(g, 1, 0, 0, 1, 0)
        if sym_u
        else site_tensor((g * u, g * u), 1, 0, 0, 1, 0)
    )
    sides = [
        site_tensor((a * s, b * r), 0, 1, 0, 0, 1),
        site_tensor((c,), 1, 1, 1, 0, 0),
        s2,
        site_tensor((), 1, 1, 1, 0, 1),
        site_tensor((e,), 1, 1, 0, 1, 0),
        site_tensor((f,), 1, 1, 1, 0, 0),
        s6,
        site_tensor((h * r, i * s), 1, 0, 0, 0, 1),
    ]
    rows, planes = zip(*sides)

    def ends_t(t):
        return t[:, :, :, 0, :].transpose(3, 0, 1, 2)

    def join(x, y):
        assert peak(x) * peak(y) * 4 < 2**63
        u_ = np.einsum("alrkh,bijkm->hmablirj", x, y)
        return u_.reshape(
            x.shape[-1],
            x.shape[0] * y.shape[0],
            x.shape[1] * y.shape[1],
            x.shape[2] * y.shape[2],
        )

    L = ends_t(planes[0])
    X = join(*planes[1:3])[0]
    C = join(*planes[3:5])
    Y = join(*planes[5:7])[0]
    R = ends_t(planes[7])
    ix, iy, w = block_indices(rows)
    tL = [chain(l, X)[:, 0, :] for l in L]
    tR = [chain(Y, z) for z in R]
    pairs = {(0, 0, 0): 1}
    for f0, g0 in ((0, 1), (1, 2), (0, 2)):
        for k in (1, 2, 3):
            j = [0, 0, 0]
            j[f0], j[g0] = k, conj[k]
            pairs[tuple(j)] = 2 // denom[k]
    Z_mat = np.zeros((w * w,), dtype=np.int64)
    V_mat = np.zeros_like(Z_mat)
    mag = 0
    for (x, y, z), wgt in pairs.items():
        l = tL[x]
        p = chain(C[y], tR[z])[:, :, 0]
        mag += peak(l) * peak(p) * l.shape[1] * wgt
        assert mag < 2**63, mag
        u_ = ((l[ix] * p[iy]).sum(axis=1)) * wgt
        if x == y == z == 0:
            Z_mat += u_
        else:
            V_mat += u_
    return Z_mat.reshape(w, w), V_mat.reshape(w, w)


def u_patch(mask, s=F(3, 7), r=F(3, 5)):
    """Five-site U-shaped patch L - (-1,1) - D - (1,1) - R for rows 2 and H-1."""
    sg = [(-1) ** ((mask >> k) & 1) for k in range(7)]
    sides = [
        site_tensor((sg[0] * s, sg[1] * r), 0, 1, 0, 0, 1),
        sym2_site_tensor(sg[2], 1, 1, 0, 0, 0),
        site_tensor((sg[3] * F(1),), 1, 1, 0, 0, 1),
        sym2_site_tensor(sg[4], 1, 1, 0, 0, 0),
        site_tensor((sg[5] * r, sg[6] * s), 1, 0, 0, 0, 1),
    ]
    rows, planes = zip(*sides)
    dims = [len(rw) for rw in rows]
    target = sum(max(rw) for rw in rows) // 2
    reps = [
        ix
        for ix in product(*(range(d) for d in dims))
        if sum(rw[i] for rw, i in zip(rows, ix)) == target
    ]
    t_arr = np.asarray(reps, dtype=np.int64).T

    def enc(a0, b0):
        code = np.zeros((len(reps), len(reps)), dtype=np.int64)
        for k in range(a0, b0):
            code = code * (dims[k] ** 2) + t_arr[k, :, None] * dims[k] + t_arr[k, None, :]
        return code.ravel()

    ix, iy, w = enc(0, 2), enc(2, 5), len(reps)
    L = planes[0][:, 0, :, 0, :].transpose(2, 0, 1)
    C1 = planes[1][:, :, :, 0, 0]
    D_t = planes[2][:, :, :, 0, :].transpose(3, 0, 1, 2)
    C2 = planes[3][:, :, :, 0, 0]
    R = planes[4][:, :, 0, 0, :].transpose(2, 0, 1)
    tL = [np.einsum("aj,bjk->abk", L[x], C1).reshape(-1, 4) for x in range(4)]
    tC2R = [np.einsum("ajk,bk->abj", C2, R[z]).reshape(-1, 4) for z in range(4)]
    pairs = {(0, 0, 0): 1}
    for f0, g0 in ((0, 1), (1, 2), (0, 2)):
        for k in (1, 2, 3):
            j = [0, 0, 0]
            j[f0], j[g0] = k, conj[k]
            pairs[tuple(j)] = 2 // denom[k]
    Z_mat = np.zeros((w * w,), dtype=np.int64)
    V_mat = np.zeros_like(Z_mat)
    mag = 0
    for (x, y, z), wgt in pairs.items():
        p = np.einsum("ajk,bk->abj", D_t[y], tC2R[z]).reshape(-1, 4)
        mag += peak(tL[x]) * peak(p) * 4 * wgt
        assert mag < 2**63
        u_ = ((tL[x][ix] * p[iy]).sum(axis=1)) * wgt
        if x == y == z == 0:
            Z_mat += u_
        else:
            V_mat += u_
    return Z_mat.reshape(w, w), V_mat.reshape(w, w)

def first_del_ring(mask):
    """Eight-site ring around the first deleted center (row 4) with 4 axial tips (3/5)
    and 4 symmetric unit corners."""
    pieces = [
        factor(
            1, 1, 1, i % 2 == 0, i % 2 == 0, 1 if i % 2 == 0 else 0,
            -1 if (mask >> i) & 1 else 1, False,
        )
        for i in range(8)
    ]
    ix, iy, d = block_indices(tuple(item[0] for item in pieces))
    t = [item[2] for item in pieces]
    terms = {(0, 0, 0, 0): 60}
    for a0, b0 in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        for k in (1, 2, 3):
            key = [0, 0, 0, 0]
            key[a0], key[b0] = k, conj[k]
            terms[tuple(key)] = terms.get(tuple(key), 0) + 20 // denom[k]
    for (a0, b0), (c0, e0) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        for k1, k2 in product((1, 2, 3), repeat=2):
            key = [0, 0, 0, 0]
            key[a0], key[b0], key[c0], key[e0] = k1, conj[k1], k2, conj[k2]
            terms[tuple(key)] = terms.get(tuple(key), 0) + 4 // (denom[k1] * denom[k2])
    lc = {
        (c0, c1): chain(chain(t[0][c0], t[1][0]), chain(t[2][c1], t[3][0]))
        for c0, c1 in product(range(4), repeat=2)
    }
    rc = {
        (c2, c3): chain(chain(t[4][c2], t[5][0]), chain(t[6][c3], t[7][0]))
        for c2, c3 in product(range(4), repeat=2)
    }
    Z_mat = np.zeros(d * d, dtype=np.int64)
    V_mat = np.zeros(d * d, dtype=np.int64)
    mag = 0
    for (c0, c1, c2, c3), wgt in terms.items():
        L_arr, R_arr = lc[(c0, c1)], rc[(c2, c3)]
        mag += peak(L_arr) * peak(R_arr) * 16 * wgt
        assert mag < 2**63
        val = np.einsum("apq,aqp->a", L_arr[ix], R_arr[iy])
        if c0 == c1 == c2 == c3 == 0:
            Z_mat += val
        else:
            V_mat += wgt * val
    return Z_mat.reshape(d, d), V_mat.reshape(d, d)


def _cert_zv(builder, mask_lo, mask_hi, lo, hi, scale_v, label):
    for mask, x, sgn in ((mask_lo, lo, 1), (mask_hi, hi, -1)):
        z, v = builder(mask)
        assert (z == z.T).all() and (v == v.T).all()
        div = gcd(int(np.gcd.reduce(z.ravel())), int(np.gcd.reduce(v.ravel())))
        assert div > 0
        z //= div
        v //= div
        a = scale_v * (x.denominator - x.numerator)
        b = x.denominator
        assert abs(a) * peak(z) + b * peak(v) < 2**63
        assert positive(sgn * (a * z + b * v)), (label, x, sgn)
    print("patch", label, lo, hi, flush=True)
    return lo, hi


def insertion_patches():
    """Certify all five local deletion-ratio intervals used in Section 4."""
    sgn9 = lambda m: tuple((-1) ** ((m >> k) & 1) for k in range(9))
    r5 = _cert_zv(lambda m: towers(sgn9(m), F(3, 5), F(4, 9), F(3, 5)), 15, 0, F(9927, 10000), F(12155, 10000), 6, "row5")
    r6 = _cert_zv(lambda m: towers(sgn9(m), F(3, 5), F(3, 7), F(3, 5)), 15, 0, F(9939, 10000), F(12140, 10000), 6, "row>=6")
    r3 = _cert_zv(lambda m: towers(sgn9(m), F(3, 5), F(3, 7), F(1), True), 15, 0, F(9900, 10000), F(12180, 10000), 6, "row3")
    r2 = _cert_zv(lambda m: u_patch(m, F(3, 7), F(3, 5)), 28, 0, F(9370, 10000), F(12460, 10000), 6, "row2")
    r4 = _cert_zv(first_del_ring, 60, 0, F(957, 1000), F(1497, 1000), 60, "first_del")
    return r4, r5, r6, r3, r2


def terminal(m, t_val, cs, ct):
    """Exact integer super-solution for the 1D boundary-hit walk; returns (D_sum, D_sq)."""
    paths, start, succ, kind = histories(m)
    w = [1 / (3 * cs), 1 / (3 * ct), F(1, 5), F(0)]
    n = len(paths)
    coef = np.array([[up(a * t_val**dx) for dx, _ in D] for a in w], dtype=np.int64)
    assert 0 <= coef.min() and coef.max() <= Z
    c = coef[kind, np.arange(4)]
    end = [i for i, p in enumerate(paths) if i and all(x < 0 for x, _ in p[1:])]
    a = np.full(n, Z, dtype=np.int64)
    a[0] = 0
    for j in range(201):
        assert 0 <= a.min() and a.max() <= 32 * Z
        b = ((c * a[succ]).sum(axis=1) + Z - 1) // Z
        if (b <= a).all():
            break
        a = b
    else:
        raise AssertionError("terminal barrier")
    lo = int(min(a[end]))
    assert lo > 0
    sv = [int(a[i]) for i in start]
    dp = F(sv[0], lo) * t_val
    dm = F(sv[1], lo) / t_val
    d1, d2 = F(sv[2], lo), F(sv[3], lo)
    d_sum = dp + dm + d1 + d2
    d_sq = dp * dp + dm * dm + d1 * d1 + d2 * d2
    print("terminal", m, t_val, n, j, "D_sum<=", float(d_sum), "D_sq<=", float(d_sq), flush=True)
    return d_sum, d_sq

def _solve_super(layers_i, layers_f, nt, ns, c0, v, pv, is_u=False, rhs_i=None, rhs_f=None):
    """Find a float64 proposal via perturbed fixed-point (delta = 20/Z) with
    2-step Perron extrapolation, then certify it strictly in exact int64."""
    delta = 20.0 / Z
    xf = np.zeros((nt, ns), dtype=np.float64)
    pvf = pv / Z
    if not is_u:
        xf[v, 1:] = pvf

    def step_f(arr):
        if is_u:
            out = rhs_f + delta
            for rows, cols, bd, aa, bb, cc in layers_f:
                b = arr[rows, cols]
                b[bd] = np.maximum(b[bd], arr[bd[:, None], cols])
                out += bb * b
            out[:, 0] = 0.0
            out[[c0, v], :] = 0.0
        else:
            out = np.full((nt, ns), delta, dtype=np.float64)
            for rows, cols, bd, aa, bb, cc in layers_f:
                x = arr[rows, cols]
                x[bd] = np.maximum(x[bd], arr[bd[:, None], cols])
                out += aa * x
            out[:, 0] = 0.0
            out[c0, :] = 0.0
            out[v, 1:] = pvf
        return out

    prev_d2 = None
    jumps = 0
    for it in range(1, 200):
        x1 = step_f(xf)
        if float((x1 - xf).max()) <= 0.5 * delta:
            break
        x2 = step_f(x1)
        d2 = x2 - xf
        if prev_d2 is not None and it >= 25 and it % 15 == 0 and jumps < 5:
            r2 = float(np.linalg.norm(d2) / (np.linalg.norm(prev_d2) + 1e-30))
            if 0.1 < r2 < 0.992:
                fac = min(1.04 * r2 / (1.0 - r2), 45.0)
                xf = np.maximum(0.0, x2 + fac * d2)
                xf[:, 0] = 0.0
                if is_u:
                    xf[[c0, v], :] = 0.0
                else:
                    xf[c0, :] = 0.0
                    xf[v, 1:] = pvf
                prev_d2 = None
                jumps += 1
                continue
        prev_d2 = d2
        xf = x2

    xi = np.ceil(xf * Z).astype(np.int64)
    xi[:, 0] = 0
    if is_u:
        xi[[c0, v], :] = 0
    else:
        xi[c0, :] = 0
        xi[v, 1:] = pv

    for rep in range(30):
        assert xi.min() >= 0 and xi.max() <= 32 * Z
        if is_u:
            yi = rhs_i.copy()
            for rows, cols, bd, aa, bb, cc in layers_i:
                b = xi[rows, cols]
                b[bd] = np.maximum(b[bd], xi[bd[:, None], cols])
                yi += bb * b
            yi = (yi + Z - 1) // Z
            yi[[c0, v], :] = 0
        else:
            yi = np.zeros_like(xi)
            for rows, cols, bd, aa, bb, cc in layers_i:
                x = xi[rows, cols]
                x[bd] = np.maximum(x[bd], xi[bd[:, None], cols])
                yi += aa * x
            yi = (yi + Z - 1) // Z
            yi[c0, :] = 0
            yi[v, 1:] = pv
        if (yi <= xi).all():
            assert np.all(xi[:, 0] == 0)
            return xi, it * 2, rep
        xi = np.maximum(xi, yi)
    raise AssertionError("return_mass int64 certification failed")

def return_mass(R=11, q=F(33, 25), m=10, h=F(33, 20), cs=F(985, 997), alpha=F(67, 500), beta=F(168, 500)):
    """Certify marked return-mass contraction K (q > 1) or unmarked free bounds (q = 1)."""
    paths, start, succ, kind = histories(m)
    points, idx, dest, wall, miss = boxes(R)
    nt, ns = len(points), len(paths)
    ks = marks(paths, kind, h, alpha, beta)
    w = [1 / (3 * cs), 1 / (3 * cs), F(1, 5), F(0)]
    w0 = [F(1, 3), F(1, 3), F(1, 5), F(0)]
    c0, v = idx[0, 0], idx[1, 0]
    a0 = (idx[-1, 0], start[1])
    a1 = (idx[0, 1], start[2])
    a1_south = (idx[0, -1], start[3])
    assert 8 * 32 * Z**2 + Z < 1 << 63

    axes = (0,) if q == 1 else (0, 1, 2)
    opposite, perpendicular = {}, {}
    for ai in axes:
        tx, ty = D[ai]
        pv = up(q**tx)
        layers_i, layers_f = [], []
        for j, (dx, dy) in enumerate(D):
            s = q ** (-tx * dx - ty * dy)
            raw = np.array([up(z * s) for z in w], dtype=np.int64)[kind[:, j]]
            aa = np.array([up(z * s) for z in w0], dtype=np.int64)[kind[:, j]]
            bb = np.array([up(z) for z in w], dtype=np.int64)[kind[:, j]]
            kk = ks[miss, :, j]
            assert 0 <= kk.min() and kk.max() <= 20000
            cc = (kk * raw + 9999) // 10000
            assert all(0 <= arr.min() and arr.max() <= Z for arr in (aa, bb, cc, raw))
            layers_i.append((dest[j, :, None], succ[:, j], wall[j], aa, bb, cc))
            layers_f.append((dest[j, :, None], succ[:, j], wall[j], aa / Z, bb / Z, cc / Z))

        p, itp, repp = _solve_super(layers_i, layers_f, nt, ns, c0, v, pv, is_u=False)
        if q == 1:
            assert cs == 1 and alpha == 0 and beta == 0
            extra = F(1, 100000)
            assert 162 * F(79, 81) ** 700 < extra
            c_val = F(int(p[a0]), Z) + extra
            d_val = F(int(p[a1]), Z) + extra
            assert c_val < F(17, 250) and d_val < F(1793, 10000)
            print("plane", int(p[a0]), int(p[a1]), "cert", repp, flush=True)
            return F(17, 250), F(1793, 10000)

        rhs_i = np.zeros_like(p)
        for rows, cols, bd, aa, bb, cc in layers_i:
            x = p[rows, cols]
            x[bd] = np.maximum(x[bd], p[bd[:, None], cols])
            rhs_i += cc * x
        rhs_i[[c0, v], :] = 0
        rhs_f = rhs_i / (Z * Z)
        u, itu, repu = _solve_super(
            layers_i, layers_f, nt, ns, c0, v, pv, is_u=True, rhs_i=rhs_i, rhs_f=rhs_f
        )
        opposite[ai] = F(int(u[a0]), Z)
        perpendicular[ai] = F(int(u[a1]), Z) / h
        if ai == 2:
            # Exact reflection (x, y) -> (x, -y) maps axis 2 to axis 3, fixing c, v, a0
            # and sending (0, +1) with north arrival to (0, -1) with south arrival.
            opposite[3] = opposite[2]
            perpendicular[3] = F(int(u[a1_south]), Z) / h
        print(
            "return", m, R, ai, (itp, itu), (repp, repu),
            "mass * 10^6 <=", ceil(opposite[ai] * 10**6), ceil(perpendicular[ai] * 10**6),
            flush=True,
        )

    assert len(opposite) == len(perpendicular) == 4
    return max(
        max((opposite[a] + opposite[b]) / 2 for a, b in ((0, 1), (2, 2), (3, 3))),
        max((perpendicular[a] + perpendicular[b]) / 2 for a, b in ((0, 2), (1, 3))),
    )


T0 = F(299, 250)
TINT = F(67, 50)
TFREE = F(69, 50)
Q = F(33, 25)
E = F(2718282, 10**6)

def exp_upper(x, n=20):
    """Exact rational upper bound on exp(x) for 0 <= x <= 1 via Taylor remainder."""
    assert 0 <= x <= 1
    return series(x, n) + F(n + 2, (n + 1) * factorial(n + 1))


def constants(Dsum0, Dsq_int, Dsq_free, K, patches):
    """Exact rational verification of all analytic constants yielding gamma >= 1e-97."""
    assert exp_upper(F(1), 12) < E
    eps = F(3, 200)
    # 1. Depth b = 20 gives C^tau >= -3/200 using directional sum D_sum0 at m = 14.
    assert F(9, 25) * Dsum0**2 * T0 ** (-36) < eps
    assert 1 + F(4, 5) * eps / (1 - eps) == F(997, 985)
    assert F(2, 15) / (1 - eps / 5) < F(67, 500)
    assert F(1, 3) / (1 - eps / 5) < F(168, 500)
    assert T0 < Q < TINT * TINT and Q < TFREE * TFREE
    assert K < F(896, 1000)

    # 2. Response constant M = 27/10 at delta_d = 8 (centers at depth >= 29).
    M = F(27, 10)
    assert (F(9, 25) + eps) * Q**7 < M
    err = F(9, 25) * (Dsq_int * (Q / TINT**2) ** 8 + Dsq_free * (Q / TFREE**2) ** 8)
    assert err < M * (1 - K)

    # 3. Local deletion-row bounds from exact certified patches.
    (lo4, hi4), (lo5, hi5), (lo6, hi6), (lo3, hi3), (lo2, hi2) = patches
    assert lo5 == F(9927, 10000) and lo6 >= lo5
    assert hi4 / lo4 < series(F(448, 1000))
    assert hi5 / lo5 < series(F(203, 1000))
    rate = F(2001, 10000)
    assert hi6 / lo6 < series(rate)
    assert hi3 / lo3 < series(F(208, 1000))
    assert hi2 / lo2 < series(F(286, 1000))
    p = F(3, 5)
    assert mean(F(1), F(1, 2), F(0)) == F(3, 7)
    p1 = mean(F(1), p, F(3, 7))
    assert p1 == F(191, 375)
    assert (1 + (p1 * p1 + 2 * p1) / 3) / (1 - (1 + 2 * p1 * p1) / 6) < series(F(647, 1000))
    # ends includes row 4, row 5 excess (0.003 over rate), rows 3 & H-2, rows 2 & H-1, rows 1 & H.
    ends = F(448 + 3 + 2 * 208 + 2 * 286 + 2 * 647, 1000)
    assert ends == F(2733, 1000)
    assert E**4 < 5 * series(F(24, 10)) and 4 < series(F(7, 5))
    assert (1 + (1 + 2 * p) / 3) / (1 - (2 + p * p) / 6) < series(F(105, 100))

    # 4. Bridge cross-ratio C_inf = 34.14 (with h = 33/20 => (4h+2)/3 = 43/15).
    B = 1525
    assert F(43, 15) * M * Q**19 <= B * lo5
    S = 32 * rate + B * Q ** (-33) / (1 - 1 / Q)
    W = ends + 2 * S
    J_inf = F(1, 5)
    C_inf = F(3414, 100)
    assert 2 * (W + J_inf) < C_inf
    # Short heights H <= 6 at width >= 5: 2.4 + 5 * 0.8 = 6.4 < C_inf / 2.
    assert F(64, 10) < C_inf / 2

    # 5. Large open rectangles for l >= N = exp(27), a0 = 3, c_b = 102/10.
    # log Q > 277/1000, log(2B/J_inf) < 10, so b(l) + 1 <= (102/10) * log(l) for l >= exp(27).
    L0 = 27
    assert E**277 < Q**1000 and 2 * B < J_inf * series(10, 40)
    assert 6 + F(2000, 277) * (10 + L0) <= F(102, 10) * L0
    assert F(3, 2) < series(F(1, 2))
    # exp(C_inf/2 - 27) = exp(-9.93) < 1 / series(993/100, 48).
    e_gap_inv = series(F(993, 100), 48)
    # At x = 0: t*/l <= (102/20) * 4 * 27 / e_gap_inv < 1/6.
    assert F(102, 20) * 4 * L0 < F(1, 6) * e_gap_inv
    # Pair-grouped log loss along any path: sum_poly = 3*4*27 + 3*(4+27) + 15/2 = 849/2.
    log_loss = 7 * F(102, 10) * F(849, 2) / e_gap_inv + 12 / series(3, 24)
    assert log_loss < F(215, 100)
    # exp(2.15) < 9: check E^2 * exp_upper(15/100) < 9.
    assert E**2 * exp_upper(F(15, 100)) < 9

    # 6. Five telescoping passes below exp(27).
    r1, h1 = 133, 267
    b1, P1 = 2 * r1 + 1, 2 * r1 + 1 + h1
    assert (b1, P1) == (267, 534)
    assert 2 * B * E**L0 <= J_inf * Q ** (r1 - 1)
    r2, h2 = 51, 4
    b2, Q1 = 2 * r2 + 1, 2 * r2 + 1 + h2
    assert (b2, Q1) == (103, 107)
    J2 = F(153, 100)
    assert 2 * B * P1 <= J2 * Q ** (r2 - 1)
    C2 = F(368, 10)
    assert 2 * (W + J2) < C2
    C3 = F(455, 10)
    assert 2 * (ends + rate * (Q1 - 7)) < C3
    assert 2 * (F(24, 10) + 4 * F(105, 100) + F(7, 5)) <= 16
    assert 2 * (F(24, 10) + F(7, 5)) == F(76, 10)

    # 7. Base 2x2 Bernstein mixtures with sharper log(6) > 1791/1000.
    for k in range(3):
        second = F((k + 1) * (k + 2), 20)
        elog = -sum(F(1, j) for j in range(k + 1, 4))
        assert elog >= 3 * second - F(32, 15)
    assert E**1791 < 6**1000
    assert 4 * (F(64, 15) - 1 - F(1791, 1000)) < F(591, 100)

    # 8. Combine: star 720/17, torus shift-averaged 11/10, large rect 9, five passes, base 2.
    scale = (
        F(720, 17) * F(11, 10) * 9 * F(4, h1) * F(2 * ceil(F(Q1, h2)), h2)
        * (12 * P1) * (4 * Q1) * 24 * 2
    )
    power = 2 * L0 + C_inf + C2 + C3 + 16 + F(76, 10) + F(591, 100)
    p_int = int(power)
    p_frac = power - p_int
    assert scale * E**p_int * exp_upper(p_frac) < 10**97
    print("inverse gap <", float(scale * E**p_int * exp_upper(p_frac)), "power =", float(power), flush=True)
    return F(1, 10**97)

def layers(limit, c=F(17, 250), d=F(897, 5000)):
    """Exact rational lower sum over positive trails up to length `limit`,
    using exact x-axis reflection symmetry for the first vertical departure."""
    scale = 10**6

    def initial(nonexit, exitcost, quartic=0):
        assert 1 + (nonexit + exitcost) / 3 + quartic < F(5, 3)
        return (1 + nonexit / 5) / (3 * (1 + (nonexit + exitcost) / 3 + quartic))

    weights = (
        initial(c + 2 * d, c + 2 * d, F(3, 5) ** 4 / 5),
        initial(c, 2 * d),
        initial(d, c + d),
        1 / (5 + d),
        F(1, 5),
    )
    root, line, turn, again, other = (floor(scale * a) for a in weights)
    print("trails factors", root, line, turn, again, other, flush=True)
    assert 2 <= limit <= 22
    width = 4 * limit + 7
    center = (width * width) // 2
    moves = (1, -1, width, -width)
    nb_set = set(moves)
    vertices = [0] * (width * width)
    edges = [0] * (2 * width * width)
    vertices[center] = 1
    edges[2 * center + 1] = 1
    distant = [0] * (limit + 1)
    cavity = [0] * (limit + 1)
    c2 = 2 * center

    def visit(j, x, a, w, mult, y_broken):
        first = vertices[center + x] == 0
        if first:
            if x not in nb_set:
                distant[j] += w * mult
            elif j > 1 and x != a:
                cavity[j] += w * mult * (line if x == -1 else turn)
        if j == limit:
            return
        vertices[center + x] += 1
        base_k = c2 + x + x
        nj = j + 1
        for e in moves:
            if not y_broken and e == -width:
                continue
            k = base_k + e
            if not edges[k]:
                edges[k] = 1
                nw = w * (
                    (again if x == 0 else other)
                    if not first
                    else (line if a == e else turn)
                )
                if not y_broken and e == width:
                    visit(nj, x + e, e, nw, mult * 2, True)
                else:
                    visit(nj, x + e, e, nw, mult, y_broken)
                edges[k] = 0
        vertices[center + x] -= 1

    visit(1, 1, 1, 1, 1, False)
    m = F(0)
    b = F(0)
    for j in range(1, limit + 1):
        m += F(cavity[j], scale**j)
        b += F(distant[j] * (4 * root), scale**j)
        if j >= 12:
            print("length", j, "integer trail sums", cavity[j], distant[j] * (4 * root), flush=True)
    near = (m + F(1, 3)) / (1 + m)
    chi = 4 * near + b
    p = F(7, 25) * (1 - (3 - c - d) * m + (d - c) * c / 3) / (1 + m)
    assert p > 0
    val = F(72, 7) * p / (6 + 9 * chi)
    print(
        "millionths, lower m and distant, upper gap",
        floor(m * 10**6),
        floor(b * 10**6),
        -floor(-val * 10**6),
        flush=True,
    )
    return val


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    star()
    ring_check()
    patches = insertion_patches()
    Dsum0, _ = terminal(14, T0, F(961, 1000), F(187, 200))
    _, Dsq_int = terminal(12, TINT, F(985, 997), F(985, 997))
    _, Dsq_free = terminal(12, TFREE, F(1), F(1))
    K = return_mass(R=11, q=Q, m=10, h=F(33, 20), cs=F(985, 997), alpha=F(67, 500), beta=F(168, 500))
    lower = constants(Dsum0, Dsq_int, Dsq_free, K, patches)
    c_hi, d_hi = return_mass(R=13, q=F(1), m=10, h=F(3, 2), cs=F(1), alpha=F(0), beta=F(0))
    upper = layers(20, c=c_hi, d=d_hi)
    assert lower == F(1, 10**97) and 0 < lower <= upper
    hi = F(ceil(10**6 * upper), 10**6)
    assert hi == F(27311, 1000000)
    print(json.dumps({"interval": ["1e-97", str(hi)]}))
