"""Exact strict local maxima of integer quadratic forms on simplices."""

from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb


# (ordinary columns, special column size, penalty, planar targets,
#  ordinary diagonal, upper triangle of the special block, support count).
GAMES = (
    (2, 5, 1,
     (38549, -15322, 4249, 2821, -106, 1345, -560, 355, 437, 370), (763, 992, 1245),
     (822806, -73097, -17812, 4269, -6500, -715, -1024, -1262, -952, -213,
      -1704, -1178, -355, -2896, 0), 72),
    (2, 6, 1,
     (27006, 4394, -417, 1767, 822, 1450, 738, 592, 2624, -6539, -1204, -303), (872, 1302, 826),
     (865824, -22484, -24010, -22151, -96988, -77034, -6346, -7699, -7821, -14893,
      -7735, -6437, -8015, -12100, -8170, -5351, -14072, -6693, 72926, -3380,
      0), 108),
    (3, 4, 1,
     (44903, -22304, 776, 727, 1539, 1167, -831, 1832), (182, 925, 1893),
     (735295, 12224, 9841, -19334, -557, -2240, -3661, 1401, -1819, 0), 158),
    (3, 5, 100,
     (3549, -1753, 611, 2989, 626, 1454, -249, 1519, 1307, 344), (1060, 1788, 153),
     (6739, -6714, -3277, -2662, -2109, -2097, -4641, -5392, -5048, -1653,
      -1922, -2271, -402, -1758, 0), 252),
    (4, 4, 1,
     (2768, 898, 1661, 640, 377, 1457, 772, 2864), (724, 639, 1637),
     (-338, -1990, -2615, -1460, -1302, -3944, -2443, -2215, -2773, 0), 564),
    (5, 4, 1,
     (496, 2724, 2737, 839, 2756, 1428, 1292, 1287), (829, 1080, 1091),
     (-116, -1827, -1925, -1400, 361, -876, -1423, 291, -1636, 0), 1980),
    (6, 4, 1,
     (3745, 794, 505, 2728, 1778, 2774, 2395, 1352), (961, 785, 1254),
     (262, -1631, -1024, -1464, 667, -1996, -1152, 813, -727, 0), 6660),
)
SPLITS = {14: (1, 366), 16: (13, 828), 22: (2, 9470)}


def game(f, q, penalty, points, diagonal, upper):
    n = 3 * f + q
    special = range(3 * f, n)
    assert len(points) == 2 * q and len(upper) == q * (q + 1) // 2
    Q = [[0] * n for _ in range(n)]
    for i in range(3 * f):
        Q[i][i] = diagonal[i % 3]
    for (i, j), entry in zip(combinations_with_replacement(special, 2), upper):
        Q[i][j] = Q[j][i] = entry

    columns = [i // 3 for i in range(3 * f)] + [f] * q
    G = [
        [1000 * ((f + 1) * (a == b) - 1) for a in columns]
        for b in range(f + 1)
    ]
    for b in range(2):
        G.append([1000 * (i % 3 == b) for i in range(3 * f)]
                 + [-x for x in points[b::2]])
    return [[Q[i][j] - penalty * sum(r[i] * r[j] for r in G)
             for j in range(n)] for i in range(n)]


def split(A, parent):
    B = [row[:] + [row[parent]] for row in A]
    B.append(B[parent][:])
    B[parent][-1] -= 1
    B[-1][parent] -= 1
    return B


def certificate(A, s):
    b = s[-1]
    r = s[:-1]
    H = [
        [A[i][b] + A[b][j] - A[b][b] - A[i][j] for j in r] + [A[i][b] - A[b][b]]
        for i in r
    ]
    d = 1
    for k, row in enumerate(H):
        pivot = row[k]
        if pivot <= 0:
            return False
        for a in H[k + 1 :]:
            for j in range(k + 1, len(s)):
                z = pivot * a[j] - a[k] * row[j]
                assert z % d == 0
                a[j] = z // d
        d = pivot
    # Multiply by the last leading minor to keep the stationary point integral.
    x = [0] * len(s)
    for i in reversed(range(len(r))):
        z = H[i][-1] * d - sum(H[i][j] * x[j] for j in range(i + 1, len(r)))
        assert z % H[i][i] == 0
        x[i] = z // H[i][i]
    x[-1] = d - sum(x)
    if min(x) <= 0:
        return False
    pay = [sum(row[j] * u for j, u in zip(s, x)) for row in A]
    assert all(pay[i] == pay[b] for i in s)
    return all(pay[j] < pay[b] for j in range(len(A)) if j not in s)


def support(masks, special):
    return tuple(3 * j + i for j, bits in enumerate(masks)
                 for i in range(3) if bits & (1 << i)) + special


def find(A, f, q):
    labeled = set()
    for masks in combinations_with_replacement(range(1, 8), f):
        count = f + 3 - sum(bits.bit_count() for bits in masks)
        if not 1 <= count <= q:
            continue
        for special in combinations(range(3 * f, 3 * f + q), count):
            if certificate(A, support(masks, special)):
                for perm in set(permutations(masks)):
                    labeled.add(support(perm, special))
    return labeled


def check(A, labeled, target):
    n = len(A)
    assert A == [list(row) for row in zip(*A)]
    assert len(labeled) == target
    for s in sorted(labeled):
        assert tuple(sorted(set(s))) == s and 0 <= s[0] <= s[-1] < n
        assert certificate(A, s)
    print(f"n={n}, {len(labeled)} verified supports")
    return len(labeled)


def main():
    counts = {}
    for f, q, penalty, targets, diagonal, upper, goal in GAMES:
        A = game(f, q, penalty, targets, diagonal, upper)
        n = len(A)
        labeled = find(A, f, q)
        counts[n] = check(A, labeled, goal)
        if n in SPLITS:
            parent, target = SPLITS[n]
            extra = {tuple(i for i in s if i != parent) + (n,)
                     for s in labeled if parent in s}
            counts[n + 1] = check(split(A, parent), labeled | extra, target)
    assert sorted(counts) == [11, 12, 13, 14, 15, 16, 17, 19, 22, 23]
    print(json.dumps({"interval": [str(counts[23]), str(comb(23, 11))]}))


if __name__ == "__main__":
    main()
