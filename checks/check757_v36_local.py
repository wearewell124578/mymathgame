"""Exact checks for the joint withdrawal bound. Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product

if not __debug__:
    raise SystemExit("Do not disable assertions")

import check757_v35_flow as v35


def local_checks():
    B, A, C = range(3)
    # Reuse the v35 flow domain and the first potential. No restrictions
    # on the neighboring edges are added beyond alpha <= (0,1,2).
    rows = set(v35.states())
    assert len(rows) == 60114
    count = 0
    peaks = [None, None]
    classes = {}
    for row in rows:
        for r in set(permutations(row)):
            y, a, b, u = zip(*r)
            K = sum(y)
            lo = tuple(K - y[i] - u[i] for i in range(3))
            assert min(lo) >= 0
            if any(lo[i] > i for i in range(3)):
                continue
            div = sum(v35.P[z, w] - v35.P[v, k] for z, w, v, k in r)
            for alpha in product(*(range(lo[i], i + 1) for i in range(3))):
                R = [alpha[i] + b[i] - K + y[i] for i in range(3)]
                assert min(R) >= 0
                # D48 = 48 D_v. The product term uses unordered edge pairs.
                D48 = (264 * sum(alpha) + div
                       - 48 * (R[0]*R[1] + R[1]*R[2] + R[0]*R[2])
                       - sum(72*y[i]*alpha[i] + 36*y[i]*b[i] for i in range(3)))
                charges = (72*(alpha[A] + alpha[C]), 72*(y[B] + alpha[A]))
                for i, cost in enumerate(charges):
                    excess = cost - D48
                    assert excess <= 0, (r, alpha, cost, D48)
                    if peaks[i] is None or peaks[i] < excess:
                        peaks[i] = excess
                key = (alpha[A], alpha[C], y[B])
                if key not in classes or D48 < classes[key]:
                    classes[key] = D48
                count += 1
    assert count == 10716
    assert peaks == [0, 0]
    print("Matched endpoint tests:", count, "maximum deficits:", peaks)
    print("Minimum D_v by (alpha_A, alpha_C, y_B):")
    for key, val in sorted(classes.items()):
        print(key, F(val, 48))


def small_support_checks():
    # Each slot in a row can occur at most once in the six positions
    # of the center. The leaf may be used by at most one of them.
    tested = 0
    for n in (3, 4):
        for arms in combinations_with_replacement(combinations(range(n), 2), 3):
            rows = sum(arms, ())
            if len(set(rows)) != n:
                continue
            at = [[i for i,x in enumerate(rows) if x == r] for r in range(n)]
            for leaf in product(*[slots if len(slots)==3 else slots+[-1] for slots in at]):
                for star in [None, *combinations(range(n),3)]:
                    # For this test an all-leaf choice on the star fails,
                    # and every choice off the star succeeds. A choice with
                    # an incidence on the star already proves the claim if
                    # that choice succeeds, so it need not be generated.
                    off = []
                    for bits in product(range(2),repeat=3):
                        pos = tuple(2*i+b for i,b in enumerate(bits))
                        used = set(rows[i] for i in pos)
                        if len(used)==3 and used != set(star or ()):
                            off.append(pos)
                    if off:
                        assert any(any(i not in leaf for i in pos) for pos in off)
                    tested += 1
    print("Small support tests:", tested)


def orientation_checks():
    # Each unmatched blocked vertex receives on its C edge with
    # probability <= 1, and on A,B with probability <= 1/2 each.
    for i, j, k in product(range(3), range(2), range(2)):
        assert F(i*j+j*k+k*i, 4) <= F(5, 8)*F(i+j+k, 2)
    # Check the linear bound for the three edge types, after distributing
    # the L/4 base charge to each A-C edge.
    for leaf_on_A in (False, True):
        expected_hard = F(1, 4) if leaf_on_A else F(1, 2)
        soft = F(1, 4) + F(int(leaf_on_A), 4)
        assert soft + F(3, 2)*expected_hard <= F(2, 3)*F(3, 2)
    assert F(3, 2)*F(1, 4) <= F(2, 3)
    # Polynomial identities follow by checking this integer grid (all
    # identities have degree at most two in each independent variable).
    for f, p, s, I in product(range(3), repeat=4):
        Z = 33*(f+s)-I+F(33, 2)*p+F(3, 2)*s
        assert 3*(f+s+p)+4*Z == 135*f+141*s+69*p-4*I
        assert 262*(f+s+p)**2-(2*f+p)*(131*f+145*s+69*p) == (
            234*f*s + 255*f*p + 379*s*p + 262*s*s + 193*p*p)
    for z in range(3):
        assert 27*(1-2*z)**2-(11-18*z) == 16-90*z+108*z*z
    assert 90**2-4*16*108 == 36*33
    print("Orientation bounds and constants verified")


if __name__ == "__main__":
    v35.checks()
    local_checks()
    small_support_checks()
    orientation_checks()
