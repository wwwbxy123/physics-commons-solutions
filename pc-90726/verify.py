#!/usr/bin/env python3
"""Supplemental exact checks for the strong-coupling CDW proof. Python 3 only."""

from fractions import Fraction as F
from itertools import product, permutations
import sys


def require(test, label):
    if not test:
        raise ValueError(label)


def ph(state, signs):
    # (local bits 0,1,2,3) = (vacuum, up, down, pair).
    # Phases stored as exponents of i modulo four.
    phase = 0
    for k, eta in enumerate(signs):
        word = (state >> (2*k)) & 3
        phase += (0, -eta, eta, 0)[word]
    return state ^ ((1 << (2*len(signs))) - 1), phase % 4


def car(state, k, create):
    if bool(state & (1 << k)) == create:
        return None
    return state ^ (1 << k), 2*((state & ((1 << k)-1)).bit_count() % 2)


def hopping(state):
    # Matrix entries of -sum(c^*_{i,sigma} c_{j,sigma}+adj.) on one bond.
    ans = {}
    for p, q in ((0, 2), (1, 3), (2, 0), (3, 1)):
        out = car(state, p, False)
        if out is None:
            continue
        mid, i = out
        out = car(mid, q, True)
        if out is not None:
            target, j = out
            require((i+j) % 2 == 0, 'hopping is real')
            ans[target] = -(-1)**((i+j)//2)
    return ans


def fock_checks():
    for signs in ((1, -1), (-1, 1)):
        for st in range(16):
            rev, p = ph(st, signs)
            back, q = ph(rev, signs)
            require(st == back and (p+q) % 4 == 0, 'particle-hole involution')
            if st in (0, 3, 12, 15):
                require(p == 0, 'pair phase')
            for k in range(4):
                a = car(st, k, False)
                b = car(rev, k, True)
                require((a is None) == (b is None), 'particle-hole domain')
                if a is not None:
                    i, j = ph(a[0], signs)
                    require(i == b[0] and (j+a[1]-p-b[1]-signs[k//2]) % 4 == 0,
                            'particle-hole CAR phase')
            for st2, v in hopping(st).items():
                rev2, p2 = ph(st2, signs)
                require((p2-p) % 2 == 0 and hopping(rev)[rev2] == v*(-1)**((p2-p)//2),
                        'particle-hole hopping')
    for st in (0, 15):
        require(not hopping(st), 'blocked equal charges')
    for st in (3, 12):
        mids = hopping(st)
        require(set(mids) == {6, 9}, 'two single-spin intermediates')
        for dest in (3, 12):
            require(sum(v*hopping(i)[dest] for i, v in mids.items()) == 2,
                    'two-hop diagonal and exchange factors')
    print('[1] PASS particle-hole CAR phases, hopping and two-hop splitting on all 16 states')


def parity(word, sites):
    return sum((word >> i) & 1 for i in sites) % 2


def move_sign(word, n, groups):
    order = [i for group in groups for i in group]
    require(len(set(order)) == len(order), 'disjoint simultaneous groups')
    order += [i for i in range(n) if i not in order]
    odd = [i for i in order if (word >> i) & 1]
    return (-1)**sum(i > j for k, i in enumerate(odd) for j in odd[k+1:])


def contour_phase(n, schedule, owners, p0):
    # Each group here toggles its two endpoint parities. The signs are those
    # of the extraction permutation, independent of the internal operator.
    full, local = 1, 1
    words = [p0, 0]
    current = p0
    for slot, marks in zip(schedule, owners):
        start = current
        for group in slot:
            for site in group:
                current ^= 1 << site
        # A site cannot be odd on an idle contour copy during another visit.
        for group, lab in zip(slot, marks):
            if any((words[1-lab] >> i) & 1 for i in group):
                return None
        full *= move_sign(start, n, slot)*move_sign(current, n, slot)
        for lab in (0, 1):
            own = [group for group, label in zip(slot, marks) if label == lab]
            before = words[lab]
            for group in own:
                for i in group:
                    words[lab] ^= 1 << i
                require(parity(before, group) == parity(words[lab], group), 'even transition')
            local *= move_sign(before, n, own)*move_sign(words[lab], n, own)
        require(not words[0] & words[1] and current == words[0] | words[1], 'copy cut parity')
    if words != [p0, 0] or current != p0:
        return None
    require(full == local, 'contour sign factorization')
    return full


def permutation_checks():
    # Interlaced site orders, time-wrapping odd lines, and two components
    # which use one and the same site in disjoint time intervals.
    trials = negative = 0
    raw = [
        ([[(0, 1), (2, 3)], [(0, 4)], [(1, 4), (2, 3)]], [[0, 1], [0], [0, 1]]),
        ([[(0, 1)], [(2, 3)], [(0, 4)], [(2, 3)], [(1, 4)]], [[0], [1], [0], [1], [0]]),
        ([[(0, 1)], [(0, 1)], [(0, 2)], [(0, 3)], [(2, 3)]], [[0], [0], [1], [1], [1]]),
        ([[(0, 1)], [(1, 2)], [(0, 2)], [(1, 3)], [(3, 4)], [(1, 4)]], [[0], [0], [0], [1], [1], [1]]),
    ]
    for base, owners in raw:
        for perm in permutations(range(5)):
            schedule = [[tuple(sorted((perm[i], perm[j]))) for i,j in slot] for slot in base]
            for initial in range(32):
                sign = contour_phase(5, schedule, owners, initial)
                if sign is not None:
                    trials += 1
                    negative += int(sign == -1)
    require(trials > 0 and 0 < negative < trials, 'nonvacuous sign checks')
    print(f'[2] PASS {trials} compatible periodic copy histories ({negative} negative signs)')


def sieving():
    sites = range(5)
    subsets = range(1 << len(sites))
    for active in subsets:
        for union in subsets:
            coeff = sum((-1)**(active.bit_count()-b.bit_count()) for b in subsets
                        if not b & ~active and not union & ~b)
            require(coeff == int(union == active), 'slab inclusion-exclusion')
    for h in product((1, -1), repeat=3):
        count = sum(h[0]**i*h[1]**j*h[2]**k for i,j,k in product((0, 1), repeat=3))
        require(count == 8*int(h == (1, 1, 1)), 'character projection')
    # All closed edge cochains on a 2x2x2 periodic grid (parallel edges
    # retained) are traversed as vertex coboundaries times three twists.
    # Reconstruct signs by a direct graph traversal independent of twists.
    def dest(v, j):
        return v ^ (1 << j)
    seen = set()
    for vertex in range(0, 256, 2):
        for twist in range(8):
            f = {(v,j): ((vertex >> v) ^ (vertex >> dest(v,j)) ^ ((twist >> j) & (v >> j))) & 1
                 for v in range(8) for j in range(3)}
            coeffs = tuple(f.values())
            require(coeffs not in seen, 'cochain encoding')
            seen.add(coeffs)
            for v in range(8):
                for a,b in ((0,1), (1,2), (0,2)):
                    require(f[v,a] ^ f[dest(v,a),b] ^ f[v,b] ^ f[dest(v,b),a] == 0, 'flatness')
            lifts = 0
            for bit in (0, 1):
                spin = {0:bit}
                for v in range(1, 8):
                    j = v.bit_length()-1
                    u = dest(v, j)
                    spin[v] = spin[u] ^ f[u,j]
                lifts += int(all(spin[v] ^ spin[dest(v,j)] == e for (v,j),e in f.items()))
            require(lifts == (0 if twist else 2), 'holonomy and sign lifts')
    print('[3] PASS 1024 inclusion-exclusion coefficients, 8 characters, 1024 torus cochains')


def estimates():
    # Verify one admissible choice in Sections 5-7. Only 2<e<3 is used.
    A = 12000
    C0 = 16
    R = C0*2**2000
    # 2 (inclusion-exclusion) times exp(2A epsilon) < 2 times
    # (2+2 exp(-b/2))/(1-exp(-b/(2S))) with b>=4S and S>=1.
    require(2*2*(2+F(2,4))/(1-F(1,4)) <= C0, 'trace factor')
    theta = max(F(C0,R), F(2,2**A), F(1,2**(A//6)))
    r = F(1, 10**8)
    require(2**9*729**2*3**729*theta <= r, 'rooted contour count')
    require(r/(1-r) < F(1,2), 'one-site deletion')
    value = 4*(64*r*(1+r)/(1-r)**3+48*r/(1-r)**2+9*r/(1-r))
    require(value < F(1,100), 'endpoint sum')
    require(1/(1-F(1,50))-1 < F(1,20), 'gas distortion')
    require(1-F(2,19) > F(3,4) and F(3,4)-F(1,4) == F(1,2), 'order parameter')
    print('[4] PASS exact contour, deletion, distortion and order-parameter inequalities')


if __name__ == '__main__':
    try:
        require(len(sys.argv) == 1, 'This script takes no arguments.')
        fock_checks()
        permutation_checks()
        sieving()
        estimates()
    except Exception as exc:
        print('Failure:', exc, file=sys.stderr)
        print('NOT VERIFIED')
        sys.exit(1)
    print('VERIFIED')
