#!/usr/bin/env python3
"""Exact finite checks for exterior-rank sampling and hereditary star bounds.

Run with Python 3.8 or later. Sets are integer masks. In searches on a level,
a second mask indexes its faces. Summary data are independent of the clock.
"""

import json
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, product
from math import comb, gcd
from operator import and_
from pathlib import Path
from random import Random
from tempfile import NamedTemporaryFile


PRIME = 1009
ROOT = Path(__file__).resolve().parents[1]
if hasattr(int, "bit_count"):
    size = int.bit_count
else:
    def size(mask):
        return bin(mask).count("1")


def labels(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def mask_of(points):
    return sum(1 << i for i in points)


def full(n):
    return (1 << n) - 1


@lru_cache(None)
def subsets(mask, k):
    return tuple(mask_of(part) for part in combinations(labels(mask), k))


def level(facets, k):
    return set().union(*(subsets(facet, k) for facet in facets))


def degrees(faces, n):
    return [sum((face >> x) & 1 for face in faces) for x in range(n)]


def intersecting(family):
    family = tuple(family)
    return 0 not in family and all(a & b for a, b in combinations(family, 2))


def common(family, n):
    return reduce(and_, family, full(n))


def random_facet(rng, n, k):
    return mask_of(rng.sample(range(n), k))


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def wedge(columns):
    """Exterior product in the increasing coordinate basis, modulo PRIME."""
    current = {0: 1}
    for column in columns:
        new = {}
        for part, coefficient in current.items():
            for j, value in enumerate(column):
                bit = 1 << j
                if value and not part & bit:
                    term = coefficient * value
                    if size(part >> (j + 1)) % 2:
                        term = -term
                    target = part | bit
                    new[target] = new.get(target, 0) + term
        current = {i: a % PRIME for i, a in new.items() if a % PRIME}
    return current


class Basis:
    """Column elimination with a normalized leading entry in each pivot."""

    def __init__(self, columns=()):
        self.rows = {}
        for column in columns:
            self.insert(column)

    def reduce(self, vector):
        work = dict(vector)
        while work:
            pivot = min(work)
            if pivot not in self.rows:
                break
            factor = work[pivot]
            for i, entry in self.rows[pivot].items():
                value = (work.get(i, 0) - factor * entry) % PRIME
                if value:
                    work[i] = value
                else:
                    work.pop(i, None)
        return work

    def insert(self, vector):
        remainder = self.reduce(vector)
        if remainder:
            pivot = min(remainder)
            inverse = pow(remainder[pivot], -1, PRIME)
            self.rows[pivot] = {i: a * inverse % PRIME for i, a in remainder.items()}

    def __len__(self):
        return len(self.rows)


@lru_cache(None)
def columns(n, m):
    """Moment-curve columns, with every maximal minor checked over the field."""
    assert n < PRIME
    matrix = tuple(tuple(pow(i + 1, j, PRIME) for j in range(m)) for i in range(n))
    for group in combinations(matrix, min(n, m)):
        vectors = ({i: a for i, a in enumerate(col) if a} for col in group)
        assert len(Basis(vectors)) == len(group)
    return matrix


@lru_cache(None)
def products(n, m, k):
    matrix = columns(n, m)
    return {face: wedge(matrix[i] for i in labels(face)) for face in subsets(full(n), k)}


def sampling():
    rng = Random(1837)
    counts = Counter()
    for m, s in ((2, 0), (2, 1), (2, 2), (4, 2), (5, 2), (5, 3), (6, 3)):
        n, r = m + 3, m - s
        faces, exceptions = products(n, m, s), products(n, m, r)
        dimension = comb(m, s)
        for extra in (0, 1):
            for trial in range(6):
                facets = [random_facet(rng, n, m + extra) for _ in range(1 + trial % 3)]
                host = level(facets, s)
                choices = list(faces)
                generators = rng.sample(choices, min(len(choices), trial + 1))
                spaces = [Basis(), Basis(faces[a] for a in generators)]
                spaces.append(Basis(v for a, v in faces.items() if a & 1))
                mixed = {j: (faces[choices[0]].get(j, 0) + 3 * faces[choices[-1]].get(j, 0)) % PRIME
                         for j in subsets(full(m), s)}
                spaces.append(Basis([{j: a for j, a in mixed.items() if a}]))
                for space in spaces:
                    inside = sum(not space.reduce(faces[a]) for a in host)
                    slack = len(host) * len(space) - dimension * inside
                    assert slack >= 0
                    counts["subspaces"] += 1
                    if extra and 0 < s < m and 0 < len(space) < dimension:
                        assert slack > 0
                        counts["strict_subspaces"] += 1
                for sample in (rng.sample(list(exceptions), min(trial + 1, len(exceptions))),
                               [a for a in exceptions if a & 1], []):
                    rank = len(Basis(exceptions[e] for e in sample))
                    avoided = sum(any(not a & e for e in sample) for a in host)
                    slack = dimension * avoided - len(host) * rank
                    assert slack >= 0
                    if extra and 0 < s < m and 0 < rank < dimension:
                        assert slack > 0
                    counts["avoidance"] += 1
        simplex = subsets(full(m), s)
        sample = subsets(full(m), r)[::2]
        rank = len(Basis(exceptions[e] for e in sample))
        assert rank == sum(any(not a & e for e in sample) for a in simplex)
        counts["simplex_equalities"] += 1
    assert counts["strict_subspaces"]
    return dict(counts)


def five_label_complexes():
    """Enumerate the nonempty facet antichains of minimum size at least three."""
    candidates = sum((subsets(31, k) for k in (3, 4, 5)), ())

    def visit(start, selected):
        if selected:
            yield selected
        for i in range(start, len(candidates)):
            facet = candidates[i]
            if all(old & facet != old for old in selected):
                yield from visit(i + 1, selected + (facet,))

    return tuple(visit(0, ()))


def exhaustive_sampling():
    """All induced wedge-incidence subspaces and exception families on five labels."""
    complexes = five_label_complexes()
    assert len(complexes) == 1450
    subspaces = strict = avoidance = 0
    for s in (1, 2):
        r = 3 - s
        data = products(5, 3, s)
        faces = tuple(data)
        # Every subspace has the same incident faces as the span of the
        # face wedges it contains. This span gives the strongest bound.
        flats = {(full(len(faces)), 3)}
        for dim in range(3):
            for generators in combinations(faces, dim):
                basis = Basis(data[a] for a in generators)
                incident = mask_of(i for i, a in enumerate(faces) if not basis.reduce(data[a]))
                flats.add((incident, len(basis)))
        exceptional = products(5, 3, r)
        holes = {e: mask_of(i for i, a in enumerate(faces) if not a & e) for e in exceptional}
        constraints = Counter()
        for k in range(len(exceptional) + 1):
            for group in combinations(exceptional, k):
                rank = len(Basis(exceptional[e] for e in group))
                avoid = 0
                for e in group:
                    avoid |= holes[e]
                constraints[avoid, rank] += 1
        for facets in complexes:
            host = mask_of(i for i, a in enumerate(faces) if any(a & f == a for f in facets))
            nfaces = size(host)
            above = min(map(size, facets)) > 3
            for incident, rank in flats:
                slack = nfaces * rank - 3 * size(host & incident)
                assert slack >= 0
                if above and 0 < rank < 3:
                    assert slack > 0
                    strict += 1
                subspaces += 1
            for (avoid, rank), multiplicity in constraints.items():
                slack = 3 * size(host & avoid) - nfaces * rank
                assert slack >= 0
                if above and 0 < rank < 3:
                    assert slack > 0
                avoidance += multiplicity
    return {"hereditary_hosts": len(complexes), "subspace_incidence_checks": subspaces,
            "strict_proper_incidence_checks": strict, "exception_families_over_hosts": avoidance}



class IntegralFlow:
    """Dinic's algorithm; reverse arcs retain the integral edge flows."""

    def __init__(self, n):
        self.graph = [[] for _ in range(n)]

    def add(self, u, v, capacity):
        edge = [v, capacity, len(self.graph[v])]
        reverse = [u, 0, len(self.graph[u])]
        self.graph[u].append(edge)
        self.graph[v].append(reverse)
        return reverse

    def maximum(self, source, sink, demand):
        graph = self.graph
        total = 0
        while total < demand:
            distance = [-1] * len(graph)
            distance[source] = 0
            queue = deque([source])
            while queue:
                u = queue.popleft()
                for v, capacity, _ in graph[u]:
                    if capacity and distance[v] < 0:
                        distance[v] = distance[u] + 1
                        queue.append(v)
            if distance[sink] < 0:
                break
            cursor = [0] * len(graph)

            def push(u, budget):
                if u == sink:
                    return budget
                while cursor[u] < len(graph[u]):
                    edge = graph[u][cursor[u]]
                    v, capacity, back = edge
                    if capacity and distance[v] == distance[u] + 1:
                        sent = push(v, min(budget, capacity))
                        if sent:
                            edge[1] -= sent
                            graph[v][back][1] += sent
                            return sent
                    cursor[u] += 1
                return 0

            sent = push(source, demand - total)
            while sent:
                total += sent
                sent = push(source, demand - total) if total < demand else 0
        return total


def couplings():
    rng = Random(4231)
    counts = Counter()
    for s, t in ((1, 1), (1, 2), (2, 2), (2, 3), (3, 2), (3, 3), (3, 4)):
        m, n = s + t, s + t + 2
        for trial in range(4):
            sides = []
            for k in (s, t):
                facets = [random_facet(rng, n, m + rng.randrange(2)) for _ in range(1 + trial % 3)]
                sides.append(sorted(level(facets, k)))
            left, right = sides
            nl, nr = len(left), len(right)
            # An integer table of smallest possible common marginal denominator.
            denominator = nl * nr // gcd(nl, nr)
            source, sink = nl + nr, nl + nr + 1
            flow = IntegralFlow(sink + 1)
            for i in range(nl):
                flow.add(source, i, denominator // nl)
            for j in range(nr):
                flow.add(nl + j, sink, denominator // nr)
            edges = [(i, j, flow.add(i, nl + j, denominator))
                     for i, a in enumerate(left) for j, b in enumerate(right) if not a & b]
            assert flow.maximum(source, sink, denominator) == denominator
            rows, cols = [0] * nl, [0] * nr
            for i, j, reverse in edges:
                mass = reverse[1]
                assert isinstance(mass, int) and mass >= 0 and not left[i] & right[j]
                rows[i] += mass
                cols[j] += mass
            assert rows == [denominator // nl] * nl and cols == [denominator // nr] * nr
            counts["integral_couplings"] += 1
            neighbors = [mask_of(j for j, b in enumerate(right) if not a & b) for a in left]
            queries = range(1 << nl) if nl <= 9 else [0, full(nl)] + [
                rng.getrandbits(nl) for _ in range(16)]
            for query in queries:
                union = 0
                for i in labels(query):
                    union |= neighbors[i]
                cross_size = nr - size(union)
                assert size(query) * nr + cross_size * nl <= nl * nr
                counts["cross_intersections"] += 1
        assert all(a & b for a in subsets(full(m - 1), s) for b in subsets(full(m - 1), t))
        counts["sharp_thresholds"] += 1
    return dict(counts)


def two_point_allocations():
    rng = Random(74291)
    checks = strict = 0
    ranks = []
    for r in (2, 3, 4, 5):
        m, s, n = 2 * r - 2, r - 1, 2 * r + 2
        data = products(n - 2, m, s)
        tails = list(data)
        budget = comb(m, s)
        host_list = []
        for extra in (0, 1):
            for trial in range(6):
                facets = [random_facet(rng, n, 2 * r + extra) for _ in range(1 + trial % 3)]
                host = level(facets, r)
                host_list.append((extra, host, sum(bool(a & 1) for a in host),
                                  sum(bool(a & 2) for a in host)))
        for j in range(7):
            anchor = rng.choice(tails)
            options = [a for a in tails if a & anchor]
            left = rng.sample(options, min(len(options), j + 1))
            right = [b for b in tails if all(a & b for a in left)]
            a_rank = len(Basis(data[a] for a in left))
            b_rank = len(Basis(data[b] for b in right))
            assert 0 < a_rank <= budget - b_rank < budget
            family = {(a << 2) | 1 for a in left} | {(b << 2) | 2 for b in right}
            family.update(a for a in subsets(full(n), r) if a & 3 == 3)
            for extra, host, dx, dy in host_list:
                selected = host & family
                slack = a_rank * dx + (budget - a_rank) * dy - budget * len(selected)
                assert slack >= 0
                if extra and not common(selected, n):
                    assert slack > 0
                    strict += 1
                checks += 1
        ranks.append(r)
    assert strict > 0
    return {"comparisons": checks, "strict_uncentered": strict, "ranks": ranks}


def independent_exceptions():
    rng = Random(7189)
    count = 0
    for r in (2, 3, 4, 5):
        n, m = 2 * r + 2, 2 * r - 1
        data = products(n - 1, m, r)
        budget = comb(m, r)
        pool = list(data)
        # A core on m labels gives an independent collection larger than r.
        examples = [[a for a in subsets(full(m), r) if size(a & 7) >= 2]]
        for t in range(1, r + 1):
            candidates = [a for a in pool if a & 1]
            examples.append(rng.sample(candidates, t))
        for example in examples:
            assert intersecting(example) and len(Basis(data[a] for a in example)) == len(example)
            exceptions = {a << 1 for a in example}
            weights = degrees(exceptions, n)
            weights[0] += r * (budget - len(example))
            denominator = r * budget
            assert sum(weights) == denominator and min(weights) >= 0
            for extra in (0, 1):
                for copies in (1, 2):
                    host = level([random_facet(rng, n, 2 * r + extra) for _ in range(copies)], r)
                    selected = (exceptions & host) | {a for a in host if a & 1 and
                                                       all(a & b for b in exceptions)}
                    cap = sum(w * d for w, d in zip(weights, degrees(host, n)))
                    assert denominator * len(selected) <= cap
                    if extra and not common(selected, n):
                        assert denominator * len(selected) < cap
                    count += 1
    return count


def ownership():
    data = products(7, 5, 2)
    family = [a for a in subsets(127, 3) if size(a & 7) >= 2]
    costs = []
    constraints = 0
    for x in range(7):
        bit = 1 << x
        incident = [a for a in family if a & bit]
        for k in range(len(incident) + 1):
            for piece in combinations(incident, k):
                cost = len(Basis(data[a ^ bit] for a in piece))
                weight = 7 * sum(size(a & 7) == 2 for a in piece)
                assert weight <= 8 * cost
                constraints += 1
        if x < 3:
            costs.append(len(Basis(data[a ^ bit] for a in incident)))
    assert costs == [7] * 3
    primal = sum(Fraction(rank, 2) for rank in costs)
    dual = Fraction(7, 8) * sum(size(a & 7) == 2 for a in family)
    assert all(Fraction(size(a & 7), 2) >= 1 for a in family)
    assert primal == dual == Fraction(21, 2) > 10
    return {"primal": str(primal), "dual": str(dual), "budget": 10,
            "all_piece_constraints": constraints, "core_piece_ranks": costs}

def incidence(faces, n):
    return [mask_of(j for j, face in enumerate(faces) if face & (1 << i)) for i in range(n)]


def intersection_graph(faces, stars):
    graph = []
    for j, face in enumerate(faces):
        row = 0
        for i in labels(face):
            row |= stars[i]
        graph.append(row ^ (1 << j))
    return graph


def maximal_cliques(graph):
    """Bron-Kerbosch search. P and X partition eligible unused vertices."""
    def visit(chosen, possible, excluded):
        if not possible:
            if not excluded:
                yield chosen
            return
        pivot = max(labels(possible | excluded), key=lambda i: size(possible & graph[i]))
        candidates = possible & ~graph[pivot]
        while candidates:
            bit = candidates & -candidates
            i = bit.bit_length() - 1
            yield from visit(chosen | bit, possible & graph[i], excluded & graph[i])
            possible ^= bit
            excluded |= bit
            candidates ^= bit

    yield from visit(0, full(len(graph)), 0)


def classify_triples(family, faces, stars, pair_stars):
    n = len(stars)
    for i, star in enumerate(stars):
        if not family & ~star:
            weights = [0] * n
            weights[i] = 1
            return "center", weights, 1
    cover = next(((x, y) for x, y, covered in pair_stars if not family & ~covered), None)
    if cover is None:
        count = size(family)
        assert count <= 10
        return "three_point_cover", [size(star & family) for star in stars], 3 * count
    for x in cover:
        exceptions = family & ~stars[x]
        t = size(exceptions)
        if t <= 3:
            weights = degrees([faces[i] for i in labels(exceptions)], n)
            weights[x] += 3 * (10 - t)
            return "few_exceptions", weights, 30
    x, y = cover
    major = common((faces[i] for i in labels(family & ~stars[y])), n) & ~(1 << x)
    major &= common((faces[i] for i in labels(family & ~stars[x])), n)
    assert size(major) == 1
    core = major | (1 << x) | (1 << y)
    assert all(size(faces[i] & core) >= 2 for i in labels(family))
    return "three_point_majority", [int(bool(core & (1 << i))) for i in range(n)], 3


def triple_classification():
    rng = Random(293851)
    summary = {}
    comparisons = strict = 0
    for n in (6, 7, 8):
        faces = subsets(full(n), 3)
        stars = incidence(faces, n)
        graph = intersection_graph(faces, stars)
        pairs = [(x, y, stars[x] | stars[y]) for x, y in combinations(range(n), 2)]
        facet_lists = [(full(n),)]
        if n >= 7:
            facet_lists.extend((full(n) ^ (1 << i),) for i in range(n))
            for j in range(8):
                facet_lists.append(tuple(random_facet(rng, n, 6 + j % (n - 5))
                                         for _ in range(2 + j % 3)))
        queries = {}
        for facets in facet_lists:
            host = mask_of(i for i, a in enumerate(faces) if any(a & f == a for f in facets))
            mu = min(size(f) for f in facets if not any(f != g and f & g == f for g in facets))
            queries[host] = ([size(host & s) for s in stars], mu)
        counts = Counter()
        for family in maximal_cliques(graph):
            category, weights, denominator = classify_triples(family, faces, stars, pairs)
            assert min(weights) >= 0 and sum(weights) == denominator <= 30
            counts[category] += 1
            for host, (host_degrees, mu) in queries.items():
                selected = family & host
                lhs = size(selected) * denominator
                rhs = sum(a * b for a, b in zip(weights, host_degrees))
                assert lhs <= rhs
                if mu >= 7 and all(selected & ~star for star in stars):
                    assert lhs < rhs
                    strict += 1
                comparisons += 1
        summary[str(n)] = dict(sorted(counts.items()))
    total = sum(sum(ground.values()) for ground in summary.values())
    assert total == 31087 and strict > 0
    return {"grounds": summary, "maximal_families": total,
            "same_vector_host_comparisons": comparisons, "strict_uncentered": strict}


def residual_transversals():
    triples, pairs = subsets(255, 3), subsets(255, 2)
    hits = {a: mask_of(i for i, pair in enumerate(pairs) if a & pair) for a in triples}
    avoids = {s: mask_of(i for i, pair in enumerate(pairs) if not s & pair)
              for s in range(256) if size(s) <= 3}
    maxima = {}
    for t in range(1, 4):
        for exceptions in combinations(triples, t):
            if not intersecting(exceptions):
                continue
            core = common(exceptions, 8)
            h = size(core)
            transversals = reduce(and_, (hits[a] for a in exceptions), avoids[core])
            number = size(transversals)
            assert number <= comb(5 - h, 2) - t
            maxima[t, h] = max(maxima.get((t, h), 0), number)
    assert maxima == {(1, 3): 0, (2, 2): 1, (2, 1): 4, (3, 2): 0, (3, 1): 3, (3, 0): 7}
    return [{"exceptions": t, "common_points": h, "maximum": v}
            for (t, h), v in sorted(maxima.items())]


def mixed_padding():
    checks = 0
    for R in (1, 2, 3, 4, 5):
        for k in range(1, R + 1):
            t = R - k
            old = full(R + k + 1)
            # Use two overlapping old facets, so the old degree is not constant.
            facets = (old ^ 1, old ^ 2)
            host = {j: level(facets, j) for j in range(1, R + 1)}
            for M in (1, 2, 3):
                offset = size(old)
                blocks = [full(M) << (offset + h * M) for h in range(t)]
                joined = []
                for j in range(t + 1):
                    for active in combinations(blocks, j):
                        for new_points in product(*(tuple(labels(block)) for block in active)):
                            padding = mask_of(new_points)
                            joined.extend(a | padding for a in host[R - j])
                assert len(set(joined)) == len(joined)
                assert min(map(size, facets)) + t == 2 * R
                expected = sum(comb(t, j) * M ** j * sum(a & 1 for a in host[R - j])
                               for j in range(t + 1))
                assert expected == sum(a & 1 for a in joined)
                selected_old = {a for a in host[k] if a & 1}
                assert sum((a & old) in selected_old for a in joined) == M ** t * len(selected_old)
                if t:
                    new_degree = sum(bool(a & (1 << offset)) for a in joined)
                    predicted = sum(comb(t - 1, j - 1) * M ** (j - 1) * len(host[R - j])
                                    for j in range(1, t + 1))
                    assert new_degree == predicted
                checks += 1
    return checks


def mixed_cover_queries():
    """Intersect all allocation intervals exactly for each mixed family."""
    rng = Random(103801)
    n = 9
    checked = 0
    families = 0
    for R in (2, 3, 4):
        universe = [a for k in range(1, R + 1) for a in subsets(full(n), k) if a & 3]
        queries = []
        for k in range(1, R + 1):
            for j in range(12):
                facets = [random_facet(rng, n, R + k + j % 2) for _ in range(1 + j % 4)]
                host = level(facets, k)
                dx, dy = degrees(host, n)[:2]
                queries.append((host, dx, dy))
        for _ in range(10):
            # Start with the two-point cover itself; later members may have any rank.
            family = {3}
            for face in rng.sample(universe, len(universe)):
                if all(face & member for member in family):
                    family.add(face)
            lo, hi = Fraction(0), Fraction(1)
            for host, dx, dy in queries:
                actual = len(family & host)
                if dx > dy:
                    lo = max(lo, Fraction(actual - dy, dx - dy))
                elif dx < dy:
                    hi = min(hi, Fraction(actual - dy, dx - dy))
                else:
                    assert actual <= dy
            assert lo <= hi
            for host, dx, dy in queries:
                assert len(family & host) * lo.denominator <= (
                    lo.numerator * dx + (lo.denominator - lo.numerator) * dy)
                checked += 1
            families += 1
    return {"families": families, "simultaneous_inequalities": checked}


def bag_checks():
    rng = Random(35119)
    trials = nonsingletons = 0
    for R, k in ((2, 1), (2, 2), (3, 2), (3, 3), (4, 2), (4, 3), (4, 4)):
        m, dimension = R + k, 2 * R
        units = [tuple(int(i == j) for i in range(dimension)) for j in range(dimension)]
        # Two bags have two distinct labels. Remaining bags are singletons.
        pi = list(range(m)) + [0, 1]
        specialized = [units[i] for i in pi]
        generic = [tuple(rng.randrange(PRIME) for _ in range(dimension)) for _ in pi]
        for mode in ("center", "majority"):
            lifts = []
            for a in subsets(full(len(pi)), k):
                image = mask_of(set(pi[i] for i in labels(a)))
                if size(image) != k:
                    continue
                if (mode == "center" and a & (1 << 2)) or (mode == "majority" and size(a & 7) >= 2):
                    lifts.append((a, image))
            if not lifts:
                continue
            assert intersecting([a for a, _ in lifts])
            representatives = {image: a for a, image in lifts}
            rows = [j for j in subsets(full(dimension), R) if any(b & j == b for b in representatives)]
            generic_minor = Basis()
            for j in rows:
                b = next(b for b in representatives if b & j == b)
                a = representatives[b]
                tail = [units[i] for i in labels(j ^ b)]
                diagonal = wedge([specialized[i] for i in labels(a)] + tail)
                assert set(diagonal) == {j} and diagonal[j] in (1, PRIME - 1)
                column = wedge([generic[i] for i in labels(a)] + tail)
                generic_minor.insert({h: column[h] for h in rows if h in column})
            assert len(generic_minor) == len(rows)
            assert 2 * len(rows) * comb(m - 1, k - 1) >= len(representatives) * comb(2 * R, R)
            trials += 1
            nonsingletons += int(len(representatives) < len(lifts))
    assert nonsingletons > 0
    return {"unit_determinants_and_generic_minors": trials, "with_merged_lifts": nonsingletons}


def clique_traces():
    # Fixed witnesses include a clique point in one majority and only isolates in the other.
    n = 10
    clique = 7
    supports = tuple(range(1, 1 << n))
    checks = positive = tight_losses = 0
    for R in (2, 3, 4):
        universe = {a for k in range(1, R + 1) for a in subsets(full(n), k) if size(a & clique) <= 1}
        for core, thin in ((1 << 3, False), (1 | (1 << 3) | (1 << 4), False),
                           (7 << 3, False), (7 << 3, True)):
            center_count = size(core)
            family = {a for a in universe if 2 * size(a & core) > center_count}
            if thin:
                family = {a for a in family if not (a & 4 and a & (1 << 5))}
            tails = {a & ~clique for a in family if a & clique and
                     sum(((a & ~clique) | bit) in family for bit in (1, 2, 4)) >= 2}
            augmented = family | tails
            assert intersecting(augmented)
            for S in supports:
                bag = S & clique
                ordinary = S & ~clique
                h, u = size(bag), size(ordinary)
                for k in range(1, R + 1):
                    if u + bool(h) < R + k:
                        continue
                    host = [a for a in subsets(S, k) if size(a & clique) <= 1]
                    chosen = [a for a in host if a in family]
                    weighted = sum(size(a & core) for a in host)
                    assert center_count * len(chosen) <= weighted
                    if h:
                        # Use a new bit to distinguish the merged clique point from all labels.
                        images = {(a & ~clique) | ((1 << n) if a & clique else 0) for a in chosen}
                        loss = len(chosen) - len(images)
                        represented_tails = sum(1 for a in subsets(ordinary, k - 1) if a in tails)
                        assert loss <= (h - 1) * represented_tails
                        assert center_count * len(images) <= comb(u, k - 1) * size(core & S)
                        if k >= 2:
                            assert center_count * represented_tails <= comb(u - 1, k - 2) * size(core & ordinary)
                        assert weighted == comb(u, k - 1) * size(core & S) + (
                            (h - 1) * choose(u - 1, k - 2) * size(core & ordinary))
                        if loss:
                            positive += 1
                            tight_losses += int(loss == (h - 1) * represented_tails)
                    checks += 1
    assert positive > tight_losses > 0
    return {"common_vector_rows": checks, "positive_losses": positive, "tight_positive_losses": tight_losses}

def neighbors(n, edges):
    result = [1 << x for x in range(n)]
    for u, v in edges:
        result[u] |= 1 << v
        result[v] |= 1 << u
    return result


def independent(face, edges):
    return all(face & edge != edge for edge in edges)


def graph_query(support, closed):
    """Smallest maximal independent set by branching on a vertex that dominates u."""
    @lru_cache(None)
    def minimum(unused):
        if not unused:
            return 0
        u = (unused & -unused).bit_length() - 1
        return 1 + min(minimum(unused & ~closed[v]) for v in labels(closed[u] & unused))

    return minimum(support)


def graph_triples():
    graphs = {"one_edge": [(0, 1)], "two_edges": [(0, 1), (2, 3)],
              "path_3": [(0, 1), (1, 2)], "path_4": [(0, 1), (1, 2), (2, 3)],
              "cycle_4": [(0, 1), (1, 2), (2, 3), (3, 0)],
              "triangle": [(0, 1), (1, 2), (2, 0)]}
    tested = {}
    for name, edges in graphs.items():
        masks = [mask_of(e) for e in edges]
        faces = [a for a in subsets(255, 3) if independent(a, masks)]
        stars = incidence(faces, 8)
        graph = intersection_graph(faces, stars)
        pairs = [(x, y, stars[x] | stars[y]) for x, y in combinations(range(8), 2)]
        closed = neighbors(8, edges)
        queries = []
        for S in range(256):
            mu = graph_query(S, closed)
            if mu >= 6:
                host = mask_of(i for i, a in enumerate(faces) if a & S == a)
                queries.append((host, [size(host & s) for s in stars], mu))
        count = 0
        for family in maximal_cliques(graph):
            _, weights, denominator = classify_triples(family, faces, stars, pairs)
            for host, degree, mu in queries:
                selected = host & family
                cap = sum(w * d for w, d in zip(weights, degree))
                assert denominator * size(selected) <= cap
                if mu > 6 and all(selected & ~star for star in stars):
                    assert denominator * size(selected) < cap
            count += 1
        tested[name] = {"maximal_families": count, "eligible_induced_supports": len(queries)}
    assert sum(x["maximal_families"] for x in tested.values()) == 31917
    return tested


def largest_intersecting(faces, n):
    """All maximum cliques in the original intersection graph, with coloring bounds."""
    faces = sorted(faces)
    stars = incidence(faces, n)
    graph = intersection_graph(faces, stars)
    best = max(map(size, stars))
    winners = set()
    nodes = 0

    def visit(pool, chosen, count):
        nonlocal nodes, best, winners
        nodes += 1
        pending = pool
        order = []
        color = 0
        while pending:
            color += 1
            available = pending
            while available:
                bit = available & -available
                i = bit.bit_length() - 1
                pending ^= bit
                available &= pending & ~graph[i]
                order.append((bit, i, color))
        for bit, i, bound in reversed(order):
            if count + bound < best:
                return
            enlarged = chosen | bit
            rest = pool & graph[i]
            if rest:
                visit(rest, enlarged, count + 1)
            elif count + 1 >= best:
                if count + 1 > best:
                    best = count + 1
                    winners = set()
                winners.add(enlarged)
            pool ^= bit

    visit(full(len(faces)), 0, 0)
    assert winners
    max_stars = {s for s in stars if size(s) == best}
    return best, winners, max_stars, nodes


def trees():
    summary = []
    for arms, r in ((6, 3), (7, 3), (8, 4), (10, 5)):
        n = 2 + 2 * arms
        split = max(1, arms // 3)
        edges = [(0, 1)] + [(int(i >= split), 2 + i) for i in range(arms)]
        edges += [(2 + i, 2 + arms + i) for i in range(arms)]
        edge_masks = [mask_of(e) for e in edges]
        closed = neighbors(n, edges)
        leaves = mask_of(x for x in range(n) if size(closed[x]) == 2)
        supports = mask_of(x for x in range(n) if closed[x] & leaves & ~(1 << x))
        residual = full(n) & ~(leaves | supports)
        assert [e for e in edge_masks if e & residual == e] == [3]
        old = full(n) ^ supports
        assert all(closed[q + arms] & ~closed[q] == 0 for q in labels(supports))
        host = {a for a in subsets(full(n), r) if independent(a, edge_masks)}
        parts = {}
        for face in host:
            parts.setdefault(face & supports, set()).add(face & old)
        full_degrees = degrees(host, n)
        slice_degrees = [0] * n
        mu = graph_query(full(n), closed)
        assert mu == arms
        status = set()
        slice_count = 0
        for packed in range(1 << arms):
            outside = packed << 2
            available = old
            for q in labels(outside):
                available &= ~closed[q]
            local_mu = size(available) - int(available & 3 == 3)
            assert size(outside) + local_mu >= mu
            k = r - size(outside)
            if k < 0:
                continue
            assert local_mu >= r + k
            predicted = {a for a in subsets(available, k) if a & 3 != 3}
            assert predicted == parts.get(outside, set())
            if k:
                status.add(available & 3)
                for a in predicted:
                    for x in labels(a):
                        slice_degrees[x] += 1
                slice_count += 1
        assert status == {0, 1, 2, 3}
        assert all(slice_degrees[i] == full_degrees[i] for i in labels(old))
        assert max(slice_degrees) == max(full_degrees)
        rng = Random(516 + arms)
        samples = [{a for a in host if a & (1 << x)} for x in (0, 2, arms + 2)]
        greedy = []
        for a in rng.sample(sorted(host), len(host)):
            if all(a & b for b in greedy):
                greedy.append(a)
        samples.append(set(greedy))
        for family in samples:
            initial = len(family)
            for q in labels(supports):
                bit, leaf = 1 << q, 1 << (q + arms)
                shifted = set()
                for a in family:
                    image = (a ^ bit) | leaf
                    shifted.add(image if a & bit and image not in family else a)
                family = shifted
            traces = {a & old for a in family}
            assert family <= host and len(family) == initial
            assert common(traces, n) or intersecting(traces)
        row = {"vertices": n, "arms_at_endpoints": [split, arms - split], "rank": r,
               "mu": mu, "rank_level_size": len(host), "maximum_star": max(full_degrees),
               "positive_rank_slices": slice_count}
        if r == 3:
            optimum, winning, stars, nodes = largest_intersecting(host, n)
            assert winning == stars
            assert (optimum, len(winning)) == ((55, 6) if arms == 6 else (78, 7))
            row.update(optimum=optimum, maximizers=len(winning), full_maximum_stars=len(stars),
                       search_nodes=nodes)
        summary.append(row)
    return summary


def obstructions():
    edges = [3, 6]
    pairs = [p for p in subsets(63, 2) if independent(p, edges)]

    def signed(pair):
        if pair & 7 == 0:
            return 1
        return -1 if pair & 7 == 2 or pair == 5 else 0

    scores = []
    for S in range(64):
        inside = sum(e & S == e for e in edges)
        if inside <= 1 and size(S) - inside >= 4:
            scores.append(sum(signed(p) for p in pairs if p & S == p))
    assert sum(map(signed, pairs)) == -1 and min(scores) == 0
    assert graph_query(63, neighbors(6, [(0, 1), (1, 2)])) == 4
    smaller = 0
    for n in (4, 5):
        all_edges = list(combinations(range(n), 2))
        for index in range(1 << len(all_edges)):
            graph = [all_edges[i] for i in labels(index)]
            if graph_query(full(n), neighbors(n, graph)) >= 4:
                assert len(graph) <= 1
                smaller += 1
    triples = [mask_of(map(int, word)) for word in ("024", "134", "035", "125")]
    assert intersecting(triples) and all(independent(a, (3, 12)) for a in triples)
    first = (triples[0] | triples[1]) & ~12
    second = (triples[2] | triples[3]) & ~3
    assert first == 19 and second == 44 and not first & second
    # Any two disjoint certificates force four distinct competing endpoints.
    valid = [a for a in range(1, 32) if independent(a, (3, 12))]
    erasures = []
    for edge in (3, 12):
        erasures.append([(a, b, (a | b) & ~edge) for a, b in combinations(valid, 2)
                         if (a | b) & edge == edge and a & b])
    assert all(p & q or not intersecting((a, b, u, v))
               for a, b, p in erasures[0] for u, v, q in erasures[1])

    graph = [(0, 1), (1, 2), (2, 3)] + [(x, x + 4) for x in range(4)]
    color = mask_of([0, 2, 5, 7])
    family = subsets(mask_of([4, 5, 7]), 2)
    assert graph_query(255, neighbors(8, graph)) == 4
    assert all(size(mask_of(edge) & color) == 1 for edge in graph)
    assert intersecting(family) and all(independent(a, [mask_of(e) for e in graph]) for a in family)
    assert all(not intersecting({a & side for a in family}) for side in (color, 255 ^ color))

    facets = (15, 23)
    host = level(facets, 2)
    eligible = [S for S in range(32) if size(S) >= 4 and set(subsets(S, 2)) <= host]
    assert tuple(eligible) == facets
    star = {a for a in host if a & 1}
    for f in facets:
        assert any(a & f == a and sum(a & g == a for g in eligible) == 1 for a in star)
    load = sum(sum(a & 1 for a in subsets(f, 2)) for f in eligible)
    assert load == 6 and len(star) == 4
    return {"signed_path_level": -1, "one_edge_subhost_scores": sorted(scores),
            "smaller_eligible_labelled_graphs": smaller,
            "unequal_tail_certificates": [list(labels(first)), list(labels(second))],
            "bipartite_corona": {"vertices": 8, "mu": 4, "color_classes_failing": 2},
            "adaptive_facet_cover": {"vertices": 5, "required_load": load, "actual_degree": len(star)}}


def greedy_family(rng, faces):
    selected = set()
    for a in rng.sample(sorted(faces), len(faces)):
        if all(a & b for b in selected):
            selected.add(a)
    return selected


def facet_checks():
    rng = Random(3129)
    common_checks = triangles = active_triangles = two_facets = 0
    exact_triangles = []
    boundary_majorities = []
    for r in (2, 3, 4, 5):
        base = full(2 * r)
        overlap = full(r)
        facets = [base]
        offset = 2 * r
        for i, shared in enumerate((overlap, 1 | (full(r - 1) << r), overlap)):
            facets.append(shared | (full(r + i) << offset))
            offset += r + i
        assert all(size(f & g) <= r and f & g & 1 for f, g in combinations(facets, 2))
        layers = [set(subsets(f, r)) for f in facets]
        host = set.union(*layers)
        star = {a for a in host if a & 1}
        multiplicities = Counter(a for layer in layers for a in layer)
        repeated = {a for a, freq in multiplicities.items() if freq > 1}
        for family in [star] + [greedy_family(rng, host) for _ in range(6)]:
            local = [family & layer for layer in layers]
            for a in sorted(repeated - family):
                incident = [i for i, layer in enumerate(layers) if a in layer]
                blocked = [i for i in incident if any(not a & b for b in local[i])]
                assert len(blocked) <= 1
                skip = blocked[0] if blocked else incident[0]
                for i in incident:
                    if i != skip:
                        local[i].add(a)
            assert all(intersecting(piece) for piece in local)
            correction = sum(multiplicities[a] - 1 for a in repeated)
            assert sum(map(len, local)) == len(family) + correction
            assert sum(comb(size(f) - 1, r - 1) for f in facets) - correction == len(star)
            assert len(family) <= len(star)
            common_checks += 1
        blocks = [full(r) << (i * r) for i in range(3)]
        facets = [blocks[i] | blocks[(i + 1) % 3] for i in range(3)]
        layers = [set(subsets(f, r)) for f in facets]
        host = set.union(*layers)
        D = comb(2 * r - 1, r - 1)
        if r % 2:
            majority = {a for a in host if 2 * size(a & blocks[0]) > r}
            assert len(majority) == 2 * D - 1 and not common(majority, 3 * r)
            assert intersecting(majority)
            boundary_majorities.append({"rank": r, "uncentered_maximum": len(majority)})
        if r <= 3:
            best, winners, stars, _ = largest_intersecting(host, 3 * r)
            assert best == 2 * D - 1 and stars <= winners
            assert (len(winners), len(stars)) == ((6, 6) if r == 2 else (12, 9))
            exact_triangles.append({"rank": r, "optimum": best, "maximizers": len(winners),
                                    "full_maximum_stars": len(stars)})
        for family in [greedy_family(rng, host) for _ in range(12)]:
            assert len(family) <= 2 * D - 1
            triangles += 1
            if not all(family & layer for layer in layers):
                continue
            directed = {}
            products_sum = 0
            for i, layer in enumerate(layers):
                local = family & layer
                numerators = []
                for j in range(3):
                    if i == j:
                        continue
                    block = facets[i] & facets[j]
                    portions = {a & block for a in local}
                    q = sum(any(a & p == p for p in portions) for a in layer)
                    assert 0 < q < 2 * D
                    directed[i, j] = q
                    numerators.append(q)
                contributions = numerators[0] * numerators[1]
                assert len(local) * 2 * D <= contributions
                products_sum += contributions
            assert all(directed[i, j] + directed[j, i] <= 2 * D for i, j in combinations(range(3), 2))
            assert products_sum < (2 * D) ** 2
            active_triangles += 1
        for c in range(r, 2 * r):
            d = 2 * r - c
            core, left = full(c), full(d) << c
            right = left << d
            host = level([core | left, core | right], r)
            for family in [set(a for a in host if a & 1), greedy_family(rng, host)]:
                images = Counter((a & core) | (a & left) | ((a & right) >> d) for a in family)
                doubles = {a for a, value in images.items() if value == 2}
                assert intersecting(images) and intersecting({a & core for a in doubles})
                assert len(images) <= D and len(doubles) <= D - comb(c - 1, r - 1)
                assert len(family) <= degrees(host, 4 * r - c)[0]
                two_facets += 1
    assert active_triangles
    return {"common_vertex_gluings": common_checks, "two_facet_foldings": two_facets,
            "triangle_families": triangles, "three_active_facets": active_triangles,
            "triangle_optima": exact_triangles, "odd_block_majorities": boundary_majorities}


def core_weights():
    rng = Random(889)
    count = 0
    for r, c in ((2, 3), (3, 4), (4, 5), (5, 6)):
        target = 2 * r + c - 3
        ground = target + 3
        core = full(c)
        # Fix the maximal Boolean family and its weights before choosing hosts.
        for trial in range(4):
            if trial == 0:
                seeds = [1 | (1 << j) for j in range(1, c)] + [core ^ 1]
            else:
                seeds = greedy_family(rng, range(1, core + 1))
            game = {s for s in range(core + 1) if any(s & a == a for a in seeds)}
            for a in range(1, core + 1):
                if all(a & b for b in game):
                    game.add(a)
            assert intersecting(game) and all((s in game) != ((s ^ core) in game) for s in range(core + 1))
            weights = [0] * c
            for s in range(1, core + 1):
                coefficient = sum((-1) ** (size(s & a) % 2) for a in game)
                weights[s.bit_length() - 1] += 4 * coefficient ** 2
            denominator = 4 ** c
            assert sum(weights) == denominator
            for extra in (0, 1):
                for multiple in (1, 3):
                    facets = [random_facet(rng, ground, target + extra) for _ in range(multiple)]
                    host = level(facets, r)
                    histogram = Counter(a & core for a in host)
                    for trace in range(1, core + 1):
                        j = size(trace)
                        for i in labels(trace):
                            lower = histogram[trace ^ (1 << i)]
                            if j <= r:
                                assert (target + extra - r - c + j) * histogram[trace] <= (r - j + 1) * lower
                            if j >= 2:
                                assert histogram[trace] <= lower
                    selected = sum(histogram[a] for a in game)
                    assert selected * denominator <= sum(w * d for w, d in zip(weights, degrees(host, c)))
                    count += 1
    below = Counter(a & 31 for a in subsets(full(9), 4))
    assert below[3] == 6 and below[1] == 4
    return {"weighted_core_queries": count, "simplex_witness": {"r": 4, "c": 5, "m": 9,
            "fixed_pair_trace": below[3], "fixed_singleton_trace": below[1]}}


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    result = {
        "field_prime": PRIME,
        "sampling_and_avoidance": sampling(),
        "exhaustive_five_label_sampling": exhaustive_sampling(),
        "two_host_levels": couplings(),
        "two_point_covers": two_point_allocations(),
        "independent_exception_comparisons": independent_exceptions(),
        "fractional_star_ownership": ownership(),
        "triple_classification": triple_classification(),
        "residual_pair_transversals": residual_transversals(),
        "induced_graph_triples": graph_triples(),
        "clique_block_padding": mixed_padding(),
        "mixed_two_point_allocations": mixed_cover_queries(),
        "bag_specialization": bag_checks(),
        "clique_plus_isolates": clique_traces(),
        "one_residual_edge_trees": trees(),
        "obstructions": obstructions(),
        "overlapping_facets": facet_checks(),
        "small_intersecting_cores": core_weights(),
    }
    directory = ROOT / "verification"
    directory.mkdir(exist_ok=True)
    output = directory / "verification_summary.json"
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", dir=directory, encoding="ascii", delete=False) as stream:
            temporary = Path(stream.name)
            json.dump(result, stream, sort_keys=True, indent=2)
            stream.write("\n")
        temporary.chmod(0o644)
        temporary.replace(output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    print("All finite checks passed. Wrote verification/verification_summary.json")


if __name__ == "__main__":
    main()
