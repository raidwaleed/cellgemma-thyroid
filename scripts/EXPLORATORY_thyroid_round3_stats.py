"""Round 3 analysis v1. Exact tests, with no network or access to previous outcomes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, lcm, prod

ALPHA = F(1, 20)
STRICT = F(1, 100)


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def signed_calls(text):
    """Match the raw parser. The first occurrence of a symbol determines its sign."""
    calls = {}
    for token in text.split():
        if len(token) > 1 and token[0] in "+-":
            calls.setdefault(token[1:].upper(), token[0])
    return {s: {g for g, sign in calls.items() if sign == s} for s in ("+", "-")}


def overlap(repeats, references):
    """Pool the three generations. Match each negative call to each external list."""
    require(set(repeats) == {0, 1, 2}, "missing repeat")
    require(len(references) == 12, "expected twelve external references")
    counts = [len(repeats[i]) for i in range(3)]
    hits = {line: sum(len(genes & src) for genes in repeats.values())
            for line, src in sorted(references.items())}
    slots = len(references) * sum(counts)
    return dict(down_by_repeat=counts, reference_hits=hits, denominator=slots,
                overlap=str(F(sum(hits.values()), slots)) if slots else None)


def centered(values):
    """Twice the midrank minus n+1, i.e. #smaller minus #larger."""
    return [sum((v > u) - (v < u) for u in values) for v in values]


def exact(blocks, upper):
    """Convolve all within-line assignment sums with labelled multiplicities."""
    require(blocks, "no blocks")
    joint = Counter({F(0): 1})
    observed = F(0)
    for matrix in blocks:
        n = len(matrix)
        require(3 <= n <= 6 and all(len(row) == n for row in matrix), "bad block")
        require(all(isinstance(x, F) for row in matrix for x in row), "fractions required")
        observed += sum(matrix[i][i] for i in range(n))
        dist = Counter(sum(matrix[i][j] for i, j in enumerate(order))
                       for order in permutations(range(n)))
        nxt = Counter()
        for a, cnt in joint.items():
            for b, ways in dist.items():
                nxt[a + b] += cnt * ways
        joint = nxt
    total = prod(factorial(len(b)) for b in blocks)
    require(sum(joint.values()) == total and joint[observed] > 0, "enumeration failure")
    count = sum(freq for k, freq in joint.items() if (k >= observed if upper else k <= observed))
    extreme = max(joint) if upper else min(joint)
    # Independently traverse all assignments on a common integer scale, by columns.
    scale = lcm(*(x.denominator for b in blocks for row in b for x in row))
    distributions = []
    for b in blocks:
        m = [[int(x * scale) for x in row] for row in b]
        distributions.append([sum(m[i][j] for j, i in enumerate(order))
                              for order in permutations(range(len(m)))])
    scores = [sum(parts) for parts in product(*distributions)]
    sign = 1 if upper else -1
    verify_count = sum(sign * (v - scores[0]) >= 0 for v in scores)
    require(scores[0] == observed * scale and len(scores) == total and verify_count == count
            and scores.count(int(extreme * scale)) == joint[extreme], "integer cross-check failed")
    return observed, count, total, F(joint[extreme], total)


def decision(count, total, secondary=False, attainable=None):
    """The secondary decision never enters the primary test."""
    require(0 < count <= total, "impossible tail count")
    p = F(count, total)
    if secondary:
        require(attainable is not None, "need tied support")
        if attainable > ALPHA:
            return "NO VERDICT"
        return "SECONDARY SIGNAL" if p <= ALPHA else "NOT SUPPORTED"
    if F(1, total) > ALPHA:
        return "NO VERDICT"
    return "PASS" if p <= STRICT else "SUGGESTIVE" if p <= ALPHA else "NOT SUPPORTED"


def finish(blocks, secondary, detail):
    if not blocks:
        return dict(verdict="NO VERDICT", reason="no eligible line", lines=detail, p=None)
    obs, count, total, attainable = exact(blocks, upper=secondary)
    if secondary:
        obs /= len(blocks)
    return dict(verdict=decision(count, total, secondary, attainable), statistic=str(obs),
                tail="upper" if secondary else "lower", count=count, total=total,
                p=str(F(count, total)), minimum_with_ties=str(attainable), lines=detail)


def rank_matrix(ids, cases, ranks):
    """Keys are prediction IDs (rows), then measured response IDs (columns)."""
    require(isinstance(ranks, dict) and set(ranks) == set(ids), "missing or extra predictions")
    matrix = []
    for i in ids:
        size = int(cases[i]["panel_size"])
        row = ranks[i]
        require(isinstance(row, dict) and set(row) == set(ids), "missing or extra outcomes")
        require(size in (146, 147) and all(type(x) is int and 1 <= x <= size
                                           for x in row.values()), "invalid rank")
        matrix.append([F(row[j], size) for j in ids])
    return matrix


def association(x, y):
    """Line contribution. With untied data the diagonal sum equals Spearman's rho."""
    n = len(x)
    require(n == len(y) and n >= 3, "invalid line")
    den = n * (n*n - 1) // 3
    return [[F(a*b, den) for b in centered(y)] for a in centered(x)]


def score(cases, features, gates, ranks):
    """Validate complete case flow. Only the matched diagonal supplies the secondary outcome."""
    require(set(gates) == set(features) == set(cases), "case accounting mismatch")
    by_line = defaultdict(list)
    for i, case in sorted(cases.items()):
        by_line[case["line"]]
        require(gates[i] in ("PASS", "G3_FAIL", "G0_FAIL", "G1_FAIL"), "invalid gate")
        if gates[i] == "PASS":
            by_line[case["line"]].append(i)
    require(set(ranks) == {line for line, ids in by_line.items() if len(ids) >= 3},
            "need precisely the qualifying line matrices")
    blocks, secondary, info, details = [], [], {}, {}
    for line, ids in sorted(by_line.items()):
        info[line] = dict(informative=ids)
        if len(ids) < 3:
            details[line] = dict(reason="fewer than three informative drugs")
            continue
        require(len({cases[i]["drug"] for i in ids}) == len(ids), "duplicate drug")
        matrix = rank_matrix(ids, cases, ranks[line])
        blocks.append(matrix)
        matched = {i: matrix[j][j] for j, i in enumerate(ids)}
        info[line]["matched_percentiles"] = {i: str(p) for i, p in matched.items()}
        valid = [i for i in ids if features[i]["overlap"] is not None]
        d = details[line] = dict(used=valid, zero_down=[i for i in ids if i not in valid])
        if len(valid) < 3:
            d["reason"] = "fewer than three defined overlaps"
            continue
        x = [F(features[i]["overlap"]) for i in valid]
        y = [matched[i] for i in valid]
        require(all(0 <= t <= 1 for t in x), "invalid overlap")
        if len(set(x)) < 2 or len(set(y)) < 2:
            d["reason"] = "constant overlap or outcome"
            continue
        block = association(x, y)
        secondary.append(block)
        d["contribution"] = str(sum(block[k][k] for k in range(len(block))))
    return dict(gates=gates, primary=finish(blocks, False, info),
                overlap_test=finish(secondary, True, details))
