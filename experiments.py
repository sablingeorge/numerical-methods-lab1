import argparse
from collections import Counter
from fractions import Fraction
import json
from math import log10
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
from time import perf_counter_ns

from lab1 import (
    K,
    count_fastpow,
    count_iter,
    count_naive,
    count_sp_fastpow,
    count_sp_iter,
    count_sp_naive,
    sparse_exponents,
)

FULL = (count_naive, count_fastpow, count_iter)
SPARSE = (count_sp_naive, count_sp_fastpow, count_sp_iter)
FUNCTIONS = {function.__name__: function for function in (*FULL, *SPARSE)}
FULL_SIZES = (100, 300, 1000, 3000, 10**4)
SPARSE_SIZES = (10**3, 10**5, 10**7, 10**9, 10**12, 10**15)
CHECKS = ((2, 7, 4, 2), (2, 7, 3, 0), (3, 11, 1, 1), (0, 7, 0, 1), (0, 7, 1, 1))
SELECTED = (
    (2, 7, 3), (2, 7, 4), (3, 11, 1), (0, 7, 0), (0, 7, 1),
    (3, 13, 2), (5, 17, 4), (1, 17, 1), (16, 17, 16), (0, 17, 16),
)
LIMIT = 60


def neighbors(point):
    a, b, c = point
    for step in (-1, 1):
        yield f"a{step:+}", ((a + step) % b, b, c)
    for step in (-1, 1):
        modulus = b + step
        if modulus >= 2:
            yield f"b{step:+}", (a % modulus, modulus, c % modulus)
    for step in (-1, 1):
        yield f"c{step:+}", (a, b, (c + step) % b)


def perturbation_size(point, neighbor):
    return max(Fraction(abs(new - old), max(abs(old), 1))
               for old, new in zip(point, neighbor))


def sensitivity(point, evaluate):
    value = evaluate(*point)
    changes = []
    for label, neighbor in neighbors(point):
        distance = perturbation_size(point, neighbor)
        if distance:
            other = evaluate(*neighbor)
            score = Fraction(abs(other - value), max(value, 1)) / distance
            changes.append({"label": label, "p": neighbor, "N": other, "S": str(score)})
    maximum = max((Fraction(change["S"]) for change in changes), default=Fraction(0))
    return {"p": point, "N": value, "neighbors": changes, "kappa": str(maximum)}


def frequencies(a, b):
    counts = [0] * b
    residue = 1
    for _ in range(b):
        counts[residue] += 1
        residue = residue * a % b
    return counts


def full_analysis():
    by_pair = {(a, b): frequencies(a, b) for b in range(2, 52) for a in range(b)}

    def evaluate(a, b, c):
        return by_pair[a, b][c]

    perturbations = [
        sensitivity((a, b, c), evaluate)
        for b in (7, 11, 13, 17)
        for a in (2, 3, 5)
        for c in range(b)
    ]
    zero_cases = (((2, 7, 3), "c+1"), ((3, 13, 2), "a-1"), ((3, 11, 7), "b-1"))
    zero_jumps = []
    for point, label in zero_cases:
        row = sensitivity(point, evaluate)
        jump = next(change for change in row["neighbors"] if change["label"] == label)
        assert row["N"] == 0 < jump["N"]
        zero_jumps.append({"p": point, "N": row["N"], "jump": jump})

    histogram = Counter()
    fractions = []
    maximizers = []
    maximum = Fraction(-1)
    stable = None
    for b in range(2, 51):
        changed = Counter()
        for a in range(b):
            for c, value in enumerate(by_pair[a, b]):
                point = (a, b, c)
                histogram[value] += 1
                peak = Fraction(0)
                changed_groups = set()
                for label, neighbor in neighbors(point):
                    other = evaluate(*neighbor)
                    if other != value:
                        changed_groups.add(label[0])
                        score = Fraction(abs(other - value), max(value, 1))
                        peak = max(peak, score / perturbation_size(point, neighbor))
                changed.update(changed_groups)
                changed["any"] += bool(changed_groups)
                if peak > maximum:
                    maximum = peak
                    maximizers = [point]
                elif peak == maximum:
                    maximizers.append(point)
                if stable is None and b >= 3 and peak == 0:
                    stable = point
        fractions.append({"b": b, "counts": dict(changed), "total": b * b})

    return {
        "perturbations": perturbations,
        "selected": [sensitivity(point, evaluate) for point in SELECTED],
        "zero_jumps": zero_jumps,
        "histogram": dict(sorted(histogram.items())),
        "fractions": fractions,
        "maximizers": [sensitivity(point, evaluate) for point in maximizers],
        "stable": sensitivity(stable, evaluate),
    }


def verify():
    full = []
    for a, b, c, expected in CHECKS:
        residues = [pow(a, y, b) for y in range(b)]
        solutions = [y for y, residue in enumerate(residues) if residue == c]
        answers = [function(a, b, c) for function in FULL]
        assert answers == [len(solutions)] * 3
        full.append({"p": (a, b, c), "pdf": expected, "answers": answers, "y": solutions,
                     "residues": residues})

    for b in range(2, 31):
        for a in range(b):
            counts = Counter(a**y % b for y in range(b))
            for c in range(b):
                assert all(function(a, b, c) == counts[c] for function in (*FULL, *SPARSE))
    sparse = []
    for b in (7, 499, 500, 501, 10**3, 10**4, 10**5):
        exponents = sparse_exponents(b)
        assert len(exponents) == min(b, K)
        assert exponents[0] == 0 and exponents[-1] == b - 1
        for a, c in ((0, 0), (1, 1), (2, 1), (b - 1, b - 1)):
            answers = [function(a, b, c) for function in SPARSE]
            assert len(set(answers)) == 1
            sparse.append({"p": (a, b, c), "size": len(exponents), "answers": answers})
    return full, sparse


def workload(function, b):
    if function is count_naive:
        return b * (b - 1) // 2
    if function is count_sp_naive:
        return sum(sparse_exponents(b))
    return b - 1


def measure_one(function, a, b, c, batch):
    started = perf_counter_ns()
    for _ in range(batch):
        answer = function(a, b, c)
    return (perf_counter_ns() - started) / 1e9 / batch, answer


def run_worker(function, b, batch):
    process = subprocess.run(
        [sys.executable, __file__, "--worker", function.__name__, str(b), str(batch)],
        capture_output=True, text=True, check=True, timeout=LIMIT,
    )
    return json.loads(process.stdout)


def benchmark_row(function, b, previous):
    prediction = None
    if previous and function not in (count_fastpow, count_sp_fastpow):
        prediction = previous["seconds"] * workload(function, b) / workload(function, previous["b"])
    if prediction is not None and prediction > LIMIT:
        return {"b": b, "estimate_seconds": prediction, "anchor": previous["b"], "status": "estimated"}

    batch = min(2000, max(1, int(0.012 / prediction))) if prediction else 1
    if function in (count_fastpow, count_sp_fastpow) or previous is None:
        trial, _ = run_worker(function, b, 1)
        batch = min(2000, max(1, int(0.012 / trial)))

    repeats = 1 if prediction and prediction > 8 else 3 if prediction and prediction > 0.4 else 5
    try:
        measurements = [run_worker(function, b, batch) for _ in range(repeats)]
    except subprocess.TimeoutExpired:
        return {"b": b, "estimate_seconds": prediction, "anchor": previous["b"] if previous else None,
                "status": "timeout"}
    times = [elapsed for elapsed, _ in measurements]
    answers = {answer for _, answer in measurements}
    assert len(answers) == 1
    return {"b": b, "seconds": median(times), "times": times, "batch": batch,
            "N": answers.pop(), "status": "measured"}


def benchmark(function, sizes):
    previous = None
    results = []
    for b in sizes:
        row = benchmark_row(function, b, previous)
        results.append(row)
        if row["status"] == "measured":
            previous = row
        seconds = row.get("seconds", row.get("estimate_seconds"))
        timing = f"{seconds:.4g} s" if seconds is not None else "over 60 s"
        print(f'{function.__name__:16} b={b:>16} {row["status"]:>9}  {timing}', flush=True)
    return results


def log_slope(rows):
    samples = [(log10(row["b"]), log10(row["seconds"])) for row in rows if row["status"] == "measured"]
    avg_x = sum(x for x, _ in samples) / len(samples)
    avg_y = sum(y for _, y in samples) / len(samples)
    return sum((x - avg_x) * (y - avg_y) for x, y in samples) / sum((x - avg_x)**2 for x, _ in samples)


def run(destination):
    full_times = {function.__name__: benchmark(function, FULL_SIZES) for function in FULL}
    sparse_times = {function.__name__: benchmark(function, SPARSE_SIZES) for function in SPARSE}
    naive_anchor = next(row for row in reversed(full_times["count_naive"]) if row["status"] == "measured")
    anchor_workload = workload(count_naive, naive_anchor["b"])
    projection = naive_anchor["seconds"] * workload(count_naive, 10**5) / anchor_workload
    full_checks, sparse_checks = verify()
    results = {
        "environment": {"system": platform.platform(), "python": platform.python_version(),
                        "implementation": platform.python_implementation()},
        "full_times": full_times,
        "sparse_times": sparse_times,
        "full_slopes": {name: log_slope(rows) for name, rows in full_times.items()},
        "full_naive_projection": projection,
        "full_checks": full_checks,
        "sparse_checks": sparse_checks,
        "full_analysis": full_analysis(),
        "sparse_sensitivity": [
            sensitivity((a, b, 1), count_sp_fastpow)
            for b in (10**6, 10**9, 10**12)
            for a in (2, b - 1)
        ],
        "sparse_c1": [{"a": a, "N": count_sp_fastpow(a, 10**12, 1)}
                      for a in (0, 1, 2, 3, 10**12 - 1)],
    }
    destination.write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        _, _, name, modulus, batch = sys.argv
        print(json.dumps(measure_one(FUNCTIONS[name], 2, int(modulus), 1, int(batch))))
        return
    parser = argparse.ArgumentParser(description="Run lab 1 and save timings and sensitivity results.")
    parser.add_argument("--output", type=Path, default=Path("results.json"))
    run(parser.parse_args().output)


if __name__ == "__main__":
    main()
