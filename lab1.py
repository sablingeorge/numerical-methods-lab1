K = 500


def _validate(a: int, b: int, c: int) -> None:
    if not (b >= 2 and 0 <= a < b and 0 <= c < b):
        raise ValueError("Expected b >= 2 and 0 <= a, c < b")


def _power_naive(a: int, y: int, b: int) -> int:
    residue = 1
    for _ in range(y):
        residue = residue * a % b
    return residue


def sparse_exponents(b: int) -> tuple[int, ...]:
    return tuple(dict.fromkeys(i * (b - 1) // (K - 1) for i in range(K)))


def count_naive(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    return sum(_power_naive(a, y, b) == c for y in range(b))


def count_fastpow(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    return sum(pow(a, y, b) == c for y in range(b))


def count_iter(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    residue = 1
    count = 0
    for _ in range(b - 1):
        count += residue == c
        residue = residue * a % b
    return count + (residue == c)


def count_sp_naive(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    return sum(_power_naive(a, y, b) == c for y in sparse_exponents(b))


def count_sp_fastpow(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    return sum(pow(a, y, b) == c for y in sparse_exponents(b))


def count_sp_iter(a: int, b: int, c: int) -> int:
    _validate(a, b, c)
    selected = set(sparse_exponents(b))
    residue = 1
    count = 0
    for y in range(b - 1):
        count += y in selected and residue == c
        residue = residue * a % b
    return count + (residue == c)
