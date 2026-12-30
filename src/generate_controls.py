"""Regenerate the 200 control inputs, with the standard library alone."""
from random import Random


def longest_cycle(perm):
    """Largest number of black edges in a cycle of the breakpoint graph."""
    labels = [0]
    for x in perm:
        a, b = 2 * abs(x) - 1, 2 * abs(x)
        labels.extend((a, b) if x > 0 else (b, a))
    labels.append(2 * len(perm) + 1)
    position = {a: i for i, a in enumerate(labels)}
    gray = [position[a ^ 1] for a in labels]
    unseen = set(range(len(gray)))
    longest = 0
    while unseen:
        x = min(unseen)
        length = 0
        while x in unseen:
            unseen -= {x, x ^ 1}
            length += 1
            x = gray[x ^ 1]
        longest = max(longest, length)
    return longest


def controls():
    rng = Random(2026112600)
    for n in (11, 12, 14, 16):
        remaining = [25, 25]
        while any(remaining):
            p = list(range(1, n + 1))
            rng.shuffle(p)
            signed = [x if rng.getrandbits(1) else -x for x in p]
            long_cycle = longest_cycle(signed) >= 12
            if remaining[long_cycle]:
                remaining[long_cycle] -= 1
                yield signed


if __name__ == '__main__':
    print('# Frozen 200 controls by longest cycle threshold, seed 2026112600.')
    for i, p in enumerate(controls(), 1):
        print(f'exato-2026112600-{i:06d}', 'previous', *p)
