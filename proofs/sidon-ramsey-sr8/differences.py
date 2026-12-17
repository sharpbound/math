"""Independent positive-difference verification of a Sidon partition."""
import hashlib
import itertools
import json
import sys
from pathlib import Path


def check(path):
    raw = Path(path).read_bytes()
    doc = json.loads(raw)
    parts = doc['parts']
    if set(doc) != {'parts'} or type(parts) is not list or not 1 <= len(parts) <= 8:
        raise ValueError('bad parts')
    total = 0
    points = []
    for i, group in enumerate(parts, 1):
        if type(group) is not list or not group or any(type(x) is not int for x in group):
            raise ValueError('bad class')
        points.extend(group)
        seen = {}
        for a, b in itertools.combinations(sorted(group), 2):
            d = b - a
            if d in seen:
                raise ValueError(f'class {i}: repeated difference {d}: {seen[d]} and {(a,b)}')
            seen[d] = (a,b)
        total += len(seen)
    if sorted(points) != list(range(1, len(points) + 1)):
        raise ValueError('not a partition of [1,N]')
    print(path, 'N', len(points), 'score', len(points)+1, 'sizes', list(map(len, parts)),
          'differences', total, 'SHA-256', hashlib.sha256(raw).hexdigest())


if __name__ == '__main__':
    for arg in sys.argv[1:] or ['incumbent_83.json']:
        check(arg)
