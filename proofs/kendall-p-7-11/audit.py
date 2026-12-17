"""Independent exhaustive upper bound; only symmetry is relabeling to identity."""
from itertools import permutations, combinations
from collections import Counter
import json

def bits(p):
    return sum(1<<i for i,(a,b) in enumerate(combinations(range(7),2)) if p.index(a)>p.index(b))

def lowbit(m):
    return (m&-m).bit_length()-1

pin=json.load(open('data/kendall_n7_d11_m8.json'))['permutations']
assert len(pin)==8 and all(sorted(p)==list(range(7)) for p in pin)
print('pinned distances', Counter((bits(p)^bits(q)).bit_count() for p,q in combinations(pin,2)))
assert min((bits(p)^bits(q)).bit_count() for p,q in combinations(pin,2))>=11
V=[v for p in permutations(range(7)) if (v:=bits(p)).bit_count()>=11]
assert len(V)==2520
A=[sum(1<<j for j,y in enumerate(V) if (x^y).bit_count()>=11) for x in V]
even=sum(1<<i for i,x in enumerate(V) if x.bit_count()%2==0)
print('N(id) even',even.bit_count(),flush=True)
hist=Counter()
def extend(c,k):
    while c.bit_count()>=k:
        i=lowbit(c); c^=1<<i
        if k==1 or extend(c&A[i],k-1):return True
    return False

def visit(c,h,k):
    if not k:
        hist[h.bit_count()]+=1
        if extend(h,4):raise ValueError('9-clique exists')
        return
    while c.bit_count()>=k:
        i=lowbit(c); c^=1<<i
        visit(c&A[i],h&A[i],k-1)
visit(even,(1<<len(V))-1,4)
print('5-cliques even incl identity',sum(hist.values()),'common neighborhoods',sorted(hist.items()))
print('No 9-clique; P(7,11)=8')
