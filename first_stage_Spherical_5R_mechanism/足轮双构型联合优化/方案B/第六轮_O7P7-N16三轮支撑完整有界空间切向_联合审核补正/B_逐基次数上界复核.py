"""Read original signed halfplanes and call counts only. No clipping, pose or optimization."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path
import json, sys

src = Path(sys.argv[1])
records = json.loads((src/'B_阈值原证书.json').read_bytes())
attempts = Counter()
totals = Counter()
rows = []
for line in (src/'B_活动基逐次.jsonl').open(encoding='utf8'):
    domain, query, tag, n = json.loads(line)
    totals[domain] += 1
    assert totals[domain] == n
    attempts[domain,query,tag] += 1

def integer_row(row):
    nums = list(map(Fraction, row))
    den = lcm(*(x.denominator for x in nums))
    return tuple(int(x*den) for x in nums)

def rank_mod(rows, prime=1000003):
    pivots = {}
    for row in rows:
        row = [v % prime for v in row]
        for j in sorted(pivots):
            if row[j]:
                m = row[j]
                row = [(x-m*y) % prime for x,y in zip(row,pivots[j])]
        j = next((i for i,x in enumerate(row) if x),None)
        if j is None:
            continue
        inv = pow(row[j],-1,prime)
        pivots[j] = [x*inv % prime for x in row]
    return len(pivots)

def max_common(dim, prior):
    # If two distinct points share these box faces at least one coordinate varies.
    # Restrict all previous halfplanes to that cube face. Augmented row rank
    # over a prime field is a lower bound for rational rank. Two distinct
    # points in f free coordinates require augmented rank <= f-1.
    m = dim-1
    for side in product((-1,0,1), repeat=dim):
        free = [i for i,v in enumerate(side) if v==0]
        f = len(free)
        if not f:
            continue
        relevant = []
        for row in prior:
            c = row[0]+sum(v*y for v,y in zip(side,row[1:]))
            co = [row[i+1] for i in free]
            if abs(c)<=sum(map(abs,co)):
                relevant.append((c,*co))
        fixed = dim-f
        for k in range(len(relevant),m-fixed,-1):
            if any(rank_mod(sub)<=f-1 for sub in combinations(relevant,k)):
                m=fixed+k
                break
    return m

counted=Counter()
subtests=Counter()
for record in records:
    domain=record['domain']; query=record['case']['id']
    for cert in record['certificates']:
        dim=cert['dimension']; prior=[]
        for key,rr in cert['halfplanes']:
            tag=cert['side']+'_'+key+'_pair'
            n=attempts[domain,query,tag]
            if n:
                m=max_common(dim,prior)
                cap=comb(m,dim-1)
                counted[domain]+=n
                subtests[domain]+=n*cap
                rows.append(dict(domain=domain,query=query,side=cert['side'],cut=key,pairs=n,dim=dim,shared_faces_upper=m,inner_combinations_per_pair_upper=cap))
            r=integer_row(rr)
            if abs(r[0])<=sum(map(abs,r[1:])):
                prior.append(r)
for domain in totals:
    assert counted[domain]==sum(n for (d,q,t),n in attempts.items() if d==domain and t.endswith('_pair'))
# Selfcheck: in each of 3 toy calls there are four initial box vertices,
# four crossing pairs at x>=0 (two shared-y edges), and no more strict
# crossing pairs at subsequent cuts (the y cut has at most one pair).
# Use a deliberately loose universal bound instead: in 2D with <=7 processed
# halfplanes and a bounded convex polygon there are <=7 vertices at any
# cut, <=floor(7^2/4)=12 crossing pairs and <=7 singleton normal checks
# per pair. 3 clips with 2,4,3 cuts respectively.
self_upper=3*4+9*12*(1+7)
result=dict(ledger=dict(totals),pairs=dict(counted),inner_tests_upper=dict(subtests),
    units_before_selfcheck_upper={d:totals[d]+subtests[d] for d in totals},
    one_unassigned_selfcheck_upper=self_upper,
    per_domain_even_if_all_selfcheck_charged={d:totals[d]+subtests[d]+self_upper for d in totals},
    all_domains_combined_upper=sum(totals.values())+sum(subtests.values())+self_upper,
    rows=rows)
print(json.dumps(result,ensure_ascii=False,indent=2))
