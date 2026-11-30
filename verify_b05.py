"""Exact, standard-library verification of the B05 finite constructions."""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import comb


def cell(b, n=4):
    return tuple(int(i == (n-1 if b else 0)) for i in range(n))


def path(bits, n):
    u,v,w,z = bits
    if n == 28:
        return (1,1,1)+cell(u)+cell(v)+cell(u)+(1,)+cell(w)+cell(z)+cell(w)
    if n == 21:
        return (cell(u,2)+cell(v,7)+cell(u,2)+cell(w,2)+cell(z,7)+cell(w,2))[1:]
    raise ValueError(n)


def count_runs(x, k):
    return sum(not any(x[i:i+k]) and (i == 0 or x[i-1] == 1)
               for i in range(len(x)-k+1))


def event(x, k):
    return int(count_runs(x,k)>0)


def longest(x):
    m=c=0
    for b in x:
        c=0 if b else c+1
        m=max(m,c)
    return m


def law(group, func):
    return {k:F(v,len(group)) for k,v in Counter(map(func,group)).items()}


def projections(A,B):
    n=len(A[0]); nr=nt=0
    for i in range(n):
        for j in range(i+1,n+1):
            assert law(A,lambda x:sum(x[i:j])) == law(B,lambda x:sum(x[i:j]))
            nr+=1
    for I in combinations(range(n),3):
        assert law(A,lambda x:tuple(x[i] for i in I)) == law(B,lambda x:tuple(x[i] for i in I))
        nt+=1
    return nr,nt


def exact_rank(rows):
    pivots={}
    for row in rows:
        a=list(map(F,row))
        for j,v in sorted(pivots.items()):
            if a[j]:
                z=a[j]; a=[x-z*y for x,y in zip(a,v)]
        j=next((j for j,x in enumerate(a) if x),None)
        if j is not None:
            pivots[j]=[x/a[j] for x in a]
    return len(pivots)


def main():
    bits=list(product((0,1),repeat=4))
    groups=[[b for b in bits if sum(b)%2==q] for q in (0,1)]
    for n,k in ((28,6),(21,7)):
        X=[path(b,n) for b in bits]
        A,B=[[path(b,n) for b in g] for g in groups]
        assert len(set(X))==16
        nr,nt=projections(A,B)
        idx=[next(i for i in range(n) if all(x[i]==b[j] for x,b in zip(X,bits))) for j in range(4)]
        for i in range(n):
            vals=[x[i] for x in X]
            assert len(set(vals))==1 or any(all(x[i]==(b[j]^s) for x,b in zip(X,bits)) for j in range(4) for s in (0,1))
        assert [sum(event(x,k) for x in g) for g in (A,B)]==[4,8]
        assert [sum(count_runs(x,k) for x in g) for g in (A,B)]==[8,8]
        assert all(longest(x)<=k for x in X)
        rows=[[int(tuple(b[j] for j in I)==a) for b in bits] for I in combinations(range(4),3) for a in product((0,1),repeat=3)]
        assert exact_rank(rows)==15
        null=[(-1)**sum(b) for b in bits]
        assert all(sum(a*v for a,v in zip(row,null))==0 for row in rows)
        for theta in (F(-1),F(-1,2),F(0),F(1,2),F(1)):
            wts=[(1+theta*(-1)**sum(b))/16 for b in bits]
            assert sum(wts)==1 and min(wts)>=0
            assert all(sum(a*w for a,w in zip(row,wts))==F(1,8) for row in rows)
            assert sum(w*event(x,k) for w,x in zip(wts,X))==(3-theta)/4
            assert sum(w*int(b[0]!=b[1] and b[2]!=b[3]) for w,b in zip(wts,bits))==(1+theta)/4
            assert sum(w*int(all(bi==0 for bi in b)) for w,b in zip(wts,bits))==(1+theta)/16
        print(f'{n} days: {nr} intervals, {nt} triples, 16 distinct paths, rank 15/16; bit dates {[i+1 for i in idx]}; endpoints 1/2 and 1; 5 rational theta checks PASS')
        if n==28:
            counts=[sum(event((x+y)[s:s+n],k) for x,y in product(g,repeat=2) for s in range(n)) for g in (A,B)]
            assert [F(c,8*8*n) for c in counts]==[F(4,7),F(3,4)]
            print(f'Stationary phase: {counts}/1792 = 4/7, 3/4; PASS')
            print('Longest run counts:',[dict(sorted(Counter(longest(x) for x in g).items())) for g in (A,B)])
    Ds=([(0,0,0),(1,1,1)],[(1,0,0),(0,1,0),(0,0,1),(1,1,1)])
    def many(D,U):
        return (1,)+tuple(v for d,u in zip(D,U) for v in (cell(u)+cell(u^d)+cell(u)+(1,)))
    G=[[many(D,U) for D in g for U in product((0,1),repeat=3)] for g in Ds]
    nr,nt=projections(*G)
    assert [F(sum(event(x,6) for x in g),len(g)) for g in G]==[F(1,2),F(1)]
    print(f'K=3: {nr} intervals, {nt} triples, sharp endpoints 1/2, 1; PASS')
    assert max((F(3,4)-p)**2 for p in (F(1,2),F(1)))==F(1,16)
    print('Minimax probability regret = 1/16 at q=3/4; PASS')

if __name__=='__main__': main()
