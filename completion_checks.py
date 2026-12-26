#!/usr/bin/env python3
"""Exact, independent implementation for Positive Completion of Four-Planes
in the Tree Amplituhedron. Python 3.10+, standard library only.

python3 completion_checks.py example
python3 completion_checks.py exhaustive
python3 completion_checks.py walk
python3 completion_checks.py signs
python3 completion_checks.py all

complete(V) takes a list of integer column four-tuples in the orientation of
(1). It returns two row matrices C and Z. All column indices below start at
zero. Assertions are part of the verification. No floating point is used.
"""
from collections import Counter
from itertools import combinations, product
from math import comb, gcd, lcm
from random import Random
import argparse

if not __debug__:
    raise RuntimeError("Run without -O to enable the checks.")

ID = [tuple(int(i == j) for i in range(4)) for j in range(4)]
EXAMPLE = [(1,0,0,0), (0,1,0,-1), (0,0,0,1), (-1,-2,-1,-1),
           (0,0,1,0), (1,1,-1,0), (-1,-1,-1,-1), (-2,-1,2,1)]


def det(M):
    """Bareiss elimination with row pivoting."""
    a = [list(row) for row in M]
    n = len(a)
    if not n:
        return 1
    sign = prev = 1
    for i in range(n-1):
        if not a[i][i]:
            t = next((j for j in range(i+1, n) if a[j][i]), None)
            if t is None:
                return 0
            a[i], a[t] = a[t], a[i]
            sign = -sign
        pivot = a[i][i]
        for row in a[i+1:]:
            v = row[i]
            for j in range(i+1, n):
                row[j] = (pivot*row[j] - v*a[i][j]) // prev
        prev = pivot
    return sign*a[-1][-1]


def br(a, b, c, d):
    x,y,z,w = a
    p,q,r,s = b
    e,f,g,h = c
    i,j,k,l = d
    return ((x*q-y*p)*(g*l-h*k) - (x*r-z*p)*(f*l-h*j)
            + (x*s-w*p)*(f*k-g*j) + (y*r-z*q)*(e*l-h*i)
            - (y*s-w*q)*(e*k-g*i) + (z*s-w*r)*(e*j-f*i))


def add(a, x, b, y):
    return tuple(a*u + b*v for u,v in zip(x,y))


def scale(x, b):
    return tuple(v*b for v in x)


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def primitive(row):
    g = gcd(*row)
    assert g
    return tuple(x//g for x in row)


def changes(xs):
    last = count = 0
    for x in xs:
        if x:
            count += (last*x < 0)
            last = x
    return count


def alternate(V):
    return [scale(x, (-1)**j) for j,x in enumerate(V)]


def anchor(V):
    a,b,c = V[:3]
    return [br(a,b,c,x) for x in V[3:]]


def flips(V):
    """Return the flip count iff both tests hold in the supplied orientation."""
    n = len(V)
    for j in range(2,n-1):
        for i in range(j-1):
            if br(V[i], V[i+1], V[j], V[j+1]) <= 0:
                return None
    r = changes(anchor(V))
    eps = (-1)**(r+1)
    for i in range(1,n-2):
        if eps*br(V[i],V[i+1],V[-1],V[0]) <= 0:
            return None
    return r


def minors(rows, n):
    return [det([[x[j] for j in J] for x in rows])
            for J in combinations(range(n), len(rows))]


def orthogonal(V, W):
    return all(not dot(v,w) for v in zip(*V) for w in W)


def check_weak(V, W, r):
    assert len(W) == r and all(len(w) == len(V) for w in W)
    assert orthogonal(V, W)
    vals = minors(W, len(V))
    assert min(vals) >= 0 and max(vals) > 0


class Retry(Exception):
    """A first contact needed by the recursion is degenerate."""


def weak(V, r, stats, rng):
    """Compute a nonnegative witness, clearing only positive scales."""
    assert flips(V) == r
    if not r:
        return []
    # Reduce column sizes. For a relation on V_i/g_i divide its i-th
    # coefficient by g_i and clear denominators to get a relation on V.
    factors = [gcd(*x) for x in V]
    U = [tuple(a//g for a in x) for x,g in zip(V,factors)]
    try:
        W = slide(U, r, stats, rng)
    except Retry:
        stats['child perturbations'] += 1
        W = strict(U, r, stats, rng)
    multiple = lcm(*factors)
    return [primitive([z*(multiple//g) for z,g in zip(w,factors)]) for w in W]


def slide(V, r, stats, rng):
    """One step from Section 4. We check local nonvanishing as needed,
    so unrelated zero brackets and later ties need no perturbation."""
    n = len(V)
    a,b0,e = V[:3]
    N,D,j = 0,0,None
    tie = False
    for i in range(3,n-1):
        c,d = V[i:i+2]
        v = -br(a,e,c,d)
        if not v:
            raise Retry
        if v < 0:
            continue
        u = br(a,b0,c,d)
        if j is None or u*D < N*v:
            N,D,j,tie = u,v,i,False
        elif u*D == N*v:
            tie = True
    if tie:
        raise Retry
    if j is None:
        stats['deletions'] += 1
        W = weak([a]+V[2:], r, stats, rng)
        return [w[:1]+(0,)+w[1:] for w in W]

    # Contact at N/D. B=D*b(t_*), J=K*I in the notation of (5).
    c,d = V[j:j+2]
    L,R = V[2:j],V[j+2:]
    K = br(b0,e,c,d)
    P,Q = -br(a,b0,d,e), br(a,b0,c,e)
    B = add(D,b0,N,e)
    J = add(K,a,1,B)
    assert min(K,N,D) > 0 and J == add(P,c,Q,d)
    hL = [br(B,x,c,d) for x in L]
    hR = [br(B,x,c,d) for x in R]
    if not P or not Q or not all(hL+hR):
        raise Retry
    ell,m = changes(hL), changes(hR)
    sig,eps = (-1)**(ell+1),(-1)**(r+1)
    assert P*sig > 0 and Q*sig > 0 and r == ell+m+1
    assert not R or (-1)**(m+1) == eps*sig
    assert changes(hL+hR+[-eps]) == r
    assert changes([1]+[Q*x for x in hR]+[eps*Q*x for x in hL]) == r
    for x,h in zip(L+R,hL+hR):
        assert K*br(a,x,c,d) == -h
        assert K*br(a,B,c,x) == Q*h
        assert K*br(a,B,d,x) == -P*h
    stats['contacts'] += 1
    stats['two positive ranks'] += bool(ell and m)
    stats['empty right arc'] += not R
    stats['positive P,Q'] += sig > 0

    # The two calls to weak also check the child edge tests and flip counts.
    left = weak([B]+L+[c,scale(J,sig)], ell, stats, rng)
    right = weak([scale(J,sig),d]+R+[scale(a,eps)], m, stats, rng) if R else []
    F = [0]*n
    F[0],F[1],F[j],F[j+1] = K,1,-P,-Q
    W = [F]
    for w in left:
        z = sig*w[-1]
        W.append([K*z,w[0]+z]+list(w[1:-1])+[0]*(n-j-1))
    for w in right:
        z = sig*w[0]
        W.append([K*z+eps*w[-1],z]+[0]*(j-1)+list(w[1:-1]))
    assert len(W) == r
    for w in W:
        w[2] += N*w[1]
        w[1] *= D
    return [primitive(w) for w in W]


def smooth(V, q, weights):
    """T = q^(2n-2) L diag(weights) L^t, L_ij = binom(i,j)/q^(i-j).
    The lower Pascal matrix is totally nonnegative, and its minor on
    arbitrary d rows and the first d columns is a positive Vandermonde
    multiple. Thus every minor of T is positive by Cauchy-Binet. Up to
    scale T tends to a positive diagonal, preserving (1) and (2) locally.
    """
    n = len(V)
    T = [[sum(comb(i,k)*comb(j,k)*weights[k]*q**(2*n-2-i-j+2*k)
              for k in range(min(i,j)+1)) for j in range(n)] for i in range(n)]
    return T, [tuple(dot(w,v) for v in zip(*V)) for w in T]


def strict(V, r, stats, rng):
    if not r:
        return []
    # The finite search budget is a computational guard. A failure aborts
    # the test, never discarding an input. The proof does not rely on it.
    for step in range(40):
        T,A = smooth(V, 2**(step+3), [rng.randint(1,19) for _ in V])
        if flips(A) != r:
            continue
        try:
            W = slide(A,r,stats,rng)
        except Retry:
            continue
        check_weak(A,W,r)
        return [primitive([dot(row,w) for row in T]) for w in W]
    raise ArithmeticError("No suitable smoothing found within the search budget")


def extend(V, B):
    """Complete V in the annihilator of BD. The first 4+r columns
    are free. The last s form a nonsingular pivot block of BD."""
    n,s = len(V),len(B)
    d = n-s
    Z = list(zip(*V))
    if not s:
        Z.extend(tuple(int(i==j) for i in range(n)) for j in range(4,n))
    else:
        E = [[z*(-1)**i for i,z in enumerate(row)] for row in B]
        A = [row[d:] for row in E]
        f = det(A)
        assert f
        for j in range(4,d):
            row = [0]*n
            row[j] = f
            for i in range(s):
                row[d+i] = det([v[:i]+[-e[j]]+v[i+1:] for v,e in zip(A,E)])
            Z.append(primitive(row))
        assert orthogonal(list(zip(*Z)),E)
    if det([row[:d] for row in Z]) < 0:
        assert d > 4
        Z[-1] = scale(Z[-1],-1)
    return Z


def complete(V, stats=None, rng=None):
    """Return strictly positive row matrices C and Z with VC^t=0 and V atop Z."""
    if stats is None:
        stats = Counter()
    if rng is None:
        rng = Random(20261225)
    n = len(V)
    r = flips(V)
    if r is None:
        raise ValueError("Input does not satisfy (1) in the supplied orientation")
    s = n-4-r
    D = alternate(V)
    assert flips(D) == s
    C = strict(V,r,stats,rng)
    B = strict(D,s,stats,rng)
    assert orthogonal(V,C) and orthogonal(D,B)
    Z = extend(V,B)
    assert len(C)==r and len(Z)==r+4 and Z[:4]==list(zip(*V))
    for M in (C,Z):
        values = minors(M,n)
        assert min(values) > 0
        stats['final minors'] += len(values)
    return C,Z


def start(n,r):
    """Integer seed from coefficients of (1-z)^i (1+z)^(n-1-i)."""
    V=[tuple(sum((-1)**a * comb(i,a)*comb(n-i-1,b-a)
                 for a in range(b+1)) for b in range(r,r+4)) for i in range(n)]
    if br(*V[:4]) < 0:
        V = [(-x,*rest) for x,*rest in V]
    assert flips(V)==r
    return V


def walk_inputs(n, rng, size):
    for r in range(n-3):
        V=start(n,r)
        for _ in range(size):
            for _ in range(12):
                i,j = rng.randrange(n),rng.randrange(4)
                col = list(V[i])
                col[j] += rng.choice((-1,1))
                X = V[:i]+[tuple(col)]+V[i+1:]
                if flips(X)==r:
                    V=X
            yield V


def small(n,bound):
    """Prune only by edge tests not involving the seam."""
    choices=list(product(range(-bound,bound+1),repeat=4))
    def grow(V):
        if len(V)==n:
            if flips(V) is not None:
                yield V
            return
        for x in choices:
            if all(br(V[i],V[i+1],V[-1],x)>0 for i in range(len(V)-2)):
                yield from grow(V+[x])
    yield from grow(ID)


def verify_family(inputs, n):
    totals=Counter()
    rng=Random(600+n)
    for V in inputs:
        totals['inputs']+=1
        totals['anchor zeros']+=0 in anchor(V)
        complete(V,totals,rng)
    print('n =',n,dict(totals),flush=True)
    assert totals['contacts']==(n-4)*totals['inputs']
    return totals


def band(V,r):
    """Variation bounds on all nonzero triple contractions. Each closed
    orthant section of a four-plane is a pointed polyhedral cone. Its
    extreme rays vanish on at least three independent coordinates, so
    these contractions suffice. Deleting entries cannot increase changes.
    Apply this to both V and VD to get the two bounds.
    """
    s=len(V)-4-r
    for a,b,c in combinations(V,3):
        row=[br(a,b,c,x) for x in V]
        if any(row):
            if changes(row)<r or changes([(-1)**j*x for j,x in enumerate(row)])<s:
                return False
    return True


def signs():
    choices = list(product(range(-2,3),repeat=4))
    N=A=0
    for n in (5,6):
        for tail in product(choices,repeat=n-4):
            V=ID+list(tail)
            r=changes(anchor(V))
            # [1234]=1, hence the anchor row shows no other r can work.
            yes=flips(V) is not None
            assert band(V,r)==yes
            N+=1
            A+=yes
    assert (N,A)==(391250,4326)
    print('Variation test:',N,'matrices,',A,'admissible. All comparisons passed.')


def example():
    V=EXAMPLE
    W=[(1,1,1,0,-1,-1,0,0),(1,2,3,1,1,0,0,0),(2,1,1,0,0,1,1,1)]
    C=[(4,2,1,0,-2,1,1,2),(0,2,3,1,0,-2,-1,-1),(1,1,2,1,3,3,1,1)]
    Z=list(zip(*V))+[tuple(int(i in (0,j)) for i in range(8)) for j in (1,5,7)]
    y=(-1,1,-2,3,-3,1,-5,1)
    assert flips(V)==3 and anchor(V)==[1,-1,1,1,-2]
    zeros=[''.join(str(i+1) for i in J) for J in combinations(range(8),4)
           if not br(*(V[i] for i in J))]
    assert zeros==['1258','2347','2368','3567','4568']
    moving=[tuple(br(V[0],V[i],V[j],V[j+1]) for i in (1,2)) for j in range(3,7)]
    assert moving==[(3,-2),(1,-1),(3,-2),(4,-3)]
    b=add(1,V[1],1,V[2])
    assert add(1,V[0],1,b)==add(1,V[4],1,V[5])
    assert [br(b,V[i],V[4],V[5]) for i in [2,3,6,7]]==[1,-1,-1,1]
    assert slide(V,3,Counter(),Random(123))==W
    check_weak(V,W,3)
    assert minors(W,8).count(0)==7
    assert orthogonal(V,C) and orthogonal(V,[y]) and all(not dot(w,y) for w in Z)
    t=minors(C,8)
    assert (min(t),max(t))==(1,47)
    assert minors(Z,8)==[1,5,1,3,3,2,1,1]
    complete(V)
    print('Section 6 verified. Zero four-minors:',', '.join(zeros))
    print('W has 49 positive minors and 7 zeros. C has extrema 1 and 47.')
    print('Ordered maximal minors of Z:',minors(Z,8))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['example','exhaustive','walk','signs','all'],nargs='?',default='all')
    args=p.parse_args()
    if args.mode in ('example','all'):
        example()
    if args.mode in ('exhaustive','all'):
        print('All admissible [I4 | X] within the stated boxes.')
        for n,bound,expected in [(5,2,32),(6,2,4294),(7,2,50652),(8,1,10)]:
            print('Entry bound',bound)
            a=verify_family(small(n,bound),n)
            assert a['inputs']==expected
    if args.mode in ('walk','all'):
        size=200
        print('Seeded walks,',size,'inputs per rank and length.')
        for n in (9,10,11):
            a=verify_family(walk_inputs(n,Random(700+n),size),n)
            assert a['inputs']==size*(n-3)
    if args.mode in ('signs','all'):
        signs()
    print('PASS')


if __name__=='__main__':
    main()
