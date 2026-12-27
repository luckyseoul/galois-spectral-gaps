"""Exact D4 test for Theorem 2.1. Run with Python 3, assertions enabled.
t = positive fourth root of 2. L = Q(t,i), i^2=-1. Each real element
in the box is (a+b*t+c*t^2+d*t^3)/r. B=1. Work on numerators only.
A group element (j,e) sends t to i^j*t and i to i^e, e=1 or -1.
All real elements are fixed by complex conjugation. The two choices of e
have the same effect on real inputs but matter in the group operations.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

G=list(product(range(4), (1,-1)))
def mul(s,u):
    j,e=s; k,f=u
    return ((j+e*k)%4,e*f)
def inv(s): return ((-s[0]*s[1])%4,s[1])
assert mul((1,1),(0,-1)) != mul((0,-1),(1,1))
Z=(0,0,0,0)
def neg(x): return tuple(-a for a in x)
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def add(x,y): return tuple(a+b for a,b in zip(x,y))
D=10**24
R=[isqrt(isqrt(2**j*D**4)) for j in range(4)]
def sign(x,m=0):
    a,b,c,d=x
    v=(a-m)*D+b*R[1]+c*R[2]+d*R[3]
    # floor(t^j D) has error <1. Zero is decided by basis independence.
    if b or c or d: assert abs(v)>abs(b)+abs(c)+abs(d)
    return (v>0)-(v<0)
def square(x):
    a,b,c,d=x
    return (a*a+4*b*d+2*c*c,2*a*b+4*c*d,b*b+2*a*c+2*d*d,2*a*d+2*b*c)
def image(x,j):
    a,b,c,d=x
    return [(x,Z),((a,0,-c,0),(0,b,0,-d)),((a,-b,c,-d),Z),((a,0,-c,0),(0,-b,0,d))][j]
def mod2(x,j):
    re,im=image(x,j)
    return add(square(re),square(im))
# Square of the complex image, distinct from the squared modulus.
def vertex(x,j): return image(square(x),j)
def large(x,j,r): return sign(mod2(x,j),r*r)>0
def candidates(T,r):
    free=[]; forced=[]
    for x in product(range(-T,T+1),repeat=4):
        if sign(x,3*r)<=0: continue
        other=set()
        for j in (1,2,3):
            re,im=image(x,j)
            if not large(x,j,r): continue
            if im!=Z: break
            y=re if sign(re)>0 else neg(re)
            if y!=x: other.add(y)
        else:
            if not other: free.append(x)
            elif len(other)==1:
                y=other.pop()
                if sign(y,3*r)>0 and sign(sub(x,y))>0: forced.append((x,y))
    # A second large absolute value forces y to be a signed conjugate of x.
    # In all other cases both entries have only themselves up to sign.
    yield from forced
    for x,y in product(free,repeat=2):
        if sign(sub(x,y))>0: yield x,y
def graph(x,y,r):
    g=sub(x,y)
    E=[frozenset((vertex(x,j),vertex(y,j))) for j,e in G]
    S=E[0]; assert all(len(edge)==2 for edge in E)
    H=set(); disjoint={}; nr=False; one=False
    for k,s in enumerate(G):
        j=s[0]; n=len(S&E[k])
        assert n==large(x,j,r)+large(y,j,r)
        w=mod2(g,j)
        disjoint[s]=sign(w,4*r*r)<=0 and w!=square(g)
        assert (n==0)==disjoint[s]
        re,im=image(g,j)
        nr |= im!=Z
        if n==2:
            H.add(s)
            assert im==Z and w in (square(g),square(add(x,y)))
        if n==1:
            a=x if large(x,j,r) else y
            # The real part of the gap takes the sign of the large signed entry.
            one |= im!=Z
            assert sign(re)==sign(image(a,j)[0])*(1 if a==x else -1)
    for a,s in enumerate(G):
        for b,u in enumerate(G):
            j=mul(inv(s),u)[0]
            assert E[a].isdisjoint(E[b])==disjoint[mul(inv(s),u)]
            overlap=E[a]&E[b]
            if len(overlap)==1:
                # The two directed real-part signs recover endpoint incidence.
                v=next(iter(overlap))
                p=1 if vertex(x,s[0])==v else -1
                q=1 if vertex(x,u[0])==v else -1
                k=mul(inv(u),s)[0]
                assert sign(image(g,j)[0])*sign(image(g,k)[0])==p*q
    # The multiset of vertex incidence sets certifies graph isomorphism
    # respecting the edge correspondence, even with disconnected graphs.
    V=set().union(*E)
    masks=sorted(tuple(k for k,v in enumerate(E) if z in v) for z in V)
    return (E,H,masks,nr,one)
def run(T,r):
    K=Counter(); gaps=defaultdict(list)
    for x,y in candidates(T,r):
        g=sub(x,y)
        if sign(sub(y,g),r)<=0: continue
        if any(not large(x,j,r) and not large(y,j,r) and mod2(g,j)==square(g) for j in range(4)):
            K['excluded_iii']+=1; continue
        F=graph(x,y,r)
        K['eligible']+=1; K['nonreal_gap']+=F[3]; K['nonreal_one_large']+=F[4]
        gaps[g].append((x,F))
    for g,cases in gaps.items():
        cases.sort(key=lambda z:sum(a*b for a,b in zip(z[0],R)))
        for i,(xp,(Ep,Hp,Mp,nrp,onep)) in enumerate(cases):
            for x,(E,H,M,nr,one) in cases[:i]:
                assert sign(sub(xp,x))>0
                assert Hp=={s for s in G if mod2(g,s[0])==square(g)}
                assert Hp<=H and len(H) in (len(Hp),2*len(Hp))
                assert nr==nrp
                K['comparisons']+=1; K['nonreal_comparisons']+=nr
                K['nonreal_one_large_comparisons']+=one or onep
                if Hp==H:
                    assert Mp==M; K['a']+=1
                else:
                    assert len(M)==2*len(set(E)) and len(set(Ep))==2*len(set(E))
                    assert all(sum(bool(v&w) for w in set(Ep))==2 for v in set(Ep))
                    K['b']+=1; K['nonreal_b']+=nr
    print('D4',T,r,dict(K))
    return K
if __name__=='__main__': run(10,2)
