#!/usr/bin/env python3
"""Independent finite tests for Zero_Packing_Dimension_for_Divisibility_Littlewood_Exceptions.tex. Python 3, no dependencies."""
from fractions import Fraction as F
from math import gcd
from itertools import product

def primitive():
    total=0
    for D,a,b in product(range(1,65),range(-64,65),range(-64,65)):
        if not (a and b):
            continue
        g=gcd(a,b)
        i,j=(b//g)%D,(-a//g)%D
        if D==1: i,j=1,0
        h=gcd(i,j)
        assert h and gcd(h,D)==1 and (a*(i//h)+b*(j//h))%D==0
        assert gcd(i//h,j//h)==1
        total+=1
    print("Primitive kernel after gcd removal:",total,"cases")

def area(p):
    return abs(sum(x*v-y*u for (x,y),(u,v) in zip(p,p[1:]+p[:1])))/2

def clip(p,f):
    out=[]
    for a,b in zip(p,p[1:]+p[:1]):
        fa,fb=f(*a),f(*b)
        if fa>=0: out.append(a)
        if (fa>=0)!=(fb>=0):
            t=fa/(fa-fb)
            out.append(tuple(x+(y-x)*t for x,y in zip(a,b)))
    return out

def orientation():
    # A finite log-coordinate triangle for one vector, cut by final B-time.
    # Three positive depths z=L-x-y, x, y. Dominance means least depth.
    total=0
    for L0 in range(1,65):
        for h0 in range(0,2*L0):
            L,h=F(L0),F(h0,2)
            tri=[(F(0),h),(L-h,h),(F(0),L)]
            d=[lambda x,y:L-x-y,lambda x,y:x,lambda x,y:y]
            a=[]
            for i in range(3):
                p=tri
                for j in range(3):
                    if i!=j:
                        p=clip(p,lambda x,y:d[j](x,y)-d[i](x,y))
                a.append(area(p) if p else F(0))
            assert sum(a)==area(tri)
            assert a[0]==a[1] and a[2]<=a[0]
            assert a[2]==max(F(0),L-3*h)**2/6
            total+=1
    print("Axis masses by exact polygon clipping:",total,"truncated triangles")

def shear():
    # S=diag(H^2,H^-4,H^2); S'=diag(H^-1,H^-1,H^2).
    # Check conjugation via integer diagonal exponents in powers of H.
    T=(-1,1,0)
    B=(-1,0,1)
    for mult,diag,weights in [(-4,(2,-4,2),(-6,0)),(-1,(-1,-1,2),(0,3))]:
        a=tuple(2*b+mult*t for b,t in zip(B,T))
        assert a==diag and tuple(h-a[0] for h in a[1:])==weights
    print("Two diagonal conjugations: exact integer weights")
    pairs=values=0
    for k in range(2,19):
        for H in [4*k,4*k+1,7*k,16*k]:
            for K in [1,k]:
                # Every possible t in (-H,H) is covered by l/K with |l|<KH.
                # The last coordinate is H*l/(4K)+H^2*d for integral d.
                # Minimizing over d gives a distance to multiples of 4KH.
                for l in range(1,K*H):
                    err=min(l%(4*K*H),(-l)%(4*K*H))
                    assert H*err>=4*K
                    values+=1
                assert K < H
            assert H**3*F(1,4*H*k)==F(H**2,4*k) and F(k,H)<1
            # t=0 at a=k, b=-1 for the second lattice, and at 1,0 for first.
            assert -1+F(k,k)==0
            pairs+=1
    print("Counterexample without equal y:",pairs,"lattice pairs,",values,"positive t values")
    print("All checks passed. These finite checks do not prove tightness or the dimension result.")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O so assertions are active")
    primitive()
    orientation()
    shear()
