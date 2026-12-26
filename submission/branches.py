"""Check the geometry using only ordinary complex 2 x 2 matrices over radicals."""
from itertools import permutations
from sympy import Matrix,eye,zeros,I,sqrt,expand

U=Matrix([[0,I],[I,0]])
V=Matrix([[0,-1],[1,0]])
W=Matrix([[I,0],[0,-I]])
O=eye(2)
Z=zeros(2)
def col(*blocks):
    return Matrix.vstack(*blocks)
def check(A,B):
    if not all(expand(e)==0 for e in A-B):
        raise ValueError('identity failed')
def projector(a):
    return (a*a.H).applyfunc(expand)
def quadruple(*data):
    # Explicit matrix overlaps. Compress all equations to the anchor range.
    overlap={(i,j):(a.H*b).applyfunc(expand)
             for i,a in enumerate(data) for j,b in enumerate(data)}
    def cycle(indices):
        result=O
        for i,j in zip(indices,indices[1:]+indices[:1]):
            result=(result*overlap[i,j]).applyfunc(expand)
        return result
    for i in range(4):
        check(overlap[i,i],O)
        other=[j for j in range(4) if i!=j]
        for j,k in permutations(other,2):
            check(cycle([i,j]),O/4)
            check(cycle([i,j,k])+cycle([i,k,j]),O/8)
        check(sum((cycle([i,*order]) for order in permutations(other)),Z),3*O/32)

def test(p,q,z,h,t,target):
    # Build four columns explicitly. Only one A, one B, one D fixed here.
    check(h.H*h,target*O)
    j=col(O,Z)
    k=col(Z,O)
    N=((j+k)*(-1)+(j-k)*p*q)/2
    M=((j+k)*(-1)-(j-k)*p*q)/2
    us=[j,k,N,M]
    vs=col((h+t)/2,(h-t)/2)
    A=col(O,Z,Z,Z)
    B=col(O/2,sqrt(3)*O/2,Z,Z)
    C=[col(O/2,x/2,u/sqrt(2)) for x,u in zip((p,-p,q,-q),us)]
    D=col(O/2,z/2,vs/sqrt(2))
    check(D.H*D,O)
    check(sum((projector(c) for c in C),zeros(8)),eye(8))
    for c in C:
        quadruple(A,B,c,D)
    return D

def run():
    ds=[test(U,V,i*W,j*i*W,j*U,1) for i in (1,-1) for j in (1,-1)]
    check(sum((projector(d) for d in ds),zeros(8)),eye(8))
    print('Perpendicular branch: 16 local strings, complete C and D settings')
    p=(U+sqrt(2)*V)/sqrt(3)
    q=(U-sqrt(2)*V)/sqrt(3)
    t=-O/sqrt(3)+W/sqrt(6)
    h=sqrt(6)*V/2
    test(p,q,U,h,t,3*O[0,0]/2)
    print('Coplanar branch: 4 local strings, complete C setting')
    try: test(p,q,U,h,-t,3*O[0,0]/2)
    except ValueError: print('Reversed difference rejected')
    else: raise RuntimeError('corrupted control passed')

if __name__=='__main__': run()
