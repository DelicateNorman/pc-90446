"""Direct integer matrix tests, independent of the quaternion parametrization."""
from itertools import combinations, permutations, product
from collections import Counter
import numpy as np

def require(ok):
    if not ok: raise ValueError('check failed')

def integer_form(M,n):
    # All input components are dyadic and exact in binary64. After this
    # conversion, use only integers, including for all compression equations.
    A=np.block([[M.real,-M.imag],[M.imag,M.real]])*n
    B=A.astype(np.int64)
    require(np.array_equal(A,B))
    require(np.max(abs(B))<=n)
    return B

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)

def triple_example():
    # Designolle and Farkas, Appendix C, Eq. (C3).
    H=np.kron([[1,1],[1,-1]],[[1,1],[1,-1]])
    def basis(table):
        return np.block([[H[i,j]*table[i]/2 for j in range(4)] for i in range(4)])
    mats=[np.eye(8),basis([I]*4),basis([I,1j*X,-1j*Y,1j*Z]),basis([I,-1j*Y,1j*Z,1j*X])]
    return [[integer_form(V[:,i:i+2]@V[:,i:i+2].conj().T,4)
             for i in range(0,8,2)] for V in mats]

def binary_example():
    mats=[np.kron(X,I),np.kron(Y,I),np.kron(Z,X),np.kron(Z,Y)]
    return [[integer_form((np.eye(4)+e*A)/2,2) for e in [1,-1]] for A in mats]

def test(settings,n):
    dim=4*n
    eye=np.eye(dim,dtype=np.int64)
    for setting in settings:
        require(len(setting)==n and np.array_equal(sum(setting),n*eye))
        for A in setting:
            require(np.array_equal(A,A.T) and np.array_equal(A@A,n*A))
            require(np.trace(A)==4*n)
        for A,B in combinations(setting,2): require(not np.any(A@B))
    for a,b in permutations(settings,2):
        for A,B in product(a,b): require(np.array_equal(A@B@A,n*A))
    for a,b,c in permutations(settings,3):
        for A,B,C in product(a,b,c):
            require(np.array_equal(A@(B@C+C@B)@A,2*n*A))
    fourth=Counter()
    passed=0
    for outcomes in product(*settings):
        S=sum(outcomes)
        tr=int(np.trace(S@S@S@S))
        require(tr%(2*n**4)==0)
        fourth[tr//(2*n**4)]+=1
        for i,A in enumerate(outcomes):
            others=outcomes[:i]+outcomes[i+1:]
            M=sum(B@C@D for B,C,D in permutations(others))
            passed+=int(np.array_equal(A@M@A,6*n*A))
    return passed,dict(sorted(fourth.items()))

def main():
    p,f=test(binary_example(),2)
    require(p==64)
    print('Binary positive control passed all',p,'anchored equations')
    example=triple_example()
    p,f=test(example,4)
    require(p==0 and set(f)=={64,65} and sum(f.values())==256)
    print('Four-outcome (C3) passes pair and triple checks')
    print('Fourth moments and string counts',f)
    print('Anchored order-four equations satisfied',p,'of 1024')
    for m in [example[:3]+example[:1],example[:3]+[example[3][::-1][1:]+example[3][:1]]]:
        try: test(m,4)
        except ValueError: continue
        raise RuntimeError('malformed control accepted')
    print('Repeated-setting and repeated-outcome controls rejected')

if __name__=='__main__': main()
