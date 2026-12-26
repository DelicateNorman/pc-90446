"""Exact checks of quaternion identities used in the proof. Requires SymPy."""
from itertools import combinations_with_replacement
import sympy as s

def require(ok):
    if not ok:
        raise ValueError('check failed')

def zero(poly):
    require(s.expand(poly)==0)

def v(prefix):
    return s.Matrix(s.symbols(prefix+'1:4'))

def prod(*args):
    a,x=args[0]
    for b,y in args[1:]:
        a,x=a*b-x.dot(y),a*y+b*x+x.cross(y)
    return a,x

def check_overlaps():
    x,z,w=v('x'),v('z'),v('w')
    d=x.dot(z)
    r=s.sqrt(3)
    Q=(s.Rational(1,4),w)
    Qstar=(Q[0],-w)
    # Expand the cycles directly in Hamilton's algebra.
    f=4*prod((1,r*x),Q)[0]+4*prod((1,r*z),Qstar)[0]
    f+=prod((1,-r*x),(1,r*z))[0]-3
    zero(f-(3*d-4*r*(x-z).dot(w)))
    triple=prod((1,r*x),Q,(1,-r*z))[0]-1
    zero(triple-((1+3*d)/4-r*(x-z).dot(w)-3*x.cross(z).dot(w)-1))
    zero(triple-f/4+3*(x.cross(z).dot(w)+s.Rational(1,4)))
    qi=2*w+x.cross(z)/2
    qr=2*Q[0]-(1+d)/2
    zero(qr+d/2)
    zero((x-z).dot(qi)-r*d/2+f/(2*r))
    zero(x.cross(z).dot(qi)+d**2/2-2*(x.cross(z).dot(w)+s.Rational(1,4))
         -(x.dot(x)*z.dot(z)-1)/2)
    zero(qi.dot(qi)+qr**2-s.Rational(1,2)
         -4*(w.dot(w)-s.Rational(3,16))-2*(x.cross(z).dot(w)+s.Rational(1,4))
         -(x.dot(x)*z.dot(z)-1)/4)
    # Check (3) and the inner product of traceless Hermitian matrices.
    zero(((1+d)**2+x.cross(z).dot(x.cross(z)))/4
         -(1+d)/2-(x.dot(x)*z.dot(z)-1)/4)

def check_opposites():
    p,z,h,t=v('p'),v('z'),v('h'),v('t')
    d=p.dot(z)
    r=s.sqrt(3)
    f1=(p-z).dot(h+t)-r*d
    f2=(-p-z).dot(h-t)+r*d
    g1=p.cross(z).dot(h+t)+d*d
    g2=(-p).cross(z).dot(h-t)+d*d
    zero((f1+f2)/2-(p.dot(t)-z.dot(h)))
    zero((f1-f2)/2-(p.dot(h)-z.dot(t)-r*d))
    zero((g1+g2)/2-(p.cross(z).dot(t)+d*d))
    zero((g1-g2)/2-p.cross(z).dot(h))
    # Verify the primed difference from (3), keeping the left product order.
    b=v('b')
    a0,b0=s.symbols('a0 b0')
    pp=v('q')
    g,G=prod((0,pp),(0,p))
    left=prod(((g-1)/2,G/2),(a0,t))
    right=prod(((-g-1)/2,-G/2),(b0,b))
    target=prod((g,G),(a0-b0,t-b))
    zero(2*(left[0]+right[0])+a0+b0-target[0])
    for val in 2*(left[1]+right[1])+t+b-target[1]: zero(val)

def check_planar(sign=1):
    # In a basis of E, the two perpendicularity equations have determinant
    # equal to a nonzero multiple of the squared norm of h.
    H,J,c,a,b,r,D=s.symbols('H J c a b r D')
    M=s.Matrix([[H,J],[a*H+b*J,-b*H+a*J]])
    zero(M.det()+b*(H*H+J*J))
    # Independent elimination of the coplanar branch.
    # D = d^2, c = |h|^2, r = |tau|^2.
    ideal=s.groebner([(1-D)*c-3*D,(1-D)*r-D**2,c+D+r-2],D,r,c,domain=s.QQ)
    zero(ideal.reduce(2*c-sign*3)[1])
    zero(ideal.reduce(3*D-1)[1])
    allowed=[seq for seq in combinations_with_replacement([0,2,3],4) if sum(seq)==8]
    require(allowed==[(0,2,3,3),(2,2,2,2)])

if __name__=='__main__':
    check_overlaps()
    print('Cross-pair cycle, triple, norm and Gram identities passed')
    check_opposites()
    print('Opposite-pair sums, differences and multiplication order passed')
    check_planar()
    print('Planar determinant, polynomial elimination and counts passed')
    try: check_planar(-1)
    except ValueError: print('Incorrect planar length rejected')
    else: raise RuntimeError('bad length accepted')
