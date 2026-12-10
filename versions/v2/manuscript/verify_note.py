"""Exact rational matrix identities and coupling costs for note.tex."""
from fractions import Fraction as F
import json


def zero(n):
    return [[F(0) for _ in range(n)] for _ in range(n)]


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def add(*xs):
    return [[sum(x[i][j] for x in xs) for j in range(len(xs[0]))]
            for i in range(len(xs[0]))]


def scale(a, x):
    return [[a * v for v in row] for row in x]


def mul(x, y):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*y)] for row in x]


def kron(x, y):
    return [[a*b for a in rx for b in ry] for rx in x for ry in y]


def outer(v):
    return [[a*b for b in v] for a in v]


def vec(*terms):
    v = [F(0)] * 16
    for i, j, a in terms:
        v[4*i+j] += F(a)
    return v


def diagonal(v):
    return [[F(v[i]) if i == j else F(0) for j in range(len(v))] for i in range(len(v))]


def trace(x):
    return sum(x[i][i] for i in range(len(x)))


def pairing(x, y):
    return trace(mul(x, y))


def pt(x):
    return [[x[4*k+j][4*i+l] for k in range(4) for l in range(4)]
            for i in range(4) for j in range(4)]


def trace_first(x):
    return [[sum(x[4*k+i][4*k+j] for k in range(4)) for j in range(4)] for i in range(4)]


def trace_second(x):
    return [[sum(x[4*i+k][4*j+k] for k in range(4)) for j in range(4)] for i in range(4)]


I = eye(4)
H1 = [[F(x) for x in row] for row in [[0,2,0,0],[2,0,0,0],[0,0,0,1],[0,0,1,0]]]
H2 = diagonal([1,-1,2,-2])
T = [[F(x) for x in row] for row in [[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]]
Hs = [H1,H2,scale(F(1,4),T)]
C = zero(16)
for h in Hs:
    d = add(kron(h,I),scale(-1,kron(I,h)))
    C = add(C,scale(F(1,2),mul(d,d)))
C0 = add(scale(5,eye(16)),scale(-1,kron(H1,H1)),scale(-1,kron(H2,H2)))
C3 = scale(F(1,16),add(eye(16),scale(-1,kron(T,T))))
assert C == add(C0,C3)
E = diagonal([int(i//2 != j//2) for i in range(4) for j in range(4)])
a = vec((0,0,1),(1,1,-1))
bs = [vec((0,1,1),(1,0,-1)),vec((0,3,1),(1,2,-1)),
      vec((2,1,1),(3,0,-1)),vec((2,3,1),(3,2,-1))]
A = add(scale(3,outer(a)),scale(4,outer(bs[0])),scale(2,outer(bs[1])),
        scale(2,outer(bs[2])),scale(6,outer(vec((2,3,1)))),
        scale(6,outer(vec((3,2,1)))),outer(bs[3]))
B = add(*(scale(w,outer(b)) for w,b in zip([1,2,2,1],bs)))
assert add(C0,scale(-1,eye(16)),scale(-2,E)) == add(A,pt(B))
assert C3 == scale(F(1,32),mul(add(eye(16),scale(-1,kron(T,T))),
                                  add(eye(16),scale(-1,kron(T,T)))))
rho = diagonal([F(3,8),F(3,8),F(1,8),F(1,8)])
sigma = diagonal([F(1,8),F(1,8),F(3,8),F(3,8)])
local = [[1,1,0,0],[1,-1,0,0],[0,0,1,0],[0,0,0,1]]
states = [scale(s,outer(v)) for s,v in zip([F(1,2),F(1,2),1,1],local)]
self_costs=[]
for state,weights in [(rho,[F(3,8),F(3,8),F(1,8),F(1,8)]),
                      (sigma,[F(1,8),F(1,8),F(3,8),F(3,8)])]:
    g = add(*(scale(w,kron(r,r)) for w,r in zip(weights,states)))
    assert trace(g)==1 and trace_first(g)==state and trace_second(g)==state
    assert pairing(C,g)==F(17,16)
    self_costs.append(str(pairing(C,g)))
qs = [vec((0,0,1),(1,1,1)),vec((2,0,1),(3,1,1)),vec((2,2,1),(3,3,1))]
gq=add(*(scale(w,outer(v)) for w,v in zip([F(1,8),F(1,4),F(1,8)],qs)))
assert trace(gq)==1 and trace_first(gq)==rho and trace_second(gq)==sigma
assert pairing(C,gq)==F(9,16)
out = {
    'arithmetic':'fractions.Fraction, exact',
    'cost_identity':True,
    'decomposable_identity':True,
    'third_cost_square_identity':True,
    'self_coupling_marginals':True,
    'self_coupling_costs':self_costs,
    'quantum_coupling_marginals':True,
    'quantum_coupling_cost':str(pairing(C,gq)),
    'unnormalized_bell_costs':[str(pairing(C,outer(v))) for v in qs],
    'local_product_costs':[str(pairing(C,kron(r,r))) for r in states],
    'modified_separable_lower':str(F(2)-F(17,16)),
    'modified_quantum_upper':str(F(9,16))
}

# Parameter identities are checked by coefficients, not sampled parameter values.
# A coupling is affine in x; its pairing with C0+u*D is bilinear in (x,u), u=t^2.
D = add(eye(16), scale(-1,kron(T,T)))
assert D == scale(F(1,2),mul(D,D))
P = diagonal([1,1,0,0])
Pc = add(I,scale(-1,P))
Uplus,Uminus,Z2,Z3 = states
Vplus = scale(F(1,2),outer([0,0,1,1]))
Vminus = scale(F(1,2),outer([0,0,1,-1]))
GU = scale(F(1,2),add(kron(Uplus,Uplus),kron(Uminus,Uminus)))
GZ = scale(F(1,2),add(kron(Z2,Z2),kron(Z3,Z3)))
GX = scale(F(1,2),add(kron(Vplus,Uplus),kron(Vminus,Uminus)))
assert [pairing(C0,g) for g in [GU,GZ,GX]] == [1,1,3]
for g in [GU,GZ,GX]:
    assert trace(g)==1 and pairing(D,g)==1
assert trace_first(GU)==trace_second(GU)==scale(F(1,2),P)
assert trace_first(GZ)==trace_second(GZ)==scale(F(1,2),Pc)
assert trace_first(GX)==scale(F(1,2),P)
assert trace_second(GX)==scale(F(1,2),Pc)
base = scale(F(1,4),I)
rho_slope = scale(F(1,4),diagonal([1,1,-1,-1]))
sigma_slope = scale(-1,rho_slope)
gs0 = scale(F(1,2),add(GU,GZ))
gs1 = add(GX,scale(-1,gs0))
gself1 = scale(F(1,2),add(GU,scale(-1,GZ)))
gq0 = scale(F(1,4),add(outer(qs[0]),outer(qs[2])))
gq1 = add(scale(F(1,2),outer(qs[1])),scale(-1,gq0))
family_coefficients = {}
for name,g0,g1,left,right in [
    ('separable_cross',gs0,gs1,rho_slope,sigma_slope),
    ('rho_self',gs0,gself1,rho_slope,rho_slope),
    ('sigma_self',gs0,scale(-1,gself1),sigma_slope,sigma_slope),
    ('quantum_cross',gq0,gq1,rho_slope,sigma_slope)]:
    assert trace(g0)==1 and trace(g1)==0
    assert trace_first(g0)==trace_second(g0)==base
    assert trace_first(g1)==left and trace_second(g1)==right
    coefs=[pairing(C0,g0),pairing(C0,g1),pairing(D,g0),pairing(D,g1)]
    assert coefs == ([1,2,1,0] if name=='separable_cross' else
                     [0,1,1,0] if name=='quantum_cross' else [1,0,1,0])
    family_coefficients[name]=[str(v) for v in coefs]
for j in [0,2]:
    assert all(sum(C0[i][k]*qs[j][k] for k in range(16))==0 for i in range(16))
# C0-E on all four blocks is a nonnegative sum of I-XX and I-ZZ.
X=[[F(0),F(1)],[F(1),F(0)]]
Z=diagonal([1,-1])
block_certificates=[]
for bi in range(2):
    for bj in range(2):
        indices=[4*(2*bi+i)+2*bj+j for i in range(2) for j in range(2)]
        sub=[[add(C0,scale(-1,E))[i][j] for j in indices] for i in indices]
        aa=(2 if bi==0 else 1)*(2 if bj==0 else 1)
        bb=(1 if bi==0 else 2)*(1 if bj==0 else 2)
        assert sub==add(scale(aa,add(eye(4),scale(-1,kron(X,X)))),
                        scale(bb,add(eye(4),scale(-1,kron(Z,Z)))))
        block_certificates.append([aa,bb])
# Zero observable expectations for the two conjugate Y states in each block.
# Store complex numbers as pairs of rational real/imaginary parts.
def cmul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cadd(a,b):return(a[0]+b[0],a[1]+b[1])
for block in [0,1]:
    for sign in [-1,1]:
        v=[(F(0),F(0)) for _ in range(4)]
        v[2*block]=(F(1),F(0));v[2*block+1]=(F(0),F(sign))
        for H in [H1,H2,T]:
            val=(F(0),F(0))
            for i in range(4):
                for j in range(4):
                    val=cadd(val,cmul(cmul((v[i][0],-v[i][1]),(H[i][j],F(0))),v[j]))
            assert val==(0,0)
out['parameter_coefficient_order']=['1','x','t^2','x*t^2']
out['parameter_cost_coefficients']=family_coefficients
out['parameter_marginal_coefficients']=True
out['unrestricted_lower_block_coefficients']=block_certificates
out['quantum_self_annihilation']=True
out['zero_decomposition_expectations']=True
out['two_observable_exact_modified_costs']={'separable':'2*x','unrestricted':'x','domain':'0 <= x <= 1'}
if __name__ == '__main__':
    print(json.dumps(out,indent=2))
