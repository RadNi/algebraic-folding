"""Communication model only. No lattice-hardness or Fiat-Shamir claim."""
from math import ceil, sqrt
N, q, rank, k, depth = 64, (1<<74)-35, 54, 4, 16
m = 1<<15
T = 64
base = 3*T*T
gamma = 3*T*(base-1)
mid = T*gamma+(2*k-1)*T+1
B = depth*T*(2+gamma+mid+k)
def trits(bound):
    count = 0
    while 3**count < 2*bound+1:
        count+=1
    return count
n = m << (trits(gamma)+trits(mid)-1).bit_length()
assert n==1<<20 and m*(2*gamma).bit_length()<=n
r=1+(2*B).bit_length()
ring=74*N//8
ext=2
assert r==40
# Same cycle format as the benchmark. Two extension components on RP.
fold=depth*((k*rank+16+rank+1+rank+4+rank)*ring+
            (20+6)*4*ext*74//8+(17+21)*ext*ring)
bits=(n*r*N-1).bit_length()
# Degree-three bitness and quadratic SHA sumchecks plus endpoint claims.
# l is a base-ring value; last two SHA evaluations are extension values.
front=ceil((3*bits+1)*ext*74/8)+(1+2*ext*(15+1))*ring
beta=ceil(sqrt(n*r*N))
early=work=0
for i in range(7):
    cap=24*beta
    assert 250*ceil(sqrt(16/3)*beta)<q
    # Two scalar aggregate replies and fixed 74-bit projection residues.
    early+=(rank*r+r*(r+1)//2+2)*ring+1024*74//8
    work+=1024*n*r*N
    if i<6:
        g=16
        D=n*N
        beta=ceil(sqrt(D*g*g/4+(cap/g+sqrt(D)/2)**2))
        r,n=8,n//4
final=ceil(n*N*(2*cap).bit_length()/8)
print("64 SHA preimages. Illustrative 74-bit profile, unvalidated ranks.")
print("cycle traffic",fold,"opening frontend",front,"recursive messages",early,"last response",final)
print("total bytes",fold+front+early+final,"JL entries",work)
