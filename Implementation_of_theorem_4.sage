###############################################################
###############################################################
#  Attack via Theorem 4
#  Mohammed Rahmani
###############################################################
###############################################################

from datetime import timedelta
import time


###############################################################
# Parameters
###############################################################

nbits = 223
rho = 0.3
n = 5
m = 3
t = 1

###############################################################
# Auxiliary functions
###############################################################

def FF(n,alpha,rho):
    return n-1-sqrt((n-1)*alpha*(2*rho-0.5))

def random_coprime(bits,modulus):
    while True:
        a = Integer(randint(2^(bits-1),2^bits-1))
        if gcd(a,modulus)==1:
            return a

def generate_primes_with_gap(nbits,rho):
    while True:
        p=random_prime(2^nbits-1,False,2^(nbits-1))
        gap=floor(p^(2*rho))
        q=previous_prime(p-gap)
        if q.nbits()!=nbits:
            continue
        N=p*q
        if abs((p-q)-floor(N^rho))<0.1*N^rho:
            return max(p,q),min(p,q)

###############################################################
# RSA instance
###############################################################

p,q=generate_primes_with_gap(nbits,rho)
N=p*q
psi=((p^n-1)*(q^n-1))/((p-1)*(q-1))

u=random_coprime(550,psi)
zz=random_coprime(540,psi)
e=Mod(zz/u,psi).lift()
d=Mod(1/e,psi).lift()


xx=(e*u-zz)/psi
yy=p+q-2*floor(sqrt(N)) #it's v 
ww=xx*yy^(n-1)+zz

alpha=numerical_approx(log(e)/log(N),digits=7)
beta=numerical_approx(log(zz)/log(N),digits=7)
delta=numerical_approx(log(u)/log(N),digits=7)

Y1=floor(2*N^(alpha+delta-n+1))
Y2=floor(0.25*N^(2*rho-0.5))
Y3=floor(N^beta)
Y4=2*Y1*Y2^(n-1)

###############################################################
# Index sets
###############################################################

def L1(n,m,t):
    L=[]
    for k in srange(m+1):
        for i in srange(k,k+1):
            for j in srange((n-1)*k,(n-1)*k+t*k+(n-1)):
                L.append((k,i,j,m-i))
    return sorted(L)

def L2(n,m,t):
    L=[]
    for k in srange(m+1):
        for i in srange(k+1,m+1):
            for j in srange((n-1)*k,(n-1)*k+(n-1)):
                L.append((k,i,j,m-i))
    return sorted(L)

L=sorted(L1(n,m,t)+L2(n,m,t))

###############################################################
# Polynomial ring
###############################################################

s=floor(sqrt(N))


c3 = N + 8*s + 1

c2 = N^2 + 6*N*s + 24*s^2 - 3*N + 6*s + 1

c1 = N^3 + 4*N^2*s + 12*N*s^2 + 32*s^3 \
     - 2*N^2 - 12*N*s + 12*s^2 - 2*N + 4*s + 1

c0 = N^4 + 2*N^3*s + 4*N^2*s^2 + 8*N*s^3 + 16*s^4 \
     - N^3 - 4*N^2*s - 12*N*s^2 + 8*s^3 \
     + N^2 - 4*N*s + 4*s^2 - N + 2*s + 1

R.<y1,y2,y3,y4,v>=ZZ[]
Q=R.quo((y1*y2^(n-1)-v)*R)

f=y1*(c0+c1*y2+c2*y2^2+c3*y2^3+y2^4)+y3



###############################################################
# Lattice
###############################################################

M=Matrix(0,len(L))

for (k,i,j,sv) in L:
    G=Q(y1^(i-k)*y2^(j-(n-1)*k)*y3^(m-i)*f^k*e^(m-k)).lift().subs(v=y4-y3)
    H=G(y1*Y1,y2*Y2,y3*Y3,y4*Y4,1)
    row=vector(H[y1^(i-k)*y2^(j-(n-1)*k)*y3^(m-i)*y4^k] for (k,i,j,sv) in L)
    M=M.stack(row)

###############################################################
# LLL reduction
###############################################################

print("="*70)
print("LLL REDUCTION")
print("="*70)

start_LLL = time.monotonic()

MR = M.LLL()

end_LLL = time.monotonic()

LLL_time = end_LLL - start_LLL

print("Running time of LLL")
print("-------------------")
print(timedelta(seconds=LLL_time))
print()

###############################################################
# Recover integer polynomials
###############################################################

L3=[(y1/Y1)^(i-k)*(y2/Y2)^(j-(n-1)*k)*(y3/Y3)^(m-i)*(y4/Y4)^k
    for (k,i,j,sv) in L]

LL=[]
for i in srange(len(L)):
    LL.append((MR[i,:]*transpose(matrix([L3])))[0,0])

###############################################################
# Recover integer polynomials
###############################################################

Lis=[]
for i in srange(len(L)):
    if LL[i](xx,yy,zz,ww,1)==0:
        Lis.append(i)

###############################################################
# Groebner basis computation
###############################################################

###############################################################
# Gröbner basis
###############################################################

print("="*70)
print("GROBNER BASIS")
print("="*70)

start_GB = time.monotonic()

Gb = [LL[i] for i in Lis]

I = Ideal(Gb)

E = I.groebner_basis()



###############################################################
# Root extraction
###############################################################

from sympy import solve

y1,y2,y3,y4 = var('y1 y2 y3 y4')

polys = [Ei(y1,y2,y3,y4,1) for Ei in E[:4]]

print("\n=== Solutions ===\n")
print(solve(polys, y1, y2, y3, y4, dict=True))

end_GB = time.monotonic()

GB_time = end_GB - start_GB

print("\n===Running time of Gröbner basis computation===")
print("-------------------------------------------------")
print(timedelta(seconds=GB_time))
print()


###############################################################
# Solutions
###############################################################
print("\nTo check that the correct root belongs to the list")
print("--------------------------------------------------")

print("y1* =", xx)
print("y2* =", yy)
print("y3* =", zz)
print("y4* =", ww)







###############################################################
# Final summary
###############################################################

print("\n")
print("="*70)
print("                     FINAL SUMMARY")
print("="*70)

###############################################################
# Lattice parameters
###############################################################

print("\nLattice parameters")
print("------------------")
print("m         =", m)
print("t         =", t)
print("dimension =", M.nrows())

###############################################################
# Secret parameters
###############################################################

print("\nSecret parameters")
print("-----------------")
print("p =", p)
print()
print("q =", q)
print()
print("u =", u)
print()
print("x =", xx)
print()
print("z =", zz)
print()
print("d =", d)

###############################################################
# Public parameters
###############################################################

print("\nPublic parameters")
print("-----------------")
print("N =", N)
print()
print("e =", e)

###############################################################
# Exponents
###############################################################

print("\nExponents")
print("---------")
print("alpha =", alpha)
print("delta =", delta)
print("beta  =", beta)
print("rho   =", rho)

###############################################################
# Verify assumptions
###############################################################

print("\nConditions of Theorem 4")
print("-----------------------")

cond1 = (delta + beta/2 < FF(n,alpha,rho))
cond2 = (alpha < (n-1)/(2*rho-0.5))

print("delta + beta/2 < (n-1)-sqrt((n-1)*alpha*(2*rho-0.5)) :", cond1)
print("alpha < (n-1)/(2*rho-0.5)                      :", cond2)

###############################################################
# Bounds
###############################################################

print("\nBounds")
print("------")
print("Y1 =", Y1)
print("Y2 =", Y2)
print("Y3 =", Y3)
print("Y4 =", Y4)



print("\n")
print("="*70)
print("                    END OF THE ATTACK")
print("="*70)


