"""Independent triangular solves, factorial bounds and coherent target tests."""
from fractions import Fraction as F
from math import factorial
import mpmath as mp
def require(x):
    if not x:raise ArithmeticError("check failed")

# The rectangular bidiagonal system after removing phase and sqrt(k!).
# Inputs for the r-th residual build its response from zero initial amplitude.
checks=0
for amp in map(F,['0','-1/8','1/2','7/3','6']):
    weights=[]
    S=F(0)
    for l in range(1,81):
        weights=[-amp*u for u in weights]+[F(1)]
        empirical=sum(w*w*factorial(j) for j,w in enumerate(weights))/factorial(l)
        S=(1+amp*amp*S)/l
        polynomial=sum(amp**(2*j)/factorial(j) for j in range(l))
        require(empirical==S<=polynomial/l)
        require(empirical!=(S-1/F(l)))
        checks+=1
print('Exact coefficient norm and exponential majorant checks',checks)

mp.mp.dps=75
# Alternative factorial moment argument for g*rho_00, given g <= 1/4.
# Compare forward recurrence with an explicit reverse sum at every order.
for g in [mp.mpf(1)/16,mp.mpf(1)/5,mp.mpf(1)/4]:
    alpha=mp.sqrt(mp.lambertw(8*g*g)/2)
    require(abs(alpha-2*g*mp.exp(-alpha*alpha))<mp.mpf('1e-65'))
    c=1-2*g
    for m in [1,2,4,8,32,80,220]:
        z=2*g
        for j in range(2,m+1):
            ff=mp.factorial(m)/mp.factorial(m-j+1)
            z=2*g*z+2*g*(1+alpha)*mp.sqrt(ff/m)
        z/=mp.sqrt(mp.factorial(m))
        R=(1+alpha)*sum((2*g)**(k-1)/mp.sqrt(mp.factorial(k)) for k in range(1,m))
        last=(2*g)**(m-1)*mp.sqrt(m/mp.factorial(m))
        require(abs(z-2*g*(R+last)/mp.sqrt(m))<mp.mpf('1e-64'))
        if m==1:require(R==0 and last==1)
        if m>=8:require(2*g*z*mp.sqrt((m+1)/c)<1)
    print('Vacuum projector feedback',mp.nstr(g,8),'amplitude',mp.nstr(alpha,19))
require(3*mp.sqrt(2)/8/(1-1/(2*mp.sqrt(2))) < mp.mpf('.821'))
# Independent coherent-state recursion and the off-diagonal test.
for alpha in [mp.mpf(-4),mp.mpf('0.01'),mp.sqrt(2)]:
    v=mp.exp(-alpha**2/2)
    z=v
    for n in range(1,101):
        z=-1j*alpha*z/mp.sqrt(n)
        target=2*mp.exp(-alpha**2)*abs(alpha)**n/mp.sqrt(mp.factorial(n))
        require(abs(2*abs(z*v)/target-1)<mp.mpf('1e-64'))
        require(abs(abs(z*v)/target-1)>mp.mpf('.49'))
print('Coherent tail and factor-of-two checks passed')
