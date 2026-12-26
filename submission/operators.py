"""Supplementary exact operator checks. Run with Python 3 and SymPy."""
import sympy as s
I=s.I
u,b,w=s.symbols('u b w',real=True)
def require(x):
    if not x: raise ArithmeticError('identity failed')
def zero(x):
    return all(s.expand(k)==0 for k in x)
def ladder(d):
    m=s.zeros(d)
    for j in range(1,d):
        m[j-1,j]=s.sqrt(j)
    return m
count=0
for N in [1,2,3,5,8,11]:
    a=ladder(N)
    top=s.zeros(N)
    top[-1,-1]=1
    X=a+a.H
    n=a.H*a
    E=s.eye(N)
    # Conjugate the unrestricted equation algebraically, substituting the
    # shifted symbols on a finite test space without truncating D_b itself.
    shifted=a+I*b*E
    G=-shifted.H*shifted/2-I*(u-b/2)*X-b*b*E/2-I*b*shifted
    require(zero(G+n/2+I*u*X))
    require(zero(shifted-I*b*E-a))
    require(not zero(G+n/2+I*u*X+I*b*shifted))
    # Exact finite drift including derivative b'=w-b/2.
    def loss(M):return a.H*M*a-(n*M+M*n)/2
    require(zero(loss(n)+n))
    require(zero(loss(a)+a/2))
    V=shifted.H*shifted
    drift=loss(V)+I*u*(X*V-V*X)+(w-b/2)*V.diff(b)
    desired=-V+(u-w)*(I*(a-a.H)-2*b*E)
    require(zero(drift-desired-2*b*u*N*top))
    require(not zero(drift-desired))
    require(not zero(drift-desired-2*b*u*N*top-(w-b/2)*V.diff(b)))
    require(zero(loss(top)+(N-1)*top))
    # Leakage in the finite SSE embedded into one extra level.
    big=ladder(N+1)
    embedding=s.eye(N+1)[:,:N]
    require(zero(big*embedding-embedding*a))
    leakage=(big+big.H)*embedding-embedding*X
    test=s.zeros(N+1,N)
    test[N,N-1]=s.sqrt(N)
    require(zero(leakage-test) and not zero(leakage))
    # Independent falling-factorial hierarchy, including the top order.
    for j in range(1,N):
        f=(a.H**j)*(a**j)
        rhs=j*(a.H**(j-1)*a**j-a.H**j*a**(j-1))
        require(zero(X*f-f*X-rhs))
        require(zero(loss(f)+j*f))
        require(not zero(loss(f)+(j+1)*f))
        count+=1
print('Six ladder sizes, phase, leakage, moving target and top terms verified')
print('Factorial identities checked',count)
print('Missing phase cross term, boundary force, moving term and wrong loss rejected')
