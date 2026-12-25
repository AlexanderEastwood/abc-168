"""Canonical rows propagate under the same fixed-multiplier evolution."""
from transport import block, k, t, X0, E0, cof, zeros
H,r,U=block(k)
M=zeros(7)
for j,i,sign in [(3,2,1),(4,1,-1),(5,0,1)]:
    M[j,i]=-sign*cof(E0)[i]
    M[j,6]=-sign*k[i]
    M[6,j]=sign*k[i]*E0[i]*cof(X0)[i]
C=H.subs(t,0)
assert not any((H.diff(t).subs(t,0)+C*U-M*C).expand())
print("All 126 canonical transport entries vanish.")
