"""Exhaustive integer verification of the binary reciprocal lower bound."""
for v in range(1,4004):
    V=(1<<24)//v
    for u in range(v+1):
        p=min(4088,max(8,(u*V)>>12))
        # Compare actual and exact branch probabilities with no rounding.
        assert 5*p*v>=4*4096*u, (u,v,p)
        assert 5*(4096-p)*v>=4*4096*(v-u), (u,v,p)
print("Integer mixer: all 8,018,009 admissible numerator/denominator splits satisfy both 4/5 bounds.")
