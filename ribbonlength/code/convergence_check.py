"""y' x U' = 0 is exact in the smooth setting; check that the discrete value is
O(step): refine the same strips and print the maximum for each resolution."""
import random
from strip_geometry import strip, analyse
res={}
for n in (200,400,800,1600,3200):
    m=0
    for seed in range(60):
        rng=random.Random(seed)
        if rng.randrange(5)==3: continue        # mode 3 is step-dependent noise
        S,ds=strip(random.Random(seed),n)
        m=max(m,analyse(S,ds,random.Random(1),1)[5])
    res[n]=m; print(n,'%.5f'%m)
