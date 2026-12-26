import time
from rf import *
from eight import make8
from band import *
t0=time.time()
fo,b,info=make8(T)
print(info)
bad,ov=embedded_exact(b)
print('interval (0,%s]'%Ctx.T,'bad',bad,'overlapping nonconsecutive pairs',ov,'sign evaluations',Ctx.n,'time',time.time()-t0)
print('lambda',fo.lam)
