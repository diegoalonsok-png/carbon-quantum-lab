"""R55: illustrative direct fluorescence count model, not SCC or calibrated hardware."""
import math
import numpy as np
from scipy.stats import poisson
for a,b in [(0.05,0.05),(0.05,0.025),(0.05,0.01),(0.1,0.05)]:
    means=np.array([a+b,a+0.7*b,0.7*a+b,0.7*(a+b)])
    likelihood=poisson.pmf(np.arange(30)[:,None],means)
    accuracy=likelihood.max(axis=1).sum()/4
    distances=0.5*(np.sqrt(means[:,None])-np.sqrt(means[None,:]))**2
    np.fill_diagonal(distances,np.inf)
    d=distances.min()
    n=math.ceil(math.log(150000)/d) if d>0 else None
    print(a,b,means,accuracy,d,n)
