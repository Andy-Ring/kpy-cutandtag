import numpy as np

def partial_rank(a, r, mark, designs):
 """Correlate residuals of ranked columns and resample blocks with fixed residuals."""
 a=a-a.mean()
 X=a.drop(columns=[r,mark]).values;Y=a[[mark,r]].values
 u,s,v=np.linalg.svd(X,full_matrices=False); u=u[:,s>s.max()*1e-12]
 x,y=(Y-u@(u.T@Y)).T
 b,W=designs
 n,h,k,xx,xy,yy=(W@np.stack([np.bincount(b,weights=j) for j in (np.ones(len(a)),x,y,x*x,x*y,y*y)],1)).T
 return np.r_[np.corrcoef(x,y)[0,1],(xy-h*k/n)/np.sqrt((xx-h*h/n)*(yy-k*k/n))]
