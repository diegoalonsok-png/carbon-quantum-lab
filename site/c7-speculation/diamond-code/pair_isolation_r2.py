import numpy as np
for d in [3,4,5]:
 for gap in [10,20,40]:
  x=np.array([0,d,d+gap,2*d+gap]); J=np.zeros((4,4))
  for i in range(4):
   for j in range(i+1,4): J[i,j]=104.08/abs(x[i]-x[j])**3
  t=.5/J[0,1]
  b=np.array([[int(c) for c in f'{k:04b}'] for k in range(16)])
  ph=sum(J[i,j]*b[:,i]*b[:,j] for i in [0,1] for j in [2,3])
  F=(abs(np.exp(-2j*np.pi*t*ph).sum())**2+16)/272
  print(d,gap,t,F)
