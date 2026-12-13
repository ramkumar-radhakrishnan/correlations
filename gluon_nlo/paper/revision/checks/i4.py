import numpy as np
rng=np.random.default_rng(1)
d=np.eye(2)
for _ in range(4):
    kp=1.0; xi=1+rng.random()*3; pp=xi*kp
    k=rng.normal(size=2); p=rng.normal(size=2)
    # 3.47 integrand times Jacobian kp
    pref=-1/(8*np.pi**3)/(np.sqrt(pp*(pp-kp)*kp)*(pp-kp)**1.5)
    den=(k@k/kp-p@p/pp)*((k-p)@(k-p))/(kp-pp)
    T47=np.zeros((2,2))
    for i in range(2):
      for j in range(2):
        s=0
        for l in range(2):
          br=(2*k[j]-p[j]+(pp-2*kp)/pp*p[j])*d[i,l]+(2*p[i]-k[i]-(2*pp-kp)/kp*k[i])*d[j,l]+((pp+kp)/(pp-kp)*(p-k)[l]-k[l]-p[l])*d[i,j]
          s+=(p-k)[l]*br
        T47[i,j]=pref*s/den*kp
    T48=np.zeros((2,2))
    for i in range(2):
      for j in range(2):
        s=0
        for l in range(2):
          for m in range(2):
            s+=(p-k)[m]*(p-xi*k)[l]*(d[i,l]*d[j,m]-d[j,l]*d[i,m]/xi-d[i,j]*d[l,m]/(1-xi))
        T48[i,j]=-1/(4*np.pi**3)*np.sqrt(xi)/(1-xi)*s/(((p-k)@(p-k))*(p@p-xi*k@k))
    print(np.round((T47/T48).ravel(),12))
