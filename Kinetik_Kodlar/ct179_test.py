"""Independent CT179 fixed-feed regression. Run with Python 3, no packages required."""
from math import exp
from pathlib import Path
import csv
F=(386.329975714512,164.553032694669,25.7038176020754,52.9513593246791)
S=sum(F)
kf=4240*exp(-48300/(8.314*348.15))
kr=455000*exp(-66200/(8.314*348.15))
def rate(z):
    a,b,c,d=F
    return 3600*(kf*((a-z)/S)**1.5*(b-z)/S-kr*(c+z)*(d+z)/S**2)
def conversion(w,n=2000):
    z=0
    h=w/n
    for _ in range(n):
        a=h*rate(z)
        b=h*rate(z+a/2)
        c=h*rate(z+b/2)
        d=h*rate(z+c)
        z+=(a+2*b+2*c+d)/6
    return z/F[1]
lo,hi=0,min(F[:2])
for _ in range(70):
    mid=(lo+hi)/2
    if rate(mid)>0:lo=mid
    else:hi=mid
limit=mid/F[1]
assert abs(limit-.7755370164756719)<1e-10
for w,x in [(1389.61483589,.5),(3398.13212215,.7),(5166.5348322,.75)]:
    assert abs(conversion(w)-x)<1e-8
out=Path(__file__).resolve().parents[1]/'Kinetik_Veriler'/'CT179_sabit_besleme.csv'
with out.open('w',newline='',encoding='utf8') as f:
    t=csv.writer(f,lineterminator="\n")
    t.writerow(['T_C','W_kg_m3','V_m3','W_cat_kg','X_EtOH','X_limit','kf_kmol_kg_s','kr_kmol_kg_s'])
    for loading in (385,577.5,770):
        for v in (2,5,10,15,20,30):
            x=conversion(v*loading)
            assert 0<x<limit and abs(x-conversion(v*loading,4000))<1e-9
            t.writerow([75,loading,v,v*loading,x,limit,kf,kr])
            if v==15: print(loading,x,limit)
