"""Independent reference for cooling.param: one cell of the same gas (n_H = 0.01, X = 0.76, 1e6 K, starting in
collisional ionisation equilibrium, no radiation), integrated with a high-accuracy implicit ODE solver using the
exact (untabulated) rate and cooling formulas. Prints reference vs code temperature and HII fraction.
Usage: python cooling_ref.py OUTDIR"""
import numpy as np, glob, sys
from scipy.integrate import solve_ivp
k, mp, X, Y, g = 1.380649e-16, 1.673e-24, 0.76, 0.24, 5/3
nH = 0.01; nHe = Y/(4*X)*nH; rho = nH*mp/X
def rates(T):
    T5=T*1e-5; sq=np.sqrt(T); f5=1/(1+np.sqrt(T5)); lam=315614/T; lamII=1263030/T
    aHII=2.753e-14*lam**1.5*(1+(lam/2.74)**0.407)**-2.242
    aHeII=1.26e-14*(570670/T)**0.75 + (1.9e-3*T**-1.5*np.exp(-470000/T)*(1+0.3*np.exp(-94000/T)) if T>3e3 else 0)
    aHeIII=2*2.753e-14*lamII**1.5*(1+(lamII/2.74)**0.407)**-2.242
    cHI=5.85e-11*sq*f5*np.exp(-157809.1/T); cHeI=2.38e-11*sq*f5*np.exp(-285335.4/T); cHeII=5.68e-12*sq*f5*np.exp(-631515/T)
    return aHII,aHeII,aHeIII,cHI,cHeI,cHeII
def cooling(T,x,y,z):
    nHI,nHII=(1-x)*nH,x*nH; nHeI,nHeII,nHeIII=(1-y-z)*nHe,y*nHe,z*nHe; ne=nHII+nHeII+2*nHeIII
    sq=np.sqrt(T); f5=1/(1+np.sqrt(T*1e-5)); rf=(T*1e-3)**-0.2/(1+(T*1e-6)**0.7); gff=1.1+0.34*np.exp(-(5.5-np.log10(T))**2/3)
    c=[1.27e-21*sq*f5*np.exp(-157809.1/T),9.38e-22*sq*f5*np.exp(-285335.4/T),4.95e-22*sq*f5*np.exp(-631515/T),
       5.01e-27*T**-0.1687*f5*np.exp(-55338/T),8.70e-27*sq*rf,1.55e-26*T**0.3647,3.48e-26*sq*rf,
       1.24e-13*T**-1.5*np.exp(-470000/T)*(1+0.3*np.exp(-94000/T)),7.50e-19*f5*np.exp(-118348/T),
       5.54e-17*T**-0.397*f5*np.exp(-473638/T),9.10e-27*T**-0.1687*f5*np.exp(-13179/T),1.42e-27*gff*sq]
    return ne*((c[0]+c[8])*nHI+c[1]*nHeI+(c[2]+c[5]+c[7]+c[9]+(c[3]+c[10])*ne)*nHeII+c[4]*nHII+c[6]*nHeIII+c[11]*(nHII+nHeII+4*nHeIII))
def mu(x,y,z): return 1/(X*(1+x)+Y/4*(1+y+2*z))
def rhs(t,s):
    x,y,z,u=s; T=max(u*(g-1)*mu(x,y,z)*mp/k,10.0); ne=x*nH+(y+2*z)*nHe
    aHII,aHeII,aHeIII,cHI,cHeI,cHeII=rates(T)
    return [cHI*ne*(1-x)-aHII*ne*x, cHeI*ne*(1-y-z)-aHeII*ne*y-cHeII*ne*y+aHeIII*ne*z, cHeII*ne*y-aHeIII*ne*z, -cooling(T,x,y,z)/rho]
T0=1e6
aHII,aHeII,aHeIII,cHI,cHeI,cHeII=rates(T0)
x0=cHI/(cHI+aHII); rI=cHeI/aHeII; rII=cHeII/aHeIII; nrm=1+rI+rI*rII; y0,z0=rI/nrm,rI*rII/nrm
# initial T is set from the snapshot internal energy with the neutral mean molecular weight, then held: u0 uses the CIE state
u0=k*T0/((g-1)*mu(x0,y0,z0)*mp)
tunit=3.0857e16
d=sys.argv[1]
files=sorted(glob.glob(f"{d}/HIIfraction_*.txt"))[1:]
times=[np.loadtxt(f,max_rows=1)[8]*tunit for f in files]
sol=solve_ivp(rhs,(0,times[-1]),[x0,y0,z0,u0],method='Radau',rtol=1e-9,atol=[1e-14,1e-14,1e-14,1e-3],t_eval=times,max_step=times[0]/20)
print(f"{'t[Myr]':>7} {'T_ref':>9} {'T_code':>9} {'rel.diff':>8} {'xHII_ref':>8} {'xHII_code':>9}")
for i,f in enumerate(files):
    a=np.loadtxt(f); x,y,z,u=sol.y[:,i]; Tref=u*(g-1)*mu(x,y,z)*mp/k
    print(f"{times[i]/3.156e13:7.1f} {Tref:9.0f} {np.median(a[:,9]):9.0f} {np.median(a[:,9])/Tref-1:8.4f} {x:8.4f} {np.median(a[:,4]):9.4f}")
