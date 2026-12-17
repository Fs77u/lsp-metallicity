import numpy as np
h,c,k=6.626e-34,3e8,1.381e-23
def B(l,T): return 1/l**5/(np.exp(h*c/(l*k*T))-1)
def band(lo,hi,T,w=lambda l:1):
    l=np.linspace(lo,hi,2000)*1e-9; return np.trapezoid(B(l,T)*l,l)  # photon-ish
bands={'BP':(330,680),'G':(330,1050),'RP':(630,1050),'W1':(3000,3900),'W2':(4100,5200)}
print("Thost Tbody | ratio of fractional excess (band / G) at equal bolometric-normalised setup")
for Th in [3000,3300,3700,4200]:
  for Tb in [2300,2650,3000]:
    r={b:band(*bands[b],Tb)/band(*bands[b],Th) for b in bands}
    g=r['G']; print(Th,Tb, {b: round(r[b]/g,2) for b in bands})
