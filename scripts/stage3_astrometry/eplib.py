"""Gaia DR4 epoch astrometry helpers: download, explode per-CCD, fit AL model."""
import io, os, time, ast, numpy as np, pandas as pd, requests
URL="https://gea.esac.esa.int/data-server/data"
ARR=['obs_time_tcb','scan_pos_angle','colour_factor_al','centroid_pos_al','centroid_pos_error_al','used_by_agis_al','ccd_proc_flags','ipd_error_al','gates']
def download(sid, kind='EPOCH_ASTROMETRY', cache='ep', tries=4):
    f=f'{cache}/{kind[:9].lower()}_{sid}.csv'
    if os.path.exists(f) and os.path.getsize(f)>0: return f
    for i in range(tries):
        try:
            r=requests.get(URL,params=dict(RETRIEVAL_TYPE=kind,ID=sid,RELEASE='Gaia DR4',FORMAT='csv'),timeout=180)
            if r.status_code==200 and len(r.content)>100:
                open(f,'wb').write(r.content); return f
        except Exception: pass
        time.sleep(3*(i+1))
    return None
def _arr(s):
    s=str(s).strip()
    if s.startswith('('): s=s[1:-1]
    return [x.strip() for x in s.split(',')]
def explode(f):
    d=pd.read_csv(f)
    rows=[]
    for _,r in d.iterrows():
        cols={c:_arr(r[c]) for c in ARR}
        n=len(cols['obs_time_tcb'])
        for k in range(n):
            rows.append(dict(transit_id=r.transit_id, ccd=k, t=float(cols['obs_time_tcb'][k]) if cols['obs_time_tcb'][k] not in('','NaN','null') else np.nan,
              psi=float(cols['scan_pos_angle'][k]), cf=float(cols['colour_factor_al'][k]), w=float(cols['centroid_pos_al'][k]),
              sw=float(cols['centroid_pos_error_al'][k]), used=cols['used_by_agis_al'][k].lower()=='true',
              pf=r.parallax_factor_al, gmag=r.g_mag, multipeak=r.multipeak, blended=r.blended))
    e=pd.DataFrame(rows)
    e['t_yr']=e.t/1e9/86400/365.25  # years since J2010 (TCB ns)
    e['t_d']=e.t/1e9/86400
    return e

def design(e, periods_pos, periods_chrom, t0=2017.5):
    """AL design matrix. Photocentre sinusoids at periods_pos (4 cols each: x_cos,x_sin,y_cos,y_sin),
    chromatic sinusoids colour_factor*(cos,sin) at periods_chrom, plus constant chromatic term."""
    s=np.sin(np.radians(e.psi.values)); c=np.cos(np.radians(e.psi.values)); t=e.t_yr.values+2010-t0
    cols=[s,c,e.pf.values,s*t,c*t,e.cf.values]; names=['da','dd','plx','pmra','pmdec','chrom0']
    td=e.t_d.values
    for P in periods_pos:
        ph=2*np.pi*td/P
        cols+= [s*np.cos(ph), s*np.sin(ph), c*np.cos(ph), c*np.sin(ph)]; names+=[f'x_c_{P:.0f}',f'x_s_{P:.0f}',f'y_c_{P:.0f}',f'y_s_{P:.0f}']
    for P in periods_chrom:
        ph=2*np.pi*td/P
        cols+=[e.cf.values*np.cos(ph), e.cf.values*np.sin(ph)]; names+=[f'k_c_{P:.0f}',f'k_s_{P:.0f}']
    return np.column_stack(cols), names

def gls(e, X, n_iter=4, clip=5.0):
    """GLS with per-transit common jitter sj and per-CCD extra floor sf. Returns beta, cov, info."""
    keep=np.ones(len(e),bool)
    tid=e.transit_id.values; w=e.w.values; sw=e.sw.values
    sj, sf = 0.05, 0.05
    for it in range(n_iter+1):
        idx=np.where(keep)[0]
        A=np.zeros((X.shape[1],X.shape[1])); bvec=np.zeros(X.shape[1])
        groups=pd.Series(idx).groupby(tid[idx]).indices
        for g,ii in groups.items():
            ii=idx[ii]; d=1/(sw[ii]**2+sf**2); Xi=X[ii]; wi=w[ii]
            # C^-1 = D - (sj^2 D1 1^T D)/(1+sj^2 sum D)
            DX=Xi*d[:,None]; Dw=wi*d; den=1+sj**2*d.sum()
            sX=DX.sum(0); sw_=Dw.sum()
            A+=Xi.T@DX - sj**2*np.outer(sX,sX)/den
            bvec+=Xi.T@Dw - sj**2*sX*sw_/den
        cov=np.linalg.inv(A); beta=cov@bvec
        r=w-X@beta
        # update noise: transit means and within-transit scatter
        df=pd.DataFrame(dict(r=r[idx],t=tid[idx],s2=sw[idx]**2))
        gm=df.groupby('t').agg(m=('r','mean'),n=('r','size'),v=('r','var'),s2=('s2','mean'))
        within=np.nanmedian(gm.v-gm.s2); sf=np.sqrt(max(within,1e-6))
        sj2=np.var(gm.m)-np.mean((gm.s2+sf**2)/gm.n); sj=np.sqrt(max(sj2,1e-6))
        if it<n_iter:
            # clip CCD outliers and whole bad transits
            z=np.abs(r)/np.sqrt(sw**2+sf**2+sj**2); keep=keep&(z<clip)
    return beta, cov, dict(sj=sj, sf=sf, n_ccd=int(keep.sum()), n_tr=int(gm.shape[0]))
