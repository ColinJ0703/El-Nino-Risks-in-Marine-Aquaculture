"""Reproduce the historical diagnostics in Supplementary Notes 1, 2, 3 and 9.

From the repository root:
    python SI/Part1/historical_diagnostics.py --output ../diagnostics.zip
    python SI/Part1/historical_diagnostics.py --verify

The input workbook and the three shared data ZIPs are read in place. No network,
private inputs, plot files or prior working directory are needed. --verify refits
the models and checks reported numerical results against the deposited tables.
"""
import argparse
import tempfile
from pathlib import Path
import os, sys, json, hashlib, math, io, zipfile, platform
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[key]='1'
import numpy as np
import pandas as pd
import openpyxl
from functools import lru_cache

OUT=None
ROOT=Path(__file__).resolve().parents[2]
REP=ROOT/'Main'/'Reproduction'
BOOK=ROOT/'Marine_Aquaculture_Panel_Data.xlsx'
files=[BOOK,REP/'Shared_Data_2.zip',REP/'Shared_Data_1_Part_1.zip',REP/'Shared_Data_1_Part_2.zip']
meta=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,openpyxl=openpyxl.__version__,
          sha256={f.relative_to(ROOT).as_posix():hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
def member(z,suffix):
    names=[x for x in z.namelist() if x.endswith('/'+suffix)]
    assert len(names)==1,names
    return z.open(names[0])
def save(x,f):
    pd.DataFrame(x).to_csv(OUT/f,index=False,encoding='utf-8-sig',float_format='%.12g',na_rep='NA')
def load():
    panel=pd.read_excel(BOOK,sheet_name='Historical main',keep_default_na=False,engine='openpyxl')
    panel=panel.sort_values(['iso3','year']).reset_index(drop=True)
    assert len(panel)==2466 and panel.iso3.nunique()==100 and not panel.duplicated(['iso3','year']).any()
    assert panel.animal_total_tonnes.eq(0).sum()==121 and panel.fitted_production_t.min()>0
    book=openpyxl.load_workbook(BOOK,read_only=True,data_only=True)
    table=book['Historical provenance']
    assert table['E1'].value=='iso3' and table['G1'].value=='region'
    reg=pd.DataFrame([(r[0],r[2]) for r in table.iter_rows(min_row=2,min_col=5,max_col=7,values_only=True)],columns=['iso3','region']).drop_duplicates()
    book.close()
    rg=reg[reg.iso3.isin(panel.iso3)].set_index('iso3').region
    assert rg.index.is_unique and len(rg)==100
    panel['region']=panel.iso3.map(rg)
    assert not panel.region.isna().any() and panel.region.nunique()==5
    print('Regions:',rg.value_counts().to_dict())
    s=panel.groupby(['region','year']).animal_total_tonnes.agg(['sum','size'])
    assert len(s)==155 and s['sum'].min()>0 and s['size'].min()>1
    with zipfile.ZipFile(files[1]) as z:
        ann=pd.read_csv(member(z,'NOAA_LOWESS30_annual.csv')).set_index('year').lowess30_annual_excess_C
        coast=pd.read_csv(member(z,'country_monthly_coastal_ssta_1950_2020.csv.gz'),compression='gzip',
                          usecols=['iso3','date','window_km','coastal_ssta_C','nino34_ssta_C'])
    coast=coast[(coast.window_km==200)&coast.iso3.isin(panel.iso3)]
    coast=coast.pivot(index='date',columns='iso3',values='coastal_ssta_C').sort_index()
    joined=io.BytesIO()
    for f in files[2:]:
        with zipfile.ZipFile(f) as part: joined.write(part.read(part.namelist()[0]))
    with zipfile.ZipFile(joined) as z:
        ni=pd.read_csv(member(z,'nino34_monthly_reconstructed_1949_2021.csv')).set_index('date').sort_index().nino34_ssta_C
    assert len(ni)==876 and coast.shape==(852,100)
    assert np.all(pd.DatetimeIndex(ni.index)==pd.date_range('1949-01-01',periods=876,freq='MS'))
    assert np.all(pd.DatetimeIndex(coast.index)==pd.date_range('1950-01-01',periods=852,freq='MS'))
    # Uniform monthly spacing, tricube local linear LOWESS, 360 nearest neighbours, no robust iterations.
    def resid(a):
        a=np.asarray(a,float)
        assert np.isfinite(a).all()
        m=len(a)
        delta=np.arange(m)[None,:]-np.arange(m)[:,None]
        dist=np.abs(delta)
        width=np.partition(dist,359,axis=1)[:,359:360]
        w=np.maximum(1-(dist/width)**3,0)**3
        s0=w.sum(axis=1,keepdims=True);s1=(w*delta).sum(axis=1,keepdims=True);s2=(w*delta**2).sum(axis=1,keepdims=True)
        hat=w*(s2-s1*delta)/(s0*s2-s1*s1)
        return a-hat@a
    def slopes(x,y):
        x=x-x.mean();y=y-y.mean(axis=0)
        return pd.Series((x@y)/(x@x),index=coast.columns)
    orig=panel.groupby('iso3').LOWESS30_coastal_loading.first()
    rec=slopes(resid(ni)[12:492],resid(coast)[:480])
    pre=slopes(resid(ni.iloc[:492])[12:],resid(coast.iloc[:480]))
    err=float((rec-orig).abs().max());print('Loading reconstruction error:',err,flush=True)
    assert err<1e-7
    meta.update(loading_max_error=err,pre_loading_corr=float(pre.corr(orig)),pre_sign_agreement=int((np.sign(pre)==np.sign(orig)).sum()))
    save(pd.DataFrame({'archived':orig,'reconstructed':rec,'pre_1990_only':pre,'region':rg}).reset_index(),'loading_check.csv')
    for offset,k in [(0,'E0'),(-1,'L1'),(-2,'L2'),(1,'F1'),(2,'F2')]:
        panel[k]=panel.LOWESS30_coastal_loading*(panel.year+offset).map(ann)
    assert np.allclose(panel.E0,panel.x,atol=1e-11,rtol=0)
    assert panel[['E0','L1','L2']].notna().all().all()
    assert (panel.F2.notna()==panel.year.le(2018)).all()
    panel['pre']=panel.iso3.map(pre)*panel.year.map(ann)
    panel['preloading']=panel.iso3.map(pre)
    with zipfile.ZipFile(joined) as z:
        known=pd.read_csv(member(z,'SI_leave_one_country_out.csv'))
    return panel,ann,known,ni,coast,resid

# Two-sided Student t probabilities, by the change of variable t=sqrt(df)*tan(theta).
# The ratio below integrates cos(theta)**(df-1) with Gauss-Legendre quadrature.
gx,gw=np.polynomial.legendre.leggauss(96)
def tp(t,df):
    def area(lo):
        h=(math.pi/2-lo)/2
        return h*float(gw@(np.cos(lo+h*(gx+1))**(df-1)))
    return area(math.atan(abs(t)/math.sqrt(df)))/area(0.)
@lru_cache(None)
def critical(df):
    a,b=0.,6.
    for _ in range(60):
        q=(a+b)/2
        if tp(q,df)>.05:a=q
        else:b=q
    return (a+b)/2
assert abs(critical(30)-2.0422724563)<1e-8
def basis(d,region=False):
    countries=pd.get_dummies(d.iso3,dtype=float).to_numpy()
    cells=d.region.astype(str)+'_'+d.year.astype(str) if region else d.year
    year=pd.get_dummies(cells,dtype=float).to_numpy()
    nuisance=np.c_[countries,year,countries*((d.year.to_numpy()-2005)/15)[:,None]]
    q,s,_=np.linalg.svd(nuisance,full_matrices=False)
    return np.ascontiguousarray(q[:,s>s[0]*1e-12])
def fit(d,q,terms,cr_rank=None,internals=False,getinf=False):
    y=d.animal_total_tonnes.to_numpy()/1.e6
    x=d[terms].to_numpy(float)
    z=x-q@(q.T@x)
    assert np.linalg.matrix_rank(z)==len(terms)
    u,r=np.linalg.qr(z,mode='reduced')
    X=np.ascontiguousarray(np.column_stack([q,u]))
    K=X.shape[1];J=len(terms)
    T=np.zeros((J,K));T[:,-J:]=np.linalg.inv(r)
    start=np.log(d.fitted_production_t.to_numpy()/1e6)
    g=X.T@start
    for it in range(120):
        eta=X@g;mu=np.exp(eta)
        score=X.T@(y-mu)
        H=X.T@(mu[:,None]*X)
        step=np.linalg.solve(H,score)
        if np.max(abs(score))<1e-10 and np.max(abs(step))<2e-6:break
        step_eta=X@step;obj=y@eta-mu.sum();a=1.
        while a>1.e-10:
            trial=eta+a*step_eta
            if trial.max()<35 and trial.min()>-700 and y@trial-np.exp(trial).sum()>=obj-1e-11:break
            a/=2
        assert a>1.e-10
        g+=a*step
    else:raise RuntimeError('no convergence')
    b=T@g
    influence=(y-mu)[:,None]*(X@np.linalg.solve(H,T.T))
    n=len(d)
    rank=K if cr_rank is None else cr_rank
    factor=(n-1)/(n-rank)
    def cov(v):
        idx=pd.Categorical(v).codes
        G=int(idx.max())+1
        sums=np.zeros((G,J))
        np.add.at(sums,idx,influence)
        return factor*(G/(G-1))*(sums.T@sums)
    vc=cov(d.iso3);vy=cov(d.year);vcy=vc+vy-factor*n/(n-1)*(influence.T@influence)
    nc=d.iso3.nunique();ny=d.year.nunique()
    if getinf:return b,influence,K
    if internals:return b,influence,mu,eta
    return b,[(k,V,df) for k,V,df in [('two_way',vcy,min(nc,ny)-1),('country',vc,nc-1),('year',vy,ny-1)]],dict(
        n=n,economies=nc,years=ny,start=int(d.year.min()),end=int(d.year.max()),zeros=int((y==0).sum()),
        design_rank=K,cr1_rank=rank,max_score=float(abs(score).max()),iterations=it+1)



def source_vce(d):
    """Original (nonorthogonal) parameterisation and pseudoinverse, ref. rebuild_A0...py."""
    c=pd.get_dummies(d.iso3,drop_first=True,dtype=float).to_numpy()
    y=pd.get_dummies(d.year,drop_first=True,dtype=float).to_numpy()
    X=np.column_stack((d.E0,np.ones(len(d)),c,y,c*(d.year.to_numpy()-1990)[:,None]))
    mu=d.fitted_production_t.to_numpy()
    W=X*np.sqrt(mu[:,None]); A=W.T@W
    bread=np.linalg.pinv(A,rcond=1e-10)
    n=len(d);k=int(np.linalg.matrix_rank(A))
    score=X*(d.animal_total_tonnes.to_numpy()-mu)[:,None]
    def meat(code):
        a=np.zeros((int(code.max())+1,X.shape[1]))
        np.add.at(a,code,score)
        return (a.T@a)*len(a)/(len(a)-1)*(n-1)/(n-k)
    V=bread@(meat(pd.Categorical(d.iso3).codes)+meat(pd.Categorical(d.year).codes)-meat(np.arange(n)))@bread
    se=float(np.sqrt(V[0,0]))
    print('Archived basis SE',se,k)
    assert k==227 and abs(se-.3200633689)<2.e-6
    meta.update(original_basis_se=se,original_basis_hessian_rank=k)
    return se


def paired_regional(d):
    """Reuse the archived joint design. Profile out five disjoint nuisance blocks,
    solving the scalar Schur complement for one common exposure response."""
    joined=io.BytesIO()
    for f in files[2:]:
        with zipfile.ZipFile(f) as part: joined.write(part.read(part.namelist()[0]))
    with zipfile.ZipFile(joined) as z:
        plan=np.load(io.BytesIO(member(z,'resampling_design.npz').read()),allow_pickle=False)
        co=plan['countries'];years=plan['years']
        ref=pd.read_csv(member(z,'SI_two_stage_fit_draws.csv')).sort_values('draw')
        loadings=pd.read_csv(member(z,'loading_draws.csv.gz'),compression='gzip')[list(co)].to_numpy()
    order=plan['loading_row']
    assert np.array_equal(order,ref.loading_row_zero_based) and np.array_equal(sorted(order),np.arange(1000))
    assert np.array_equal(co,sorted(d.iso3.unique())) and np.array_equal(years,sorted(d.year.unique()))
    c=pd.Categorical(d.iso3,categories=co).codes
    y=pd.Categorical(d.year,categories=years).codes
    cw,tw=plan['country_weights'],plan['year_weights']
    annual=d.LOWESS30_NOAA_annual_excess_C.to_numpy()
    out=d.animal_total_tonnes.to_numpy()/1e6
    def blocks(whole=False):
        ids=[np.arange(len(d))] if whole else [np.asarray(g) for g in d.groupby('region').indices.values()]
        return [(k,basis(d.iloc[k])) for k in ids]
    parts=blocks();world=blocks(True)
    assert sum(q.shape[1] for k,q in parts)+1==344
    offset=np.log(d.fitted_zero_exposure_production_t.to_numpy()/1e6)
    def estimate(x,w,groups):
        beta=-.8276547241906798
        eta=offset+beta*x
        for it in range(100):
            mu=np.exp(eta)
            h=w*mu;score=w*(out-mu)
            a=x@(h*x);b=x@score
            biggest=abs(b);steps=[]
            for k,q in groups:
                hk=h[k];u=q.T@score[k];v=q.T@(hk*x[k])
                z=np.linalg.solve(q.T@(hk[:,None]*q),np.column_stack((u,v)))
                a-=v@z[:,1];b-=v@z[:,0]
                steps.append(z)
                biggest=max(biggest,np.max(abs(u)))
            assert a>0
            db=b/a
            de=db*x
            for (k,q),t in zip(groups,steps):de[k]+=q@(t[:,0]-t[:,1]*db)
            if biggest<1e-9 and np.max(abs(de))<2e-6 and abs(db)<1e-8:return beta,it+1,biggest
            obj=w@(out*eta-mu);alpha=1.
            while alpha>1e-12:
                trial=eta+alpha*de
                if trial.max()<34 and trial.min()>-700 and w@(out*trial-np.exp(trial))>=obj-1e-11*max(1,abs(obj)):break
                alpha/=2
            if alpha<=1e-12:raise ValueError('Line search failed')
            eta=trial;beta+=alpha*db
        raise ValueError('Nonconvergent draw')
    point=estimate(d.E0.to_numpy(),np.ones(len(d)),parts)[0]
    assert abs(point+0.94948626)<1.e-6
    rows=[];errors=[]
    for j,idx in enumerate(order):
        x=annual*loadings[idx,c];w=cw[j,c]*tw[j,y]
        if j in (0,1,2,49,199,499,749,999):
            re=estimate(x,w,world)[0]
            errors.append(abs(re-ref.beta.iloc[j]))
            assert errors[-1]<1.e-6,(j,re,ref.beta.iloc[j])
        b,it,g=estimate(x,w,parts)
        rows.append(dict(draw=j,load_row=idx,original_beta=ref.beta.iloc[j],region_beta=b,
                         original_pct=100*np.expm1(.1*ref.beta.iloc[j]),region_pct=100*np.expm1(.1*b),
                         region_iter=it,region_max_score=g))
        if (j+1)%250==0:print('Regional refits',j+1,flush=True)
    save(rows,'paired_regional.csv')
    rows=pd.DataFrame(rows)
    meta['original_draws_8_max_abs_diff']=max(errors)
    for v in ['original_pct','region_pct']:
        meta[v]=dict(q025_q50_q975=np.quantile(rows[v],[.025,.5,.975]).tolist(),
                     negative=int((rows[v]<0).sum()),n=len(rows))
        print(v,meta[v],flush=True)
    assert meta['original_pct']['negative']==941

def historical(d,ann):
    s=d.loc[d.year.le(2018)].copy()
    assert len(s)==2285 and s.iso3.nunique()==98
    Q=basis(d);S=basis(s);R=basis(d,True);RS=basis(s,True)
    coef=[];leads=[];shifts=[]
    def model(label,data,fes,terms,rank=None):
        terms=terms.split()
        b,covs,info=fit(data,fes,terms,rank)
        for cluster,v,df in covs:
            ctx=dict(model=label,region_year=fes is R or fes is RS,cluster=cluster,df=df,
                     min_eig=float(np.linalg.eigvalsh(v).min()),**info)
            for j,term in enumerate(terms):
                beta=b[j];se=math.sqrt(v[j,j]) if v[j,j]>0 else np.nan
                ci=100*np.expm1(.1*(beta+np.array([-1,1])*critical(df)*se)) if se>0 else [np.nan]*2
                coef.append(dict(**ctx,term=term,beta=beta,se=se,p=tp(beta/se,df) if se>0 else np.nan,
                                pct=100*np.expm1(.1*beta),lo=ci[0],hi=ci[1],variance=v[j,j]))
            if 'F2' in terms:
                ix=[terms.index(x) for x in ['F1','F2']]
                w=v[np.ix_(ix,ix)]
                eig=float(np.linalg.eigvalsh(w).min())
                f=float(b[ix]@np.linalg.solve(w,b[ix])/2) if eig>0 else np.nan
                # Exact F(2,df) upper tail.
                p=(1+2*f/df)**(-df/2) if eig>0 else np.nan
                leads.append(dict(**ctx,f=f,p=p,lead_min_eig=eig,lead1=b[ix[0]],lead2=b[ix[1]],v11=w[0,0],v12=w[0,1],v22=w[1,1]))
        print(label, np.round(b,6),flush=True)
    original_se=source_vce(d)
    model('main_orthogonal_rank227',d,Q,'E0',227)
    model('main_rank',d,Q,'E0')
    model('preperiod_loadings',d,Q,'pre')
    model('region_year',d,R,'E0')
    model('preperiod_region_year',d,R,'pre')
    for label,fes in [('common',S),('regional',RS)]:
        model(label+'_static',s,fes,'E0')
        model(label+'_static_leads',s,fes,'E0 F1 F2')
        model(label+'_lags',s,fes,'E0 L1 L2')
        model(label+'_lags_leads',s,fes,'E0 L1 L2 F1 F2')
    C=pd.DataFrame(coef);L=pd.DataFrame(leads)
    save(C,'coefficients.csv');save(L,'lead_tests.csv')
    assert abs(C.iloc[0].beta+.8276547241906798)<1e-6 and round(C.iloc[0].se,3)==round(original_se,3) and round(C.iloc[0].p,4)==.0148
    p32=L[L.model=='common_lags_leads'].p.to_numpy()
    print('S32:',p32,flush=True)
    assert np.max(abs(p32-[.0036,.1511,.0731]))<.000051
    assert abs(L[L.model=='common_lags_leads'].iloc[0].min_eig+.04044)<.00001
    for shift in range(-15,16):
        index=1990+(d.year-1990+shift)%31
        d['shift']=d.LOWESS30_coastal_loading*index.map(ann)
        b,_,info=fit(d,Q,['shift'])
        shifts.append(dict(shift=shift,beta=b[0],pct=100*np.expm1(.1*b[0]),**info))
    H=pd.DataFrame(shifts)
    actual=float(H[H['shift']==0].beta.iloc[0])
    assert abs(actual-C.iloc[0].beta)<1e-8
    H['abs_rank']=H.beta.abs().rank(method='min',ascending=False).astype(int)
    save(H,'time_shifts.csv')
    meta.update(abs_rank=int(H.loc[H['shift']==0,'abs_rank'].iloc[0]),n_shifts=len(H))
    paired_regional(d)

events=[1992,1997,2015]
def audit(d,known):
    q=basis(d)
    b,inf,mu,eta=fit(d,q,['E0'],internals=True)
    assert abs(b[0]+.82765472419068)<1.e-6
    assert np.max(abs(mu-d.fitted_production_t.to_numpy()/1.e6))<1.e-7
    # Local profile log-likelihood curvature. This is not a weight on causal effects.
    x=d.E0.to_numpy()
    xres=x-q@np.linalg.solve(q.T@(q*mu[:,None]),q.T@(x*mu))
    info=mu*xres**2
    assert np.allclose(inf[:,0],xres*(d.animal_total_tonnes.to_numpy()/1.e6-mu)/info.sum(),atol=1.e-9,rtol=1.e-7)
    y=d.animal_total_tonnes.to_numpy()
    loss=y*np.maximum(0,np.expm1(-b[0]*x))
    r=d[['year','iso3','country','region','animal_total_tonnes','E0']].copy()
    r['production_pct']=100*y/y.sum()
    r['loss_pct']=loss/loss.sum()*100
    r['curvature_pct']=100*info/info.sum()
    r['score_influence']=inf[:,0]
    r['absolute_influence']=abs(inf[:,0])
    cols=['production_pct','loss_pct','curvature_pct','score_influence','absolute_influence']
    econ=r.groupby('iso3')[cols].sum().sort_values('curvature_pct',ascending=False)
    yr=r.groupby('year')[cols].sum().sort_values('curvature_pct',ascending=False)
    save(r.sort_values('curvature_pct',ascending=False),'cells.csv')
    top={k:econ.nlargest(3,k).index.tolist() for k in cols[:3]}
    outcomes=[]
    def estimate(label,key,mask):
        sub=d[mask]
        rank=227 if label=='all' else None
        beta,v,det=fit(sub,basis(sub),['E0'],rank)
        _,V,df=v[0]
        se=V[0,0]**.5 if V[0,0]>0 else np.nan
        lo,hi=100*np.expm1(.1*(beta[0]+np.array([-1,1])*critical(df)*se))
        outcomes.append(dict(test=label,key=str(key),**det,beta=beta[0],pct=100*np.expm1(.1*beta[0]),
            lo=lo,hi=hi,se=se,v=V[0,0],change_pp=100*(np.exp(.1*beta[0])-np.exp(.1*b[0]))))
    estimate('all','none',np.ones(len(d),bool))
    for key in d.iso3.unique():estimate('iso',key,d.iso3!=key)
    for key in sorted(d.year.unique()):estimate('year',key,d.year!=key)
    for key,iso in top.items():estimate('top3_'+key,','.join(iso),~d.iso3.isin(iso))
    for k in events:estimate('event',k,~d.year.between(k-1,k+1))
    estimate('three_events','all_three',~d.year.isin([y+i for y in events for i in (-1,0,1)]))
    for key in yr.nlargest(3,'curvature_pct').index:
        for g in top['curvature_pct']:
            estimate('iso_year_cross',str(key)+'_'+g,(d.iso3!=g)&(d.year!=key))
    for _,row in r.nlargest(10,'absolute_influence').iterrows():
        estimate('one_cell',str(row.year)+'_'+row.iso3,~((d.iso3==row.iso3)&(d.year==row.year)))
    out=pd.DataFrame(outcomes)
    om=out.loc[out.test=='iso'].set_index('key')
    discrepancy=(om.beta-known.set_index('omitted_iso3').beta).abs()
    assert len(discrepancy)==100 and discrepancy.max()<1.e-6
    meta['max_archived_loo_beta_gap']=float(discrepancy.max())
    for key,tab in [('iso',econ),('year',yr)]:
        omit=out.loc[out.test==key].set_index('key')[['beta','pct','lo','hi','change_pp']].copy()
        if key=='year':omit.index=omit.index.astype(int)
        combined=tab.join(omit.add_prefix('omitting_'))
        save(combined.reset_index(),key+'_influence.csv')
        print('Top '+key,combined.iloc[:8].round(4).to_string(),flush=True)
    save(out,'exclusions.csv')
    print(out[~out.test.isin(['iso','year','one_cell','iso_year_cross'])][['test','key','n','pct','lo','hi']].round(4).to_string(index=False))
    print('Year omission',out[out.test=='year'].pct.agg(['min','max']).to_dict(),flush=True)
    return r

def solve(Q,y,eta0):
    """Strictly training-only PPML. The initial predictor is built from training outcomes."""
    gamma=Q.T@eta0
    for it in range(100):
        eta=Q@gamma;mu=np.exp(eta)
        score=Q.T@(y-mu)
        step=np.linalg.solve(Q.T@(mu[:,None]*Q),score)
        if np.max(abs(score))<1.e-10 and np.max(abs(step))<1.e-6:break
        obj=y@eta-mu.sum();deta=Q@step;alpha=1.
        while alpha>1.e-12:
            v=eta+alpha*deta
            if v.max()<34 and v.min()>-700 and y@v-np.exp(v).sum()>=obj-1.e-11:break
            alpha/=2
        assert alpha>1.e-12
        gamma+=alpha*step
    else:raise RuntimeError('no convergence')
    return eta,mu,float(abs(score).max())

def map_variant(d,tag,blocksize=False):
    # Normalised null score. Recompute the profile curvature for each possible loading map.
    # Direction and absolute rank are descriptive only: loadings are geographically structured.
    rg=d.groupby('iso3').region.first()
    if blocksize:
        initial=d.loc[d.year==1990].set_index('iso3').animal_total_tonnes.reindex(rg.index)
        assert initial.notna().all()
        # Three production strata within each broad region. Never split ties in initial-year output.
        bins=initial.groupby(rg).rank(method='average',pct=True).apply(lambda x:min(2,int(np.ceil(3*x)-1)))
        rg=rg+'_'+bins.astype(str)
    cc=pd.Categorical(d.iso3,categories=rg.index).codes
    cal=d.LOWESS30_NOAA_annual_excess_C.to_numpy()
    A=np.eye(len(rg))[cc]*cal[:,None]
    permutations=9999
    seed=20261216
    rng=np.random.default_rng(seed)
    ix=np.tile(np.arange(len(rg)),(1+permutations,1))
    for region in sorted(rg.unique()):
        j=np.flatnonzero(rg.values==region)
        ix[1:,j]=rng.permuted(ix[1:,j].copy(),axis=1)
    assert np.array_equal(ix[0],np.arange(len(rg)))
    assert (rg.to_numpy()[ix]==rg.to_numpy()[None,:]).all()
    assert (np.sort(ix,axis=1)==np.arange(len(rg))[None,:]).all()
    meta['permutation_seed']=seed
    rows=[];draws=pd.DataFrame({'draw':np.arange(1+permutations)})
    for reg in [False,True]:
        Q=basis(d,reg)
        y=d.animal_total_tonnes.to_numpy()/1.e6
        start=np.log(d.groupby('iso3').animal_total_tonnes.transform('mean').to_numpy()/1e6)
        eta,mu,score=solve(Q,y,start)
        a=A-Q@np.linalg.solve(Q.T@(mu[:,None]*Q),Q.T@(mu[:,None]*A))
        H=a.T@(a*mu[:,None]);g=a.T@(y-mu)
        for key in ['preloading','LOWESS30_coastal_loading']:
            w=d.groupby('iso3')[key].first().reindex(rg.index).to_numpy()
            assert np.allclose(A@w,d.pre if key=='preloading' else d.E0)
            maps=w[ix]
            denom=((maps@H)*maps).sum(1)
            assert denom.min()>0
            z=maps@g/np.sqrt(denom)
            # Scaling the outcome from tonnes to Mt changes the units, not the ordering.
            rank=1+int((np.abs(z[1:])>=abs(z[0])).sum())
            rows.append(dict(sample=tag,permutation_groups=rg.nunique(),n=len(d),countries=len(rg),region=reg,loading=key,observed=z[0],abs_rank=rank,positions=len(z),
                         other_as_extreme=rank-1,other_as_extreme_fraction=(rank-1)/permutations,
                         random_median=np.median(z[1:]),null_max_score=score))
            draws[('region_' if reg else 'year_')+key]=z
    
    
    return rows,draws

def geography(d):
    balanced=d.groupby('iso3').size()
    full=d.iso3.isin(balanced[balanced.eq(31)].index)
    nine=[k+o for k in events for o in (-1,0,1)]
    specs=[('full',d,False),('balanced',d[full],False),('balanced_size',d[full],True),
           ('no_2015',d[d.year.ne(2015)],False),('no_1997',d[d.year.ne(1997)],False),
           ('no_2015_1997',d[~d.year.isin([1997,2015])],False),
           ('no_three_events',d[~d.year.isin(nine)],False),
           ('no_CHL',d[d.iso3.ne('CHL')],False),('no_PER',d[d.iso3.ne('PER')],False),
           ('no_CHN',d[d.iso3.ne('CHN')],False),('no_CHL_PER',d[~d.iso3.isin(['CHL','PER'])],False)]
    records=[];draws=[]
    for label,sub,strata in specs:
        r,v=map_variant(sub,label,strata)
        records.extend(r)
        draws.append(v.assign(sample=label))
    S=pd.DataFrame(records)
    save(S,'spatial_summary.csv')
    pd.concat(draws).to_csv(OUT/'spatial_scores.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.12g')


    print(S.pivot(index='sample',columns=['loading','region'],values='abs_rank').to_string(),flush=True)
def differences(d):
    # Ex post split. Estimate the difference in slopes directly in one joint model.
    nine=[k+o for k in events for o in (-1,0,1)]
    group=d.year.isin(nine).to_numpy()
    rows=[]
    for reg in [False,True]:
        q=basis(d,reg)
        for term in ['E0','pre']:
            data=d.copy()
            data['inside']=data[term]*group
            data['other']=data[term]*(~group)
            beta,covs,det=fit(data,q,['inside','other'])
            for cluster,V,df in covs:
                for name,g in [('inside',[1,0]),('outside',[0,1]),('inside_minus_outside',[1,-1])]:
                    g=np.asarray(g)
                    ev=float(np.linalg.eigvalsh(V).min())
                    var=g@V@g
                    se=np.sqrt(var) if var>0 else np.nan
                    b=g@beta
                    p=tp(b/se,df) if se>0 else np.nan
                    rows.append(dict(region=reg,exposure=term,cluster=cluster,contrast=name,df=df,
                              min_eig=ev,variance=var,beta=b,lo=b-critical(df)*se,hi=b+critical(df)*se,p=p,
                              change=100*np.expm1(.1*b) if name!='inside_minus_outside' else np.nan))
    v=pd.DataFrame(rows)
    print('Split',v[v.cluster.eq('two_way')].round(4).to_string(index=False),flush=True)
    save(v,'event_interactions.csv')


def heldout(d):
    sizes=d.groupby('iso3').size()
    good=sizes[sizes==31].index
    base=d[d.iso3.isin(good)].copy()
    assert len(good)==61 and len(base)==1891
    meta['balanced_share']=float(base.animal_total_tonnes.sum()/d.animal_total_tonnes.sum())
    annual=[];complete=[]
    diagnostic=[]
    for drop in ['none','CHN','CHL']:
        z=base.loc[base.iso3!=drop].copy()
        ordered=sorted(z.iso3.unique())
        for center in list(range(1991,2020))+[0]:
            removed=[center-1,center,center+1] if center else [k+o for k in events for o in [-1,0,1]]
            train=z.loc[~z.year.isin(removed)]
            hold=z.loc[z.year.isin(removed)].sort_values(['year','iso3'])
            assert len(train)+len(hold)==len(z) and len(hold)==len(ordered)*len(removed)
            assert not set(train.year)&set(hold.year)
            # Predictions use country intercepts and slopes estimated in the training period.
            # Any common trend or year-specific intercept cancels in the within-year shares.
            def C(a):
                one=np.eye(len(ordered))[pd.Categorical(a.iso3,categories=ordered).codes]
                return np.column_stack((one,one*((a.year.to_numpy()-2005)/15)[:,None]))
            country=C(train)
            T=pd.get_dummies(train.year,dtype=float).to_numpy()
            B=np.column_stack((country,T))
            u,s,v=np.linalg.svd(B,full_matrices=False)
            J=s>s[0]*1.e-12
            q=np.ascontiguousarray(u[:,J])
            assert q.shape[1]==B.shape[1]-2
            inverse=(v[J].T/s[J])@q.T
            y=train.animal_total_tonnes.to_numpy()/1.e6
            initial=np.log(train.groupby('iso3').animal_total_tonnes.transform('mean').to_numpy()/1.e6)
            def linear(eta):
                coef=inverse@eta
                assert np.max(abs(B@coef-eta))<1.e-7
                return C(hold)@coef[:country.shape[1]]
            def normalize(logw):
                A=logw.reshape(len(removed),-1)
                w=np.exp(A-A.max(1,keepdims=True))
                return w/w.sum(1,keepdims=True)
            eta0,_,err0=solve(q,y,initial)
            ref=normalize(linear(eta0))
            for key in ['pre','E0']:
                x=train[key].to_numpy()
                xr=x-q@(q.T@x);scale=np.linalg.norm(xr)
                X=np.column_stack([q,xr/scale])
                eta,mu,err=solve(X,y,initial)
                b=float(xr@eta/scale**2)
                pred0=linear(eta-x*b)
                pred1=pred0+hold[key].to_numpy()*b
                withx,no=normalize(pred1),normalize(pred0)
                observed=hold.animal_total_tonnes.to_numpy().reshape(len(removed),-1)
                actual=observed/observed.sum(1,keepdims=True)
                assert np.allclose(actual.sum(1),1) and np.allclose(withx.sum(1),1)
                def scores(P):
                    mask=actual>0
                    R=np.zeros_like(P)
                    R[mask]=actual[mask]*np.log(actual[mask]/P[mask])
                    return {'TV':50*abs(P-actual).sum(1),'RMSE':100*np.sqrt(np.mean((P-actual)**2,axis=1)),'KL':R.sum(1)}
                errX=scores(withx);errRef=scores(ref);errNo=scores(no)
                ctx=dict(omitted_iso=drop,loading=key,center=center,major=center in events,
                     n_economies=len(ordered),train_n=len(train),train_beta=b,train_pct=100*np.expm1(.1*b),
                     max_score=max(err,err0),train_warm_max=train.LOWESS30_NOAA_annual_excess_C.max())
                for j,yr in enumerate(removed):
                    idx=hold.year.eq(yr)
                    intensity=hold.loc[idx,'LOWESS30_NOAA_annual_excess_C'].iloc[0]
                    rec=dict(**ctx,year=yr,warm_index=intensity)
                    for name in errX:
                        rec[name+'_exposure']=errX[name][j]
                        rec[name+'_refit_base']=errRef[name][j]
                        rec[name+'_zero_base']=errNo[name][j]
                        rec[name+'_gain_refit']=errRef[name][j]-errX[name][j]
                        rec[name+'_gain_zero']=errNo[name][j]-errX[name][j]
                        if intensity==0:
                            assert abs(rec[name+'_gain_zero'])<1.e-9
                            rec[name+'_gain_zero']=0.
                    annual.append(rec)
                    for kk,iso in enumerate(ordered):
                        act=actual[j,kk]
                        gain=lambda a:50*(abs(a[j,kk]-act)-abs(withx[j,kk]-act))
                        complete.append(dict(omitted_iso=drop,loading=key,center=center,year=yr,iso3=iso,
                                  observed_pct=100*act,fit_pct=100*withx[j,kk],refit_pct=100*ref[j,kk],zero_pct=100*no[j,kk],
                                  TV_gain_refit=gain(ref),TV_gain_zero=gain(no)))
    A=pd.DataFrame(annual);Cdata=pd.DataFrame(complete)
    key=['omitted_iso','loading','center']
    names=[a for a in A.columns if a.startswith(('TV_','RMSE_','KL_'))]
    folds=A.groupby(key,as_index=False)[['train_pct']+names].mean()
    assert A.max_score.max()<1.e-9
    check=Cdata.groupby(key+['year'])[['TV_gain_refit','TV_gain_zero']].sum()
    assert np.allclose(check,A.set_index(key+['year']).sort_index()[['TV_gain_refit','TV_gain_zero']])
    save(A,'holdout_annual.csv');save(folds,'holdout_folds.csv');save(Cdata,'holdout_economies.csv')
    G=Cdata[Cdata.center.isin(events)].groupby(['omitted_iso','loading','iso3'],as_index=False)[['TV_gain_refit','TV_gain_zero']].mean()
    save(G,'holdout_contributions.csv')
    for drop in ['none','CHN','CHL']:
        for model in ['pre','E0']:
            g=folds[(folds.omitted_iso==drop)&(folds.loading==model)]
            for lab,ids in [('all_sliding',g.center>0),('major_separate',g.center.isin(events)),('major_together',g.center==0)]:
                a=g[ids]
                diagnostic.append(dict(omitted_iso=drop,loading=model,comparison=lab,folds=len(a),
                                     n_better_refit=int((a.TV_gain_refit>1.e-10).sum()),
                                     n_better_zero=int((a.TV_gain_zero>1.e-10).sum()),**a[names].mean().to_dict()))
    D=pd.DataFrame(diagnostic)
    save(D,'holdout_summary.csv')
    print('Heldout events',flush=True)
    print(folds[(folds.omitted_iso=='none')&(folds.loading=='pre')&folds.center.isin(events+[0])][['center','train_pct','TV_exposure','TV_refit_base','TV_zero_base','TV_gain_refit','TV_gain_zero']].round(5).to_string(index=False))
    print(D[['omitted_iso','loading','comparison','n_better_refit','n_better_zero','TV_gain_refit','TV_gain_zero']].round(5).to_string(index=False))
    return D


def ppml(y,W,t,x,start):
    # y: economies x training years. Eliminate economy intercepts and trends at each Newton step.
    # Year offsets at first and last training year are set to zero for identification.
    n,m=y.shape
    add=x is not None
    X=x if add else np.zeros_like(y)
    eta,inter,trend=[a.copy() for a in start]
    b=0.
    p=m-2+int(add)
    for it in range(100):
        mu=np.exp(eta)
        H=mu*W
        g=W*(y-mu)
        h0=H.sum(1);h1=H@t;h2=H@(t*t)
        det=h0*h2-h1*h1
        assert (det>0).all()
        s=np.stack([g.sum(1),g@t],axis=1)
        inv=np.array([[h2,-h1],[-h1,h0]]).transpose(2,0,1)/det[:,None,None]
        B=np.empty((n,2,p))
        B[:,0,:m-2]=H[:,1:-1]
        B[:,1,:m-2]=H[:,1:-1]*t[1:-1]
        A=np.zeros((p,p));A[:m-2,:m-2]=np.diag(H[:,1:-1].sum(0))
        u=np.empty(p);u[:m-2]=g[:,1:-1].sum(0)
        if add:
            HX=H*X
            B[:,0,-1]=HX.sum(1);B[:,1,-1]=HX@t
            A[-1,:m-2]=A[:m-2,-1]=HX[:,1:-1].sum(0)
            A[-1,-1]=(HX*X).sum()
            u[-1]=(g*X).sum()
        norm=max(abs(u).max(),abs(s).max())
        b2=B.reshape(-1,p)
        h=inv@B
        k=(inv@s[:,:,None])[:,:,0]
        dz=np.linalg.solve(A-b2.T@h.reshape(-1,p),u-b2.T@k.ravel())
        dc=k-(h@dz)
        db=float(dz[-1]) if add else 0.
        shift=dc[:,0,None]+dc[:,1,None]*t+db*X
        shift[:,1:-1]+=dz[:m-2]
        if norm<1.e-9 and np.max(abs(shift))<2.e-6 and abs(db)<1.e-7:
            return (eta,inter,trend),b,it+1,norm
        obj=(W*(y*eta-mu)).sum()
        alpha=1.
        while alpha>1.e-12:
            trial=eta+alpha*shift
            if trial.max()<34 and trial.min()>-700 and (W*(y*trial-np.exp(trial))).sum()>=obj-1.e-11*max(abs(obj),1.):break
            alpha/=2
        if alpha<=1.e-12:raise RuntimeError('Line search failed')
        eta=trial;inter+=alpha*dc[:,0];trend+=alpha*dc[:,1];b+=alpha*db
    raise RuntimeError('Fit failed to converge')

def validate_heldout(d,ann):
    joined=io.BytesIO()
    for path in files[2:]:
        with zipfile.ZipFile(path) as part:joined.write(part.read(part.namelist()[0]))
    with zipfile.ZipFile(joined) as z:
        plan=np.load(io.BytesIO(member(z,'resampling_design.npz').read()),allow_pickle=False)
        co=plan['countries'];years=plan['years'];order=plan['loading_row']
        loads=pd.read_csv(member(z,'loading_draws.csv.gz'),compression='gzip')[list(co)].to_numpy()
        assert np.array_equal(np.sort(order),np.arange(1000))
    cw,tw=plan['country_weights'],plan['year_weights']
    Y=d.pivot(index='iso3',columns='year',values='animal_total_tonnes').loc[co,years]
    eligible=~Y.isna().any(axis=1).to_numpy()
    assert eligible.sum()==61
    original=d.groupby('iso3').LOWESS30_coastal_loading.first().reindex(co).to_numpy()[eligible]
    WIndex=ann.loc[years].to_numpy()
    point=pd.read_csv(OUT/'holdout_folds.csv')
    point=point[(point.omitted_iso=='none')&(point.loading=='E0')].set_index('center')
    def norm(eta):
        a=np.exp(eta-eta.max(axis=0));return a/a.sum(axis=0)
    draws=[];checks=[]
    for center in events+[0]:
        test=np.isin(years,[c+o for c in ([center] if center else events) for o in (-1,0,1)])
        train=~test
        y=Y.to_numpy()[eligible][:,train]/1.e6
        observed=Y.to_numpy()[eligible][:,test]
        observed/=observed.sum(axis=0)
        t=(years[train]-2005)/15
        future=(years[test]-2005)/15
        c0=np.log(y.mean(axis=1))
        start=(np.tile(c0[:,None],(1,len(t))),c0,np.zeros_like(c0))
        def error(eta):return 50*np.mean(np.abs(norm(eta)-observed).sum(axis=0))
        def lin(z):return z[1][:,None]+z[2][:,None]*future
        steady=ppml(y,np.ones_like(y),t,None,start)[0]
        for j in range(-1,1000):
            w=np.ones_like(y) if j<0 else cw[j,eligible,None]*tw[j,train]
            L=original if j<0 else loads[order[j],eligible]
            X=L[:,None]*WIndex[train]
            Xtest=L[:,None]*WIndex[test]
            n0,_,it0,u0=ppml(y,w,t,None,steady)
            n1,b,it1,u1=ppml(y,w,t,X,n0)
            base=error(lin(n0));zero=error(lin(n1));fit=error(lin(n1)+b*Xtest)
            values=dict(train_beta=b,TV_exposure=fit,TV_refit_base=base,TV_zero_base=zero,TV_gain_refit=base-fit,TV_gain_zero=zero-fit)
            if j<0:
                for k in values:
                    expected=point.loc[center,k] if k!='train_beta' else 10*np.log1p(point.loc[center,'train_pct']/100)
                    checks.append(abs(expected-values[k]))
                    assert checks[-1]<2.e-6,(k,expected,values[k])
            else:draws.append(dict(center=center,draw=j,load_row=int(order[j]),**values,iterations_ref=it0,iterations_exp=it1,max_score=max(u0,u1)))
        print('Paired fits',center,len(draws),flush=True)
    D=pd.DataFrame(draws)
    assert len(D)==4000 and D.max_score.max()<1.e-9
    save(D,'paired_holdout_draws.csv')
    results=[]
    for name in events+[0,'separate_mean']:
        for term in ['TV_gain_refit','TV_gain_zero']:
            if name=='separate_mean':
                vec=D[D.center.isin(events)].groupby('draw')[term].mean()
                ref=point.loc[events,term].mean()
            else:
                vec=D[D.center==name][term]
                ref=point.loc[name,term]
            l,m,h=np.quantile(vec,[.025,.5,.975])
            results.append(dict(window=name,metric=term,point=ref,lo=l,median=m,hi=h,improved=int((vec>0).sum()),n=len(vec)))
    save(results,'paired_holdout_summary.csv')
    print(pd.DataFrame(results).round(6).to_string(index=False))
    print('Largest disagreement',max(checks),'maximum score',D.max_score.max())

def holm(values):
    a=np.array(values,float)
    order=np.argsort(np.nan_to_num(a,nan=1.))
    x=np.empty_like(a)
    x[order]=np.minimum(1,np.maximum.accumulate(np.nan_to_num(a[order],nan=1.)*np.arange(len(a),0,-1)))
    x[~np.isfinite(a)]=np.nan
    return x

def warm(ni,resid,ann):
    # Within-year robustness: months Feb-Nov use raw Jan-Dec for their central three-month averages.
    # The one-sided background applies the endpoint of the same local linear kernel to the last 360 months.
    x=ni.to_numpy()
    distance=np.arange(-359,1,dtype=float)
    w=(1-(abs(distance)/359)**3)**3
    s0=w.sum();s1=w@distance;s2=w@(distance**2)
    filt=w*(s2-s1*distance)/(s0*s2-s1**2)
    windows=np.lib.stride_tricks.sliding_window_view(x,360)
    trailing=np.r_[np.repeat(np.nan,359),x[359:]-windows@filt]
    years=pd.DatetimeIndex(ni.index).year
    def excess(v):
        return (pd.Series(v).rolling(3,center=True).mean()-.5).clip(lower=0).to_numpy().reshape(-1,12)
    centered=excess(resid(ni))
    aft=excess(trailing)
    m=pd.DataFrame(centered,index=np.unique(years),columns=range(1,13))
    series=pd.DataFrame(dict(original=centered.mean(1),interior=centered[:,1:11].mean(1),
                   trailing_interior=aft[:,1:11].mean(1)),index=m.index)
    assert np.allclose(series.original.loc[1988:2020],ann.loc[1988:2020],rtol=0,atol=1.e-10)
    assert not series.loc[1988:2020].isna().any().any()
    save(series.loc[1988:2020].rename_axis('year').reset_index(),'climate_windows.csv')
    return m,series

def timing(d,series):
    rows=[];terms_out=[]
    s=d.loc[d.year.le(2018)].copy()
    assert len(s)==2285 and s.iso3.nunique()==98
    for reg in [False,True]:
        q=basis(s,reg)
        for k in series:
            # Hold original fitted loadings constant to isolate the changes to annual index construction.
            l=s.LOWESS30_coastal_loading
            for offset,key in [(0,'E0'),(-1,'L1'),(-2,'L2'),(1,'F1'),(2,'F2')]:
                s[key]=l*(s.year+offset).map(series[k])
            for dyn in [False,True]:
                terms=['E0']+(['L1','L2'] if dyn else [])+['F1','F2']
                b,covs,info=fit(s,q,terms)
                for cluster,V,df in covs:
                    h=V[-2:,-2:]
                    ev,u=np.linalg.eigh(h)
                    z=b[-2:]
                    if ev.min()>0:
                        part=(z@u)**2/ev
                        F=part.sum()/2
                        share=part[0]/part.sum()
                        prob=(1+2*F/df)**(-df/2)
                        assert abs(2*F-z@np.linalg.solve(h,z))<1e-6
                    else:
                        F=prob=share=np.nan
                    label=dict(window=k,region=reg,lags=dyn,cluster=cluster)
                    for j,name in enumerate(terms):
                        se=np.sqrt(V[j,j]) if V[j,j]>0 else np.nan
                        terms_out.append(dict(**label,term=name,beta=b[j],SE=se,p=tp(b[j]/se,df) if se>0 else np.nan))
                    rows.append(dict(**label,**info,df=df,beta=b[0],lead1=z[0],lead2=z[1],F=F,p=prob,
                          eigen_min_full=np.linalg.eigvalsh(V).min(),eigen_min_leads=ev.min(),
                          eigen_max_leads=ev.max(),weak_direction_share=share,
                          estimate_corr=h[0,1]/np.sqrt(h[0,0]*h[1,1]) if min(h.diagonal())>0 else np.nan))
    r=pd.DataFrame(rows);tt=pd.DataFrame(terms_out)
    r['holm_12']=r.groupby('cluster').p.transform(holm)
    save(r,'timing_joint.csv');save(tt,'timing_terms.csv')
    orig=r[(r.window=='original')&(r.cluster=='two_way')].p.to_numpy()
    assert np.allclose(orig,[.7812085411,.0035567770,.0197662526,np.nan],equal_nan=True,atol=1e-8)
    print('Timing (annual exposure t+1 and t+2)',flush=True)
    print(r[r.cluster=='two_way'][['window','region','lags','p','holm_12','estimate_corr','weak_direction_share']].round(5).to_string(index=False),flush=True)
    return r

def covariance(I,cc,yy,ranks):
    I=np.asarray(I,float)
    if I.ndim==1:I=I[:,None]
    n=len(I)
    scaled=I*np.sqrt((n-1)/(n-np.asarray(ranks)))
    def meat(v):
        code,g=pd.factorize(v)
        ng=len(g)
        assert min(code)>=0 and ng>1
        a=np.zeros((ng,scaled.shape[1]))
        np.add.at(a,code,scaled)
        return (a.T@a)*ng/(ng-1),ng
    vc,nc=meat(cc);vy,ny=meat(yy)
    # Repeated months share the same country x year cluster at the intersection.
    vi,ncy=meat(np.asarray(pd.Categorical(cc).codes,dtype='int64')*10000+np.asarray(yy))
    return [('two_way',vc+vy-vi,min(nc,ny)-1),('country',vc,nc-1),('year',vy,ny-1)]

def ols(d,q,y,terms):
    x=d[terms].to_numpy(dtype=float);y=d[y].to_numpy(float)
    x=x-q@(q.T@x);y=y-q@(q.T@y)
    assert np.linalg.matrix_rank(x)==len(terms)
    a=x@np.linalg.inv(x.T@x)
    b=a.T@y
    return b,(y-x@b)[:,None]*a,len(terms)+q.shape[1]

def summarize(ctx,coef,variance,df,scale=0.1,transform=None):
    se=np.sqrt(variance) if variance>0 else np.nan
    ci=coef+np.array([-1,1])*critical(df)*se
    vals=scale*np.r_[coef,ci]
    if transform=='ratio':vals=100*np.expm1(vals)
    return dict(**ctx,df=df,coef=coef,se=se,variance=variance,p=tp(coef/se,df) if se>0 else np.nan,
                change=vals[0],lo=vals[1],hi=vals[2])

def groups(d):
    return dict(n=len(d),economies=d.iso3.nunique(),years=d.year.nunique(),start=d.year.min(),end=d.year.max())
def annual_setup(d,coast):
    co=coast.copy()
    co.index=pd.DatetimeIndex(co.index).year
    sst=co.groupby(level=0).mean().loc[1990:2020].rename_axis(index='year',columns='iso3').stack().rename('sst').reset_index()
    d=d.merge(sst,how='left',validate='one_to_one')
    assert d.sst.notna().all()
    for km in [50,100]:
        tab=pd.read_excel(BOOK,sheet_name='Chlorophyll native '+str(km))
        assert (tab.valid_months>=9).all()
        d=d.merge(tab[['iso3','year','chl_log_anomaly']].rename(columns={'chl_log_anomaly':'chl'+str(km)}),
              how='left',on=['iso3','year'],validate='one_to_one')
    return d

def monthly(d,coast,m):
    # Work on complete 12-month economy-year cells to keep the within-year projection exact.
    # Remove each economy-year mean, then project every month on economy and
    # year (or region-year) dummies. This absorbs economy-specific seasonality
    # plus unrestricted monthly global (or regional) shocks.
    base=d[['iso3','region','year']].copy()
    base['loading']=d.preloading
    assert np.allclose(base.loading*d.LOWESS30_NOAA_annual_excess_C,d.pre)
    co=coast.stack().rename('val').reset_index()
    co['year']=pd.to_datetime(co.date).dt.year;co['month']=pd.to_datetime(co.date).dt.month
    sst=co.pivot(index=['iso3','year'],columns='month',values='val')
    tabs={'sst':sst}
    results=[];rot=[]
    for outcome,raw in tabs.items():
        f=base
        for tag,omit in [('all',[]),('no_PER',['PER']),('no_CHL',['CHL']),('no_CHN',['CHN']),
                     ('no_1991_93',list(range(1991,1994))),('no_1996_98',list(range(1996,1999))),
                     ('no_2014_16',list(range(2014,2017))),
                     ('no_three_windows',[1991,1992,1993,1996,1997,1998,2014,2015,2016])]:
            df=f.loc[~f.iso3.isin(omit)] if omit and isinstance(omit[0],str) else f.loc[~f.year.isin(omit)]
            if len(df)==len(f) and tag!='all':continue
            yi=df.year.to_numpy()
            y0=raw.reindex(pd.MultiIndex.from_frame(df[['iso3','year']])).to_numpy(float)
            assert y0.shape==(len(df),12) and np.isfinite(y0).all()
            years=np.unique(yi)
            for reg in [False,True]:
                code=df.region+'_'+df.year.astype(str) if reg else df.year
                Z=np.column_stack((pd.get_dummies(df.iso3,dtype=float),pd.get_dummies(code,dtype=float)))
                u,s,_=np.linalg.svd(Z,full_matrices=False)
                q=np.ascontiguousarray(u[:,s>s[0]*1.e-12])
                n=len(df)
                rank=n+11*q.shape[1]+1
                def center(a):
                    a=a-a.mean(1,keepdims=True)
                    return a-q@(q.T@a)
                Y=center(y0)
                assert abs(Y.mean(1)).max()<1.e-8 and abs(Z.T@Y).max()<1.e-7
                def exposure(yy):
                    return center(df.loading.to_numpy()[:,None]*m.loc[yy].to_numpy())
                X=exposure(yi)
                assert abs(X.mean(1)).max()<1.e-9 and abs(Z.T@X).max()<1.e-7
                ss=(X**2).sum()
                b=float((X*Y).sum()/ss)
                infl=(X*(Y-b*X)/ss).ravel()
                info=dict(outcome=outcome,region=reg,sample=tag,**groups(df),months=n*12,rank=rank)
                for cluster,V,dfres in covariance(infl,np.repeat(df.iso3.to_numpy(),12),np.repeat(yi,12),rank):
                    results.append(summarize(dict(**info,cluster=cluster),b,V[0,0],dfres,transform=None if outcome=='sst' else 'ratio'))
                if tag=='all':
                    # Synchronised year rotations preserve all within-year month positions.
                    for shift in range(len(years)):
                        assert len(years)==years.max()-years.min()+1
                        xx=exposure(years[(yi-years.min()+shift)%len(years)])
                        rot.append(dict(outcome=outcome,region=reg,shift=shift,beta=float((xx*Y).sum()/(xx**2).sum())))
    rows=pd.DataFrame(results)
    save(rows,'monthly_sst.csv')
    result=pd.DataFrame(rot)
    result['abs_rank']=result.groupby(['outcome','region']).beta.transform(lambda x:x.abs().rank(ascending=False,method='min'))
    save(result,'monthly_sst_rotations.csv')
    return rows

def annual(d):
    env=[];products=[]
    for reg in [False,True]:
        for outcome in ['sst','chl50','chl100']:
            df=d.loc[d[outcome].notna()].copy()
            q=basis(df,reg)
            for term in ['E0','pre']:
                xc=[term]
                b,I,K=ols(df,q,outcome,xc)
                ctx=dict(outcome=outcome,region=reg,exposure=term,**groups(df))
                for cluster,V,dfres in covariance(I,df.iso3,df.year,K):
                    env.append(summarize(dict(**ctx,cluster=cluster),b[0],V[0,0],dfres,
                                         transform=None if outcome=='sst' else 'ratio'))
                if outcome=='sst':continue
                # Product of the two conditional associations. Account for shared scores.
                u,J,Jrank=fit(df,q,[term,outcome],getinf=True)
                for cluster,V,dfres in covariance(np.c_[I[:,0],J[:,1]],df.iso3,df.year,[K,Jrank]):
                    a=b[0];v=u[1]
                    e=np.linalg.eigvalsh(V).min()
                    abvar=float(np.array([v,a])@V@np.array([v,a]))
                    for stat,z,var in [('a',a,V[0,0]),('b',v,V[1,1]),('ab',a*v,abvar)]:
                        if stat=='ab' and e<=0:var=np.nan
                        products.append(summarize(dict(**ctx,cluster=cluster,stat=stat,min_eig=e,cov_ab=V[0,1]),
                                                  z,var,dfres,transform='ratio'))
    E=pd.DataFrame(env);P=pd.DataFrame(products)
    E['holm_12']=E.groupby('cluster').p.transform(holm)
    P['holm_8']=P.groupby(['cluster','stat']).p.transform(holm)
    save(E,'annual_environment.csv')
    save(P,'annual_products.csv')
    return E,P


GUIDE = """Supplementary Data 1 | Historical exposure and production diagnostics

These exploratory checks accompany Supplementary Notes 1, 2, 3 and 9. They
supplement the existing Supplementary Data 1 workbook and disparities archive.
The analyses use the existing matched records. No new figure numbering applies.
Run SI/Part1/historical_diagnostics.py --verify from the GitHub repository using
Python with NumPy, pandas and openpyxl. Inputs and software versions are listed
in checks.json. The script runs without downloads or private inputs.

Conventions
E0 is matched exposure using the original coastal loading. pre uses the
pre-1990 background for the loading step only. L1 and L2 denote exposures one
and two years earlier, F1 and F2 one and two years later. region or region_year
denotes region-by-year effects in annual fits and region-by-year-month effects
in monthly fits. A false flag denotes a common time effect. Country trends
remain in all annual models. Two_way denotes country and year clustering.
Analytical confidence limits condition on the estimated loadings. Paired
ranges use the 2.5th and 97.5th percentiles across 1,000 refits. NA denotes a statistic that is undefined or does not apply. Estimates are
exploratory. Holm columns adjust within the family and clustering shown.
Raw P values refer to the stated specification.

Supplementary Note 1, sections S1.1 to S1.3
loading_check gives archived, reconstructed and strictly pre-1990 loadings.
coefficients contains log-mean slopes, design ranks, clustering, sample sizes
and percentage changes per 0.1 degree C. For the original rank-227 fit,
checks.json also gives the original-basis pseudoinverse SE. The orthogonal
basis SE at the same rank agrees at the reported precision. paired_regional
uses identical archived draws, countries and years in the original and
region-by-year specifications. The original column is read from the archive.
exclusions includes single-year, country and combined omissions. three_events
omits all nine years. event_interactions estimates both slopes jointly using
common controls and tests the difference on the coefficient scale. cells,
iso_influence and year_influence report fitted production weights, exposure
information and score contributions. curvature_pct is the share of the sum of
fitted output multiplied by squared residual exposure after projecting on the
weighted nuisance design. These shares do not represent causal contributions.

spatial_summary ranks the absolute exposure score under the no-exposure model,
divided by the square root of its profile curvature. For each alternative map,
a country's loading changes for all years together. The five regions are
Africa, the Americas, Asia, Europe and Oceania. In balanced_size, baseline
production ranks form three strata per region, retaining ties. spatial_scores
contains all 10,000 scores per sample, including the observed map (draw 0).
The ranks are descriptive. Countries are not assumed to be exchangeable.
time_shifts compares common circular shifts of the annual signal, also
descriptively. Rankings are by absolute coefficient for these shifts.

Supplementary Note 2
holdout_annual, holdout_folds and holdout_summary give annual, window and mean
errors for 61 economies with complete production records in 1990-2020.
center=0 holds out all three event windows at once. omitted_iso=none is the
full balanced panel. TV is half the sum of absolute share errors, measured
in percentage points. RMSE is the root mean squared share error in percentage
points. KL is the Kullback-Leibler divergence of observed from fitted shares.
A positive gain means lower error with exposure. The refit comparator excludes
exposure and refits all controls. The zero comparator sets exposure to zero
without refitting the controls. holdout_economies and holdout_contributions
decompose the errors. Cross-validation uses realised SST and may use production
from years later than the event. Sliding windows overlap.
paired_holdout_draws and paired_holdout_summary use the original archived
loading and weight draws. In each training fold both models are fully refitted.
Evaluation uses unweighted observed shares. separate_mean averages over the
three separately held-out windows within each draw before taking quantiles.

Supplementary Note 3, sections S3.2 and S3.10
monthly_sst reports the contrast in degrees C per 0.1 degree C of monthly
exposure using pre-1990 loadings. n counts economy-years and months counts
monthly observations. The monthly model absorbs economy-year, economy by
calendar month and common or regional year-month effects. The intersection
cluster sums all months within the economy-year. monthly_sst_rotations shifts
the climate signal by whole years, keeping the calendar month fixed.
annual_environment reports annual SST contrasts in degrees C and relative
chlorophyll changes in percent. annual_products uses the native 50-km and
100-km records. a is the association of the exposure index with log chlorophyll,
b the coefficient of log chlorophyll in the PPML production model controlling
for exposure, and ab their product. The joint delta-method variance uses the
covariance of the two score contributions. change, lo and hi for a, b and ab
are on a percentage scale per 0.1 unit of their respective predictor. The
product is descriptive. Fig. S11 and Table S8 retain the archived index.

Supplementary Note 9
lead_tests compares the two lead terms on the same records and calendar years
as Table S32. timing_joint and timing_terms also compare the original window,
February to November averages of centred three-month values, and the latter
with a trailing 360-month background (climate_windows). A non-positive-definite
lead block gives no joint test. min_eig or eigen_min_full is the smallest
eigenvalue for the matrix of exposure terms, not the lead submatrix. A nearly
singular block can lead to unstable tests even if a statistic can be calculated.
"""
ARCHIVE = ROOT/'SI'/'Tables'/'Supplementary_Data_1_diagnostics.zip'

def write_zip(path):
    with zipfile.ZipFile(path,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for f in sorted(OUT.iterdir()):
            entry=zipfile.ZipInfo(f.name)
            entry.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(entry,f.read_bytes())

def verify():
    # Allow small numerical and solver-iteration differences across BLAS versions.
    with zipfile.ZipFile(ARCHIVE) as z:
        assert set(z.namelist())=={f.name for f in OUT.iterdir()}
        assert json.loads(z.read('checks.json'))['sha256']==meta['sha256']
        for f in sorted(OUT.iterdir()):
            if f.suffix not in ['.csv','.gz']:continue
            kind='gzip' if f.suffix=='.gz' else None
            ref=pd.read_csv(io.BytesIO(z.read(f.name)),compression=kind)
            cur=pd.read_csv(f,compression=kind)
            assert ref.shape==cur.shape and list(ref)==list(cur),f.name
            for k in cur:
                if k in ('iterations','max_score','region_max_score','region_iter','iterations_exp','iterations_ref','null_max_score'):continue
                if pd.api.types.is_numeric_dtype(cur[k]):
                    np.testing.assert_allclose(cur[k].to_numpy(float),ref[k].to_numpy(float),equal_nan=True,
                        atol=1e-6,rtol=1e-5,err_msg=f.name+' '+k)
                else:
                    assert cur[k].fillna('').equals(ref[k].fillna('')),(f.name,k)
    print('PASS: diagnostic results match the deposited tables.')

def main():
    global OUT
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--verify',action='store_true')
    group.add_argument('--output',type=Path,help='New ZIP path. Existing files are not overwritten.')
    args=ap.parse_args()
    if args.output and args.output.exists():ap.error('Choose an unused output path.')
    with tempfile.TemporaryDirectory(prefix='aquaculture-diagnostics-') as tmp:
        OUT=Path(tmp)
        d,ann,known,ni,coast,resid=load()
        historical(d,ann)
        audit(d,known)
        geography(d)
        differences(d)
        heldout(d)
        validate_heldout(d,ann)
        m,series=warm(ni,resid,ann)
        timing(d,series)
        monthly(d,coast,m)
        annual(annual_setup(d,coast))
        (OUT/'checks.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')
        (OUT/'README.txt').write_text(GUIDE,encoding='utf-8')
        if args.output:
            write_zip(args.output)
            print('Created',args.output)
        else:verify()

if __name__=='__main__':
    main()
