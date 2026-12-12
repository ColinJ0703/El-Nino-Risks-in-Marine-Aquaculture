from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import linalg
from scipy.stats import t, f

root=Path.cwd()
run=root/'workflow'
def source_data(part):
    return root.parent / f'Part{part}/Source_Data/csv/Figure{part}'

p=pd.read_csv(run/'historical/analysis_panel_a/country_year_adjusted_data.csv.gz')
faod=run/'national_inputs/JT/Figure2/broader_evidence_20261119/results'
recon=pd.read_csv(faod/'FAO2026_scope_reconciliation.csv')
absent=recon.loc[recon.state.eq('no FAO marine record'),['iso3','year','animal_total_tonnes']]
beta0=-.8276547241906798
report={}

def fit(d,trends=True,base=None):
    c=pd.get_dummies(d.iso3,dtype=float).to_numpy()
    ye=pd.get_dummies(d.year,drop_first=True,dtype=float).to_numpy()
    B=np.c_[c,ye]
    if trends: B=np.c_[B,c[:,1:]*(d.year.to_numpy()[:,None]-2005)/15]
    q,r,_=linalg.qr(B,mode='economic',pivoting=True)
    q=q[:,:np.sum(abs(r.diagonal())>max(abs(r.diagonal()))*1e-10)]
    x=d.x.to_numpy()
    residual=x-q@(q.T@x); sx=np.linalg.norm(residual)
    X=np.c_[q,residual/sx]
    y=d.animal_total_tonnes.to_numpy()/1e6
    coef=X.T@np.log(d.fitted_production_t.to_numpy()/1e6)
    for _ in range(100):
        eta=X@coef
        mu=np.exp(eta)
        g=X.T@(y-mu)
        if np.max(abs(g))<1e-10:break
        direction=linalg.solve(X.T@(mu[:,None]*X),g,assume_a='pos')
        a=1
        obj=y@eta-mu.sum()
        while a>1e-8:
            trial=eta+a*(X@direction)
            if np.max(trial)<32 and y@trial-np.exp(trial).sum()>=obj-1e-12:break
            a/=2
        coef+=a*direction
    assert abs(g).max()<1e-8
    b=coef[-1]/sx
    influence=((y-mu)*(X@linalg.solve(X.T@(mu[:,None]*X),np.eye(X.shape[1])[:,-1],assume_a='pos')))/sx
    h=pd.DataFrame({'iso':d.iso3,'year':d.year,'s':influence})
    country=h.groupby('iso').s.sum()
    year=h.groupby('year').s.sum()
    n=len(d);k=X.shape[1] if base is None else base
    cr=lambda g: np.sum(g**2)*len(g)/(len(g)-1)*(n-1)/(n-k)
    v=cr(country)+cr(year)-cr(h.s)
    se=np.sqrt(v); df=min(len(country),len(year))-1; crit=t.ppf(.975,df)
    return dict(rows=n,countries=len(country),years=len(year),rank=X.shape[1],CR1_df_rank=k,beta=b,pct=100*np.expm1(.1*b),se=se,p=2*t.sf(abs(b/se),df),ci=100*np.expm1(.1*np.array([b-crit*se,b+crit*se])),year_se=np.sqrt(cr(year)),country_se=np.sqrt(cr(country)),score=float(abs(g).max()))

absent_marker=p.merge(absent[['iso3','year']].assign(no_raw=True),on=['iso3','year'],how='left').no_raw.eq(True)
report['history']={'fixed':fit(p,base=227),
    'rank228':fit(p),'exclude_26_raw_missing':fit(p.loc[~absent_marker]),'no_trends':fit(p,False),
    'omit_China':fit(p[p.iso3.ne('CHN')]),'no_raw_nonzero_count':int(absent.animal_total_tonnes.ne(0).sum()),
    'zero_rows':int(p.animal_total_tonnes.eq(0).sum()),'positive_zeros_count':int(p.loc[absent_marker].x.gt(0).sum()),
    'FAO_reconciliation':recon.state.value_counts().to_dict()}
report['history']['leave_event']={str(y):fit(p.loc[~p.year.between(y-1,y+1)]) for y in [1992,1997,2015]}
x=p.x.to_numpy(); y=p.animal_total_tonnes.to_numpy()
p['loss']=y*np.maximum(np.expm1(-beta0*x),0)
p['alt_fitted_loss']=p.fitted_zero_exposure_production_t*np.maximum(-np.expm1(beta0*x),0)
P=p.groupby('iso3').agg(production=('animal_total_tonnes','sum'),loss=('loss','sum'),rows=('year','size'))
A=p.groupby('year').agg(prod=('animal_total_tonnes','sum'),loss=('loss','sum'))
Ac=pd.read_csv(source_data(1)/'data/A_annual_modelled_losses.csv').set_index('year')
Pc=pd.read_csv(source_data(1)/'data/C_producer_gross_loss.csv').set_index('iso3').reindex(P.index)
D=pd.read_csv(source_data(1)/'data/SI_two_stage_fit_draws.csv')
report['F1']={'loss_t':P.loss.sum(), 'total_production_t':P.production.sum(),'gross_rate_pct':100*P.loss.sum()/P.production.sum(),
    'top3_share_pct':100*P.loss.nlargest(3).sum()/P.loss.sum(),'1997_2015_rates':(100*A.loss/A['prod']).loc[[1997,2015]].to_dict(),
    'annual_largest_difference_t':max(abs(A.loss-Ac.loss_t)),'country_largest_difference_t':max(abs(P.loss-Pc.loss_t)),
    'alternate_fitted_baseline_total_t':p.alt_fitted_loss.sum(),
    'paired_draw_q025_median_q975':np.quantile(100*np.expm1(.1*D.beta),[.025,.5,.975]),
    'positive_beta_draws':int(D.beta.gt(0).sum())}
s2=source_data(2)/'v54'
rank=pd.read_csv(s2/'standardized_size_and_timing.csv').set_index('iso3').reindex(P.index)
equal_scale=P.loc[P.rows.eq(31),'production'].mean()
equal=equal_scale*P.loss/P.production
taxa=pd.read_csv(faod/'matched_animal_taxa_panel.csv').sort_values(['iso3','year'])
taxa_summary=taxa.groupby('iso3').agg(fish=('fish_prod_tonnes','sum'),animal=('animal_total_tonnes','sum'))
clim=pd.read_csv(faod/'coastal_temporal_validation.csv').query('buffer_km==200').set_index('iso3')
M=pd.read_csv(s2/'Figure2_abc_matched_map_values.csv').set_index('iso3')
event=pd.read_csv(faod/'focal_observed_event_climate.csv').query('buffer_km==200')
anchor=event.loc[(event.iso3=='PER')&(event.event=='2017 Jan–Apr')].iloc[0]
cases={}
faospec=pd.read_csv(faod/'FAO2026_marine_animal_species_rows.csv')
for iso,yr in [('CHL',2016),('PER',2017)]:
    vals=taxa.loc[taxa.iso3.eq(iso)&taxa.year.between(yr-1,yr)].set_index('year')
    cols=['animal_total_tonnes','fish_prod_tonnes','mollusc_prod_tonnes']
    fresh=faospec.loc[faospec.iso3.eq(iso)&faospec.year.between(yr-1,yr)].groupby(['year','major']).tonnes.sum().unstack(fill_value=0)
    ch=100*(vals.loc[yr,cols]/vals.loc[yr-1,cols].replace(0,np.nan)-1)
    cases[iso]=dict(percent=ch.to_dict(), raw_FAO=fresh.to_dict(), exposure=vals.loc[yr,'x'])
sh=pd.read_csv(s2/'balanced61_ShAPLEY_accounting.csv')
report['F2']={'equal_scale_t':equal_scale,'complete_countries':int(P.rows.eq(31).sum()),
    'maximum_equal_scale_gap_t':max(abs(equal-rank.equal_size_loss_t)),
    'ranks':pd.DataFrame({'actual':P.loss.rank(method='min',ascending=False),'equal':equal.rank(method='min',ascending=False)}).loc[['CHN','PER']].to_dict(),
    'slope_gap':max(abs(M.test_loading_reestimated-clim.test_loading_reestimated)),
    'fish_share_gap':max(abs(M.fish_production_share-taxa_summary.fish/taxa_summary.animal)),
    'production_gap_t':max(abs(M.animal_total_tonnes-taxa_summary.animal)),
    'peru_2017_JanApr_coastal_and_nino34_C':[anchor.observed_coastal_mean_C,anchor.nino34_mean_C],'cases':cases,
    'Shapley_columns':list(sh.columns)}
def compare_csv(a,b):
    A=pd.read_csv(a);B=pd.read_csv(b)
    assert list(A.columns)==list(B.columns),(a.name,A.columns,B.columns)
    assert A.shape==B.shape,(a.name,A.shape,B.shape)
    key=[]
    max_diff=0.0
    for k in A:
        if pd.api.types.is_numeric_dtype(A[k]) and pd.api.types.is_numeric_dtype(B[k]):
            aa=A[k].to_numpy(dtype=float);bb=B[k].to_numpy(dtype=float)
            if not np.allclose(aa,bb,equal_nan=True,atol=1e-6,rtol=1e-8): key.append(k)
            diff=np.abs(aa-bb);diff=diff[np.isfinite(diff)]
            if diff.size: max_diff=max(max_diff,float(max(diff)))
        elif not A[k].fillna('').astype(str).eq(B[k].fillna('').astype(str)).all(): key.append(k)
    return dict(rows=len(A),different_columns=key,max_abs_numeric_difference=max_diff)
s3=source_data(3)/'source_tables'
main=run/'longterm/data'; near=run/'nearterm/results'
pairs=[(s3/'P3-S1_long_joint_summary.csv', main/'long_joint_summary.csv'),
       (s3/'P3-S2_growth_decomposition_frozen_points.csv',main/'growth_decomposition_frozen_points.csv'),
       (s3/'P3-S6_global_point_scenarios.csv',near/'global_point_scenarios.csv'),
       (s3/'P3-S6_global_joint_empirical_ranges.csv',near/'global_joint_empirical_ranges.csv'),
       (s3/'P3-S6_country_2027_primary.csv',near/'country_2027_primary.csv')]
report['F3_compare']={a.name:compare_csv(a,b) for a,b in pairs}
f4=run/'adaptation/Part4_Adaptation_Analysis_20261117/results'
s4=source_data(4)/'source_data'
report['F4_compare']={b.name:compare_csv(s4/b.name,b) for b in f4.glob('*.csv') if (s4/b.name).is_file()}
panel=pd.read_csv(s4/'panel_d_combined_draws.csv.gz')
report['F4_draw_columns']=list(panel.columns)
report['lag']=pd.read_csv(run/'lags/results/joint_tests.csv').head(12).to_dict('records')
def handle(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(str(type(x)))
(root/'outputs/recomputed_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=handle),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2,default=handle))
