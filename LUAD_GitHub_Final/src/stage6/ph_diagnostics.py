from pathlib import Path
import numpy as np,pandas as pd,json,warnings
from scipy.stats import chi2
from lifelines import CoxPHFitter,CoxTimeVaryingFitter
from lifelines.statistics import proportional_hazard_test
P=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6_投稿前证据补强')
d=pd.read_csv(P/'original16320_评分临床.tsv',sep='\t');d=d[d.cohort=='TCGA-LUAD'].reset_index(drop=True)
clinical=['age','male','stage_IB'];models={'M0':clinical,'M1_E2F':clinical+['E2F183_z'],'M2_E2F_CYT':clinical+['E2F183_z','CYT2rank_z'],'B_CCP30rank':clinical+['CCP30rank_z'],'B_CCP31mean':clinical+['CCP31mean_z']}
# Exact Efron score and observed information for [X, X*g(t)].
# g(t) is evaluated at each common risk-set failure time, never at each person's future endpoint.
def derivatives(X,T,E,theta,G):
 p=X.shape[1];ll=0.;u=np.zeros(2*p);I=np.zeros((2*p,2*p))
 for t in np.unique(T[E==1]):
  risk=T>=t;death=(T==t)&(E==1);g=G[float(t)];Z=np.column_stack([X,X*g]);eta=Z@theta;offset=eta[risk].max();w=np.exp(eta-offset);m=int(death.sum());R0=w[risk].sum();D0=w[death].sum();R1=(w[risk,None]*Z[risk]).sum(axis=0);D1=(w[death,None]*Z[death]).sum(axis=0);R2=Z[risk].T@(w[risk,None]*Z[risk]);D2=Z[death].T@(w[death,None]*Z[death]);ll+=eta[death].sum();u+=Z[death].sum(axis=0)
  for l in range(m):
   frac=l/m;s0=R0-frac*D0;s1=R1-frac*D1;s2=R2-frac*D2;mu=s1/s0;ll-=np.log(s0)+offset;u-=mu;I+=s2/s0-np.outer(mu,mu)
 return ll,u,I
rows=[];verification=[]
for name,cols in models.items():
 f=CoxPHFitter();f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');X=d[cols].to_numpy();X=X-X.mean(axis=0);T=d.os_time.to_numpy();E=d.os_event.to_numpy().astype(int);p=len(cols);theta=np.r_[f.params_.to_numpy(),np.zeros(p)]
 times=np.unique(T[E==1]);S=1.;km={}
 for t in np.unique(T):
  km[float(t)]=1-S;S*=1-E[T==t].sum()/(T>=t).sum()
 for transform in ['km','log']:
  G={float(t):km[float(t)] if transform=='km' else np.log(t) for t in times};mean=sum(G[float(t)] for t in T[E==1])/E.sum();G={t:g-mean for t,g in G.items()};ll,u,I=derivatives(X,T,E,theta,G);Ibb=I[:p,:p];Ieff=I[p:,p:]-I[p:,:p]@np.linalg.solve(Ibb,I[:p,p:]);ueff=u[p:]-I[p:,:p]@np.linalg.solve(Ibb,u[:p]);q=float(ueff@np.linalg.solve(Ieff,ueff));rows.append({'model':name,'transform':transform,'term':'GLOBAL','statistic':q,'df':p,'p':chi2.sf(q,p)})
  for j,c in enumerate(cols):
   qj=ueff[j]**2/Ieff[j,j];rows.append({'model':name,'transform':transform,'term':c,'statistic':qj,'df':1,'p':chi2.sf(qj,1)})
  errll=abs(ll-f.log_likelihood_);errI=np.max(np.abs(Ibb-np.linalg.inv(f.variance_matrix_.to_numpy())));assert errll<1e-7 and errI<1e-6,(name,errll,errI)
  if name=='M2_E2F_CYT' and transform=='km':
   h=1e-4;eye=np.eye(2*p);numg=np.array([(derivatives(X,T,E,theta+h*v,G)[0]-derivatives(X,T,E,theta-h*v,G)[0])/(2*h) for v in eye]);numI=np.column_stack([-(derivatives(X,T,E,theta+h*v,G)[1]-derivatives(X,T,E,theta-h*v,G)[1])/(2*h) for v in eye]);assert np.max(np.abs(numg-u))<1e-5;assert np.max(np.abs(numI-I))<1e-5
   verification.append({'test':'finite_difference_M2_km','gradient_max_error':float(np.max(np.abs(numg-u))),'information_max_error':float(np.max(np.abs(numI-I)))})
  verification.append({'model':name,'transform':transform,'loglik_vs_lifelines_error':float(errll),'information_vs_lifelines_error':float(errI),'fitted_beta_max_score':float(np.abs(u[:p]).max())})
pd.DataFrame(rows).to_csv(O/'PH_实际得分检验_整体与逐变量.tsv',sep='\t',index=False)
# Explicitly split each person's risk interval at every observed failure time.
# Predetermined nuisance interactions, not an alternative external prediction model.
out=[];logs=[]
for name in ['M1_E2F','M2_E2F_CYT','B_CCP30rank','B_CCP31mean']:
 cols=models[name];rr=[]
 for i,r in d.iterrows():
  ends=np.unique(np.r_[times[times<r.os_time],r.os_time]);start=0.
  for stop in ends:
   v={c:r[c] for c in cols};v.update({'id':i,'start':start,'stop':stop,'event':int(stop==r.os_time and r.os_event==1),'age_logt':r.age*np.log(stop/365),'stage_logt':r.stage_IB*np.log(stop/365)});rr.append(v);start=stop
 z=pd.DataFrame(rr)
 with warnings.catch_warnings(record=True) as ws:
  warnings.simplefilter('always');f=CoxTimeVaryingFitter();f.fit(z,id_col='id',start_col='start',stop_col='stop',event_col='event',show_progress=False);s=f.summary.reset_index().rename(columns={'covariate':'term'});s.insert(0,'model',name);out.append(s);logs.append({'model':name,'rows':len(z),'events':int(z.event.sum()),'warnings':[str(w.message) for w in ws]})
 print(name,'time varying nuisance done',flush=True)
pd.concat(out).to_csv(O/'年龄分期时间变效应_关联敏感性.tsv',sep='\t',index=False);(O/'PH计算核验与时间变模型日志.json').write_text(json.dumps({'verification':verification,'time_varying_models':logs,'method':'Efron partial-likelihood score test, left-continuous KM primary and log sensitivity; no R runtime; independently verified analytic risk-set derivatives.'},ensure_ascii=False,indent=2));print(pd.DataFrame(rows).query("term=='GLOBAL'").to_string(index=False),flush=True)
