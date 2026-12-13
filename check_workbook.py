"""Read-only checks on Additional file 2. No survey records, modelling or resampling."""
import sys,math,statistics
from openpyxl import load_workbook
from collections import defaultdict
if len(sys.argv)!=2 or not __debug__:raise SystemExit("Use python check_workbook.py 'Additional file 2.xlsx' with assertions enabled")
w=load_workbook(sys.argv[1],read_only=True,data_only=True)
def table(k):
 v=iter(w[k].values); hdr=next(v)
 return [dict(zip(hdr,row)) for row in v]
def same(x,y): assert math.isclose(float(x),float(y),abs_tol=1e-10,rel_tol=1e-11),(x,y)
def quantile(v,p):
 z=sorted(v)
 i=(len(z)-1)*p
 j=math.floor(i)
 return z[j]+(i-j)*(z[j+1]-z[j])
obs=table("Reference")
assert len(obs)==148
mass={(x["state"],x["outcome"]):float(x["domain_share"]) for x in obs}
graph=table("Adjacency")
assert len(graph)==37 and sum(sum(int(v) for k,v in r.items() if k!="state") for r in graph)==174
assert len(table("Direct"))==555
pairs=table("Full_pairs")
assert len(pairs)==200 and sum(r["spatial_minus_nonspatial"]!="NA" for r in pairs)==186
assert all(r["lower"]=="NA" and r["upper"]=="NA" and r["successful"]=="186" for r in table("Full_refit_decision"))
groups=defaultdict(list)
for r in table("Residuals"):
 groups[r["outcome"],r["model"]].append((float(r["observed"]),float(r["predicted"]),mass[r["state"],r["outcome"]]))
assert len(groups)==24
for g in groups.values():assert len(g)==37
def metric(g,wt):
 y,x,u=zip(*g)
 weights=[1/len(g)]*len(g) if wt=="equal" else [s/sum(u) for s in u]
 avg=lambda z:sum(a*b for a,b in zip(weights,z))
 ex,ey=avg(x),avg(y)
 slope=avg((a-ex)*(b-ey) for a,b in zip(x,y))/avg((a-ex)**2 for a in x)
 e=[a-b for a,b in zip(x,y)]
 mse=avg(d*d for d in e)
 return dict(MSE=mse,RMSE=math.sqrt(mse),MAE=avg(map(abs,e)),mean_error=avg(e),
             intercept=ey-slope*ex,slope=slope)
scores={}
for r in table("Performance"):
 k,m,u,z=r["outcome"],r["model"],r["weighting"],r["metric"]
 scores[k,m,u,z]=metric(groups[k,m],u)[z]
 same(scores[k,m,u,z],r["estimate"])
assert len(scores)==288
contrasts=table("Contrasts")
assert len(contrasts)==360
for r in contrasts:
 k,a,b,u,z=r["outcome"],r["first"],r["second"],r["weighting"],r["metric"]
 same(scores[k,a,u,z]-scores[k,b,u,z],r['estimate'])
draws=table("Conditional_draws")
assert len(draws)==2000 and [int(r["replicate"]) for r in draws]==list(range(1,2001))
checks=table("Conditional_check")
assert len(checks)==9
for r in checks:
 name=r["target"]
 v=[float(x[name]) for x in draws]
 same(quantile(v,.025),r["lower_95"]);same(quantile(v,.975),r["upper_95"])
 same(statistics.stdev(v),r["bootstrap_se"])
 if "minus" in name:
  z=name.split("_")[-1]
  ref=next(x for x in table("Key_pairs") if x["metric"]==z and x['second']=='nonspatial')
  for key in ["estimate","lower_95","upper_95","bootstrap_se"]:same(r[key],ref[key])
 else:
  m,z=name.split("_")
  ref=next(x for x in table("Performance") if x['outcome']=='zero' and x['weighting']=='equal' and x['model']==m and x['metric']==z)
  for key in ["estimate","lower_95","upper_95","bootstrap_se"]:same(r[key],ref[key])
moran=sorted(table("Moran"),key=lambda r:float(r['p_two_sided']))
assert len(moran)==24
adj=1.
for j in range(len(moran)-1,-1,-1):
 adj=min(adj,24*float(moran[j]['p_two_sided'])/(j+1))
 same(adj,moran[j]['p_BH_all'])
pred=table('Predictive')
for r in table('Coverage'):
 g=[a for a in pred if a['outcome']==r['outcome'] and a['model']==r['model']]
 assert len(g)==37
 same(sum(x['survey_inside_latent_band']=='TRUE' for x in g),r['inside_latent'])
 same(sum(float(x['low_logit'])<=float(x['survey_logit'])<=float(x['high_logit']) for x in g),r['inside_predictive'])
 same(statistics.mean(float(x['log_score']) for x in g),r['mean_log_score'])
print("Verified 288 estimates, 360 differences, nine conditional summaries, 24 adjusted p-values, eight coverage rows and the 186/200 refit decision.")


# Check aggregate covariance keys and the diagonal against the archived SEs.
direct={(x['state'],x['year'],x['outcome']):x for x in table('Direct') if x['year']!='2024'}
assert len(direct)==407
blocks=defaultdict(set)
rows=table('Historical_covariance')
assert len(rows)==962
for x in rows:
 s,y,i,j=[x[k] for k in ('state','year','row_indicator','column_indicator')]
 assert (s,y,i) in direct and (s,y,j) in direct
 assert (i,j) not in blocks[s,y]
 blocks[s,y].add((i,j))
 assert int(x['eigenvalues_floored'])==0
 same(x['raw_covariance'],x['fitted_covariance'])
 if i==j:
  same(float(x['raw_covariance'])**.5,direct[s,y,i]['logit_se'])
assert len(blocks)==111
for (s,y),keyset in blocks.items():
 names=['zero','stunting','nonfacility']+([] if y=='2008' else ['unmet'])
 assert keyset=={(k,v) for l,k in enumerate(names) for v in names[l:]}
print('Verified all 111 historical covariance blocks and 407 diagonal entries.')
