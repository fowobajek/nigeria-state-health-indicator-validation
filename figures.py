"""Generate single-page vector illustrations from Additional file 2 and local display geometry."""
from pathlib import Path
import math, json, sys, os
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from openpyxl import load_workbook
if len(sys.argv)!=4: raise SystemExit("python figures.py 'Additional file 2.xlsx' geo.json out_dir")
book=load_workbook(sys.argv[1],read_only=True,data_only=True)
geo=json.loads(Path(sys.argv[2]).read_text())
out=Path(sys.argv[3])
out.mkdir(parents=True,exist_ok=True)
def tab(k):
 rows=iter(book[k].values); hdr=next(rows)
 return [dict(zip(hdr,row)) for row in rows]
for name,tt in [('R','Vera.ttf'),('B','VeraBd.ttf')]:
 pdfmetrics.registerFont(TTFont(name,str(Path(reportlab.__file__).parent/'fonts'/tt)))
W=170*72/25.4
ink='#172F47'; dark='#124966'; muted='#445C70'; border='#A5B6C5'; grid='#DAE4EA'
light='#EFF5F8'; blue='#165DA7'; teal='#00675D'; teal2='#008474'; warm='#BC4A12'
white='#FFFFFF'; violet='#7A437F'
def new(name,h):
 global c,H
 H=h
 c=Canvas(str(out/(name+'.pdf')),pagesize=(W,H),pageCompression=1,initialFontName='R',invariant=1)
 c.setTitle(name.replace('_',' '));c.setAuthor('Olorunju and colleagues')
 c.setLineCap(1); c.setLineJoin(1)
def fin():
 c.showPage();c.save()
def fill(co):c.setFillColor(HexColor(co))
def stroke(co,w=.55):c.setStrokeColor(HexColor(co));c.setLineWidth(w)
def box(x,y,w,h,co):
 fill(co);c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def txt(x,y,t,z=9,b=False,co=ink,a='l'):
 s=str(t);f='B' if b else 'R'
 wid=pdfmetrics.stringWidth(s,f,z)
 start=x-{'c':.5,'r':1,'l':0}[a]*wid
 assert start>=-.2 and start+wid<W+.3 and y<H and y-z>-.2,(x,y,t,start,wid)
 fill(co);c.setFont(f,z);c.drawString(start,H-y,s)
def line(x,y,r,v,co=grid,w=.55):
 stroke(co,w);c.line(x,H-y,r,H-v)
def dot(x,y,co,r=2.8,shape='circle'):
 fill(co);stroke(white,.65)
 if shape=='circle':c.circle(x,H-y,r,stroke=1,fill=1)
 elif shape=='box':c.rect(x-r,H-y-r,2*r,2*r,stroke=1,fill=1)
 else:
  p=c.beginPath();p.moveTo(x,H-y+r*1.25)
  for xx,yy in [(x+r*1.25,H-y),(x,H-y-r*1.25),(x-r*1.25,H-y)]: p.lineTo(xx,yy)
  p.close();c.drawPath(p,fill=1,stroke=1)
def guide(x,y,r,v):
 line(x,y,r,v,muted,1)
 line(r-3,v-3,r,v,muted,1);line(r+3,v-3,r,v,muted,1)
def fmt(x):return '{:+.1f}'.format(x).replace('-','−') if abs(x)>=.05 else '0.0'
codes=['spatial','nonspatial','carry2018','trend','ridge','graph']
names=['Spatial','Nonspatial','2018 carried forward','Regularised trend','Contextual ridge','Graph Laplacian']
outs=['zero','stunting','nonfacility','unmet']
labels=['Zero dose','Stunting','Nonfacility delivery','Unmet need']
colors=[blue,violet,teal,warm,muted,dark]
survey={r['state']:r for r in tab('Reference') if r['outcome']=='zero'}
errors={(r['outcome'],r['model'],r['state']):r for r in tab('Residuals')}
areas=list(sorted(survey))
assert len(areas)==37 and set(areas)==set(geo)
perf={(r['outcome'],r['model'],r['weighting'],r['metric']):r for r in tab('Performance')}
def diagram():
 new('Figure_1',292)
 for x,w,name,co in [(1,267,'Earlier surveys',dark),(278,W-279,'2024 survey',teal)]:
  box(x,2,w,22,co);txt(x+9,17,name,10,True,white)
 box(1,24,267,74,light);box(278,24,W-279,74,'#E7F5F1')
 for i,y in enumerate([2008,2013,2018]):
  x=41+90*i
  txt(x,42,y,10,True,dark,'c')
  txt(x,57,['3 indicators','4 indicators','4 indicators'][i],8,False,ink,'c')
  if i<2:line(x+43,31,x+43,62,border)
 txt(134,78,'407 area–indicator observations',9,True,dark,'c')
 txt(134,91,'Context measured in the same round',8.5,False,muted,'c')
 txt(288,42,'37 areas × 4 indicators',9.5,True,teal)
 txt(288,59,'Five context measures enter the models',8.2)
 txt(288,77,'148 outcome estimates withheld',8.8,True,teal)
 txt(288,91,'Sampling errors held back with outcomes',8.2,False,muted)
 guide(134,99,134,115);guide(380,99,380,115)
 for x,w,cap,rows in [(1,267,'Estimate 2024 prevalence',['Spatial and nonspatial Bayesian models','2018 estimates carried forward','Three post hoc penalised regressions']),
                     (278,W-279,'Survey frame and reference',['1,380 PSUs in 74 resampling strata','1,286 PSUs contributed children','with known first-dose status.'])]:
  box(x,119,w,74,light);txt(x+10,134,cap,9.3,True,dark)
  for i,t in enumerate(rows):txt(x+10,152+15*i,t,8.7)
 guide(134,194,134,209);guide(380,194,380,209)
 box(1,212,W-2,49,ink);txt(11,227,'Compare predictions and direct survey estimates in the same 37 areas',9.1,True,white)
 txt(11,242,'Primary comparison     Zero-dose mean squared error, spatial minus nonspatial',8.8,False,white)
 txt(11,254,'Secondary indicators     Stunting, delivery outside a facility and unmet need for family planning',8.25,False,white)
 txt(2,276,'Full survey refits',8.8,True,dark);txt(2,288,'186 of 200 passed. Limits withheld.',8.6)
 txt(242,276,'Fixed predictions',8.8,True,teal);txt(242,288,'2,000 paired draws from the 2024 survey only.',8.6)
 fin()
def heat(val):
 if val is None:return '#D0D0D0'
 palette=['#F2F9E8','#C7E9CA','#80CDC2','#389DAE','#236592','#202C61']
 v=min(4.999999,max(0,val*5))
 i=int(v);f=v-i
 def channel(k):return round(int(palette[i][k:k+2],16)*(1-f)+int(palette[i+1][k:k+2],16)*f)
 return '#'+''.join('%02x'%channel(k) for k in (1,3,5))
def choropleth(name,vals):
 new(name,425)
 pts=[pt for r in geo.values() for g in r['rings'] for pt in g]
 X,Y=zip(*pts); xmin,xmax=min(X),max(X);ymax=max(Y)
 # Positions are in units of one four-hundredth of the full map width.
 def xy(q):return 400*(q[0]-xmin)/(xmax-xmin),400*(ymax-q[1])/(xmax-xmin)
 def xy2(q):return (q[0]+45,q[1]+4)
 for s in areas:
  p=c.beginPath()
  for g in geo[s]['rings']:
   if len(g)<3:continue
   x,y=xy2(xy(g[0]));p.moveTo(x,H-y)
   for q in g[1:]:
    x,y=xy2(xy(q));p.lineTo(x,H-y)
   p.close()
  fill(heat(vals[s]));stroke('#657D86',.42);c.drawPath(p,fill=1,stroke=1,fillMode=0)
 # Manually separated labels for the smallest and southern polygons.
 inside={'Sokoto':(85,33),'Zamfara':(109,68),'Katsina':(162,54),'Kebbi':(42,86),
         'Niger':(92,138),'Kaduna':(171,121),'Kano':(196,77),'Jigawa':(235,56),
         'Bauchi':(224,111),'Yobe':(291,62),'Borno':(353,65),'Adamawa':(320,161),
         'Kwara':(61,171),'Plateau':(237,156),'Kogi':(144,213),'Taraba':(267,205),
         'Benue':(208,225),'Nasarawa':(183,182),'Edo':(105,249),'Gombe':(282,119)}
 # The direction is the text alignment. The last point is the leader endpoint.
 outside={
 'Oyo':('r',-1,183,[(5,181)]),
 'Ogun':('r',-9,229,[(-4,227)]),
 'Lagos':('r',6,262,[(17,260),(11,260)]),
 'Osun':('r',-7,206,[(8,204),(-2,204)]),
 'Ekiti':('c',100,188,[(98,198)]),
 'Ondo':('r',29,287,[(54,280),(35,285)]),
 'Delta':('r',46,313,[(70,304),(52,311)]),
 'Bayelsa':('c',69,338,[(86,327),(69,331)]),
 'Rivers':('c',120,350,[(123,334),(120,343)]),
 'Imo':('c',164,354,[(157,327),(164,347)]),
 'Akwa Ibom':('c',205,350,[(189,325),(205,341)]),
 'Abia':('l',235,331,[(192,305),(229,329)]),
 'Cross River':('l',257,308,[(220,294),(251,306)]),
 'Ebonyi':('l',273,287,[(220,278),(267,285)]),
 'Enugu':('l',307,244,[(210,243),(301,242)]),
 'Anambra':('l',286,265,[(166,255),(216,258),(280,263)]),
 'FCT':('c',140,147,[(143,157)])}
 assert set(inside)|set(outside)==set(areas)
 def label(s):
  flag=float(survey[s]['survey_high'])-float(survey[s]['survey_low'])>.20
  return ('NA' if vals[s] is None else f'{100*vals[s]:.1f}')+('*' if flag else '')
 for state,(align,tx,ty,route) in outside.items():
  pts=[xy2(xy(geo[state]['anchor']))]+[xy2(q) for q in route]
  for co,lw in [(white,1.7),(ink,.6)]:
   for q,r in zip(pts,pts[1:]):line(*q,*r,co,lw)
  dot(*pts[0],ink,1.8)
 for s,(x,y) in inside.items():
  x,y=xy2((x,y));co=white if vals[s]!=None and vals[s]>.708 else ('#000000' if vals[s]!=None and vals[s]>.625 else '#102434')
  txt(x,y-1,s,7.3,True,co,'c');txt(x,y+7.5,label(s),7.6,False,co,'c')
 for s,(a,x,y,r) in outside.items():
  x,y=xy2((x,y))
  if s in ('Ekiti','FCT'):box(x-13,y-8.5,26,17.5,white)
  txt(x,y-1,s,7.4,True,ink,a);txt(x,y+8,label(s),7.7,False,ink,a)
 # All three maps use the same zero-to-100 scale.
 txt(4,381,'Prevalence (%)',8.5,True)
 for j in range(260): box(99+j,373,1.1,9,heat(j/259))
 for j in range(6):txt(99+j*52,393,20*j,7.8,False,ink,'c')
 box(393,373,13,9,heat(None));txt(413,381,'Missing',8)
 txt(4,404,'* The 2024 direct survey interval (95%) is wider than 20 percentage points',7.9,False,muted)
 source={'Figure_2':'Direct estimate, 2024','Figure_S4':'Spatial estimate, 2024','Figure_S5':'Nonspatial estimate, 2024','Figure_S6':'2018 estimate carried forward to 2024'}[name]
 txt(4,418,source,8.2,True,ink);txt(W-4,418,'Children aged 12–23 months    /    Nigeria DHS',8.1,False,muted,'r')
 fin()
def comparison():
 new('Figure_3',514)
 def val(a,k):return float(errors['zero',k,a]['error_pp'])
 states=sorted(areas,key=lambda a:val(a,'spatial'))
 x=lambda v:104+(v+40)*3.9
 dot(9,8,blue,3.3);txt(17,11,'Spatial',9,True,blue);dot(82,8,teal,3,'box');txt(90,11,'2018 carried forward',9,True,teal)
 txt(W-2,11,'Error = prediction minus direct estimate (pp)',8.5,False,muted,'r')
 txt(2,33,'Area',8.7,True);txt(81,33,'Direct %',8.1,True,ink,'r')
 txt(426,33,'Spatial',8.4,True,blue,'r');txt(480,33,'2018',8.4,True,teal,'r')
 for j in range(-40,31,10):
  line(x(j),39,x(j),490,muted if not j else grid,1 if not j else .5)
  txt(x(j),33,str(j).replace('-','−'),8.3,False,muted,'c')
 for i,s in enumerate(states):
  y=46+i*12.15
  a,b=val(s,'spatial'),val(s,'carry2018')
  if not i%2:line(1,y+6,480,y+6,grid,.3)
  txt(2,y+2.7,s,8.1,s in ['Kogi','Borno','Gombe'])
  txt(81,y+2.7,f"{100*float(survey[s]['prevalence']):.1f}",8.2,False,muted,'r')
  line(x(a),y-1.6,x(b),y+1.6,border,.8)
  dot(x(b),y+1.6,teal,2.4,'box');dot(x(a),y-1.6,blue,3)
  txt(426,y+2.7,fmt(a),8.4,False,blue,'r')
  txt(480,y+2.7,fmt(b),8.4,False,teal,'r')
 txt(x(-24),509,'Underprediction',8.4,True,muted,'c')
 txt(x(16),509,'Overprediction',8.4,True,muted,'c')
 fin()

def performance():
 new('Figure_4',515)
 highest=max(float(r['upper_95'])*100 for (o,m,w,k),r in perf.items() if w=='equal' and k=='RMSE')
 upper=math.ceil(highest/5)*5
 x=lambda a:119+236*a/upper
 txt(2,12,'Method',9,True);txt(230,12,'Root mean squared error (pp)',9,True,ink,'c')
 txt(479,12,'Estimate (95% interval)',8.5,True,ink,'r')
 for t in range(0,upper+1,5):txt(x(t),26,t,8,False,muted,'c')
 for j,(k,lab) in enumerate(zip(outs,labels)):
  y=31+119*j;box(1,y,W-2,16,light);txt(5,y+11,chr(65+j)+'    '+lab,9.3,True,dark)
  for t in range(0,upper+1,5):line(x(t),y+18,x(t),y+113,grid)
  for i,(m,n) in enumerate(zip(codes,names)):
   p=perf[k,m,'equal','RMSE']
   a,b,d=[float(p[t])*100 for t in ('lower_95','estimate','upper_95')]
   yy=y+26+15.9*i;co=colors[i]
   txt(5,yy+3,n,8.35,False,ink)
   line(x(a),yy,x(d),yy,co,1.3);line(x(a),yy-2,x(a),yy+2,co,.8);line(x(d),yy-2,x(d),yy+2,co,.8)
   dot(x(b),yy,co,3.3,'box' if i==2 else 'circle')
   txt(478,yy+3,f'{b:.2f}  ({a:.2f} to {d:.2f})',8.4,False,ink,'r')
 fin()
def calibration():
 new('Figure_S1',476)
 for color,t,x,shape in [(blue,'Spatial',38,'circle'),(warm,'Nonspatial',131,'diamond'),(teal,'2018 carried forward',241,'box')]:
  dot(x,9,color,3,shape);txt(x+7,12,t,8.6,True,color)
 line(367,9,384,9,ink,1);txt(389,12,'Identity',8.5)
 for j,(k,lab) in enumerate(zip(outs,labels)):
  left=46+(j%2)*223;top=40+(j//2)*216
  X=lambda v:left+174*v
  Y=lambda v:top+174*(1-v)
  txt(left,top-6,chr(65+j)+'    '+lab,9.5,True)
  for i in [0,.25,.5,.75,1]:
   line(X(i),Y(0),X(i),Y(1));line(X(0),Y(i),X(1),Y(i))
   txt(X(i),Y(0)+11,round(100*i),7.8,False,muted,'c')
   txt(X(0)-7,Y(i)+2,round(100*i),7.8,False,muted,'r')
  line(X(0),Y(0),X(1),Y(1),ink,.9)
  for nm,co,shape,r in [('carry2018',teal,'box',2.2),('spatial',blue,'circle',3.3),('nonspatial',warm,'diamond',1.85)]:
   for s in areas:
    a=errors[k,nm,s]
    dot(X(float(a['predicted'])),Y(float(a['observed'])),co,r,shape)
 c.saveState();c.translate(11,H-234);c.rotate(90);fill(ink);c.setFont("B",9);c.drawCentredString(0,0,'Direct survey estimate (%)');c.restoreState()
 txt(W/2,468,'Predicted prevalence (%)',9,True,ink,'c')
 fin()
def predictive():
 new('Figure_S2',505)
 pred={r['state']:r for r in tab('Predictive') if r['outcome']=='zero' and r['model']=='spatial'}
 post={r['state']:r for r in tab('Posterior') if r['outcome']=='zero' and r['model']=='spatial'}
 areas2=sorted(areas,key=lambda s:float(pred[s]['survey_logit']))
 X=lambda v:88+365*v
 line(6,9,27,9,'#94AABF',2.8);txt(32,12,'Survey prediction',8.3,True)
 line(136,9,157,9,dark,2.4);txt(162,12,'Latent band',8.3,True)
 dot(260,9,teal);txt(266,12,'Inside prediction interval',7.9)
 dot(393,9,warm,2.8,'diamond');txt(400,12,'Outside',7.9)
 for j in range(6):
  v=j/5;line(X(v),39,X(v),478);txt(X(v),32,20*j,8.6,False,muted,'c')
 for i,s in enumerate(areas2):
  r=pred[s];rr=post[s];y=45+11.85*i
  txt(1,y+3,s,8.4)
  g=lambda key:1/(1+math.exp(-float(r[key])))
  line(X(g('low_logit')),y-1.6,X(g('high_logit')),y-1.6,'#94AABF',2.6)
  line(X(float(rr['lower'])),y+1.6,X(float(rr['upper'])),y+1.6,dark,2)
  yes=r['inside_predictive']=='TRUE'
  dot(X(g('survey_logit')),y-1.5,teal if yes else warm,3.3,'circle' if yes else 'diamond')
 txt(W/2,498,'Zero-dose prevalence on the inverse-logit scale (%)',9,True,ink,'c')
 fin()
def influence():
 new('Figure_S3',244)
 z=[r for r in tab('Influence') if r['outcome']=='zero' and r['first']=='spatial' and r['second']=='nonspatial' and r['metric']=='MSE']
 ch=[r for r in tab('By_chain') if r['outcome']=='zero' and r['metric']=='MSE']
 vals=list(sorted((float(r['without_area'])*1e5,r['omitted']) for r in z))
 positions=[('All areas and chains',float(z[0]['original'])*1e5),('Area omissions',None)]+[('Omit '+name,v) for v,name in [vals[0],vals[-1]]]+[('Omit chain '+r['omitted_chain'],float(r['difference'])*1e5) for r in ch]
 lo=math.floor(min(v for k,v in positions if v!=None));hi=math.ceil(max(v for k,v in positions if v!=None))
 X=lambda a:122+303*(a-lo)/(hi-lo)
 for a in range(lo,hi+1):
  line(X(a),25,X(a),211,ink if not a else grid,1.05 if not a else .55)
  txt(X(a),18,str(a).replace('-','−'),8.2,False,muted,'c')
 for i,(label,v) in enumerate(positions):
  y=37+i*23
  txt(3,y+3,label,8.5,i==0)
  if v is not None:
   dot(X(v),y,blue if v<0 else warm,3.7)
   txt(479,y+3,('%+.3f'%v).replace('-','−'),8.5,True,blue if v<0 else warm,'r')
  else:
   for j,(q,k) in enumerate(vals):dot(X(q),y+(j%3-1)*3,teal,2.4)
   txt(479,y+3,'37 areas',8,False,ink,'r')
 txt(W/2,224,'Spatial minus nonspatial mean squared error (units of 0.00001)',9,True,ink,'c')
 txt(122,240,'Favours spatial',8.2,True,blue);txt(425,240,'Favours nonspatial',8.2,True,warm,'r')
 fin()
diagram()
choropleth('Figure_2',{s:float(survey[s]['prevalence']) for s in areas})
comparison()
performance()
calibration()
predictive()
influence()
for f,m in [('Figure_S4','spatial'),('Figure_S5','nonspatial'),('Figure_S6','carry2018')]:
 choropleth(f,{s:float(errors['zero',m,s]['predicted']) for s in areas})

