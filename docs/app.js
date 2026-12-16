'use strict';
const data = window.poolingData;
const $ = id => document.getElementById(id);
const palette = Object.fromEntries(data.models.map((model,i)=>[model,['#365e9e','#a5442a','#00766a'][i]]));
const pct = x => (100*x).toFixed(1)+'%';
const element = (tag, text, className) => {
  const node = document.createElement(tag);
  node.textContent = text;
  if (className) node.className = className;
  return node;
};
function table(id, headings, rows) {
  const t=element('table',''), header=t.createTHead().insertRow();
  for(const h of headings){const th=element('th',h); th.scope='col';header.append(th)}
  const body=t.createTBody();
  for(const row of rows){const tr=body.insertRow();for(const value of row)tr.insertCell().textContent=value}
  const container=element('div','','table-wrap');
  container.append(t);
  $(id).replaceChildren(container);
}
for(const legend of document.querySelectorAll('.legend')){
  for(const model of data.models){const item=element('span','● '+model);item.style.color=palette[model];legend.append(item)}
}
function cohort(){
  const filter=$('search').value.trim().toLowerCase();
  const featured=new Set(data.real.map(row=>row.cancer_type));
  const rows=data.cohort.filter(row=>row.cancer_type.toLowerCase().includes(filter)).sort((a,b)=>b.prevalence-a.prevalence);
  const items=rows.map(row=>{
    const item=element('div','','dot-row'),track=element('span','','track');
    const dot=element('i','',featured.has(row.cancer_type)?'highlight':'');
    dot.style.setProperty('--point',pct(row.prevalence));
    track.append(dot);
    const name=element('span',row.cancer_type);name.title=row.n.toLocaleString()+' patients';
    item.append(name,track,element('span',pct(row.prevalence)));
    return item;
  });
  $('cohort').replaceChildren(...(items.length?items:[element('p','No matching cancer types.')]));
}
function graph(id,{xmin=0,xmax=1,ymin=0,ymax=1,left=48,xlabel='',xticks=5,yticks=4,xf=x=>x.toFixed(1),yf=y=>y.toFixed(1)}={}){
  const c=$(id), w=c.clientWidth,h=c.clientHeight;
  if(w<80||h<80)return null;
  const ratio=devicePixelRatio||1;
  c.width=w*ratio;c.height=h*ratio;
  const ctx=c.getContext('2d');ctx.scale(ratio,ratio);
  const right=w-20,top=11,bottom=h-42;
  const x=v=>left+(v-xmin)/(xmax-xmin)*(right-left);
  const y=v=>bottom-(v-ymin)/(ymax-ymin)*(bottom-top);
  const line=(x1,y1,x2,y2,color,width=1)=>{ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(x1,y1);ctx.lineTo(x2,y2);ctx.stroke()};
  const label=(text,x,y,align='center')=>{ctx.font='12px system-ui';ctx.textAlign=align;ctx.fillStyle='#36515f';ctx.fillText(text,x,y)};
  for(let i=0;i<=xticks;i++){const v=xmin+(xmax-xmin)*i/xticks;label(xf(v),x(v),bottom+18)}
  for(let i=0;i<=yticks&&yticks>0;i++){const v=ymin+(ymax-ymin)*i/yticks;line(left,y(v),right,y(v),'#dce7e7');label(yf(v),left-6,y(v)+4,'right')}
  line(left,bottom,right,bottom,'#a6bdbc');label(xlabel,(left+right)/2,h-5);
  const dot=(a,b,color,r=3)=>{ctx.fillStyle=color;ctx.beginPath();ctx.arc(x(a),y(b),r,0,Math.PI*2);ctx.fill()};
  const curve=(rows,getX,getY,color)=>{ctx.strokeStyle=color;ctx.lineWidth=2.3;ctx.beginPath();rows.forEach((row,i)=>ctx[i?'lineTo':'moveTo'](x(getX(row)),y(getY(row))));ctx.stroke()};
  return {ctx,x,y,line,label,dot,curve,top,bottom};
}
function forest(id, rows, truth=false){
  const names=[...new Set(rows.map(r=>r.cancer_type))], canvas=$(id);
  const short=n=>canvas.clientWidth<510?n.replace('Esophagogastric Cancer','Esophagogastric').replace(' Cancer',''):n;
  const g=graph(id,{left:canvas.clientWidth<510?116:161,ymax:names.length,yticks:0,xf:pct,xlabel:'TP53 mutation rate'});
  if(!g)return;
  names.forEach((name,i)=>g.label(short(name),g.x(0)-8,g.y(names.length-i-.5)+4,'right'));
  for(const row of rows){
    const rank=names.indexOf(row.cancer_type), model=data.models.indexOf(row.model);
    const level=names.length-rank-.5+(.22-model*.22);
    g.line(g.x(row.lower),g.y(level),g.x(row.upper),g.y(level),palette[row.model],3);
    g.dot(row.posterior_mean,level,palette[row.model],4);
    if(truth)g.label('◆',g.x(row.truth),g.y(level)+4);
  }
}
function beta(){
  const mu=Number($('mu').value),k=Number($('k').value);
  const points=Array.from({length:199},(_,i)=>{const x=(i+1)/200;return {x,y:x**(mu*k-1)*(1-x)**((1-mu)*k-1)}});
  const area=points.reduce((sum,p)=>sum+p.y,0)/200;
  for(const p of points)p.y/=area;
  const g=graph('beta',{ymax:Math.ceil(Math.max(...points.map(p=>p.y))),xf:pct,xlabel:'Cancer-specific mutation rate'});
  if(g){g.curve(points,p=>p.x,p=>p.y,'#00766a');g.line(g.x(mu),g.top,g.x(mu),g.bottom,'#365e9e',1.5)}
  $('mu-value').textContent=pct(mu);$('k-value').textContent=k;
  $('beta-note').textContent='Shared standard deviation '+(100*Math.sqrt(mu*(1-mu)/(k+1))).toFixed(1)+' pp. These controls adjust the shared Beta curve for illustration.';
}
function real(){
  const selected=$('cancer').value;
  const values=data.density.filter(r=>r.cancer_type===selected);
  const g=graph('density',{ymax:Math.ceil(Math.max(...values.map(r=>r.y))),xf:pct,xlabel:'TP53 mutation rate'});
  if(g)for(const model of data.models)g.curve(values.filter(r=>r.model===model),r=>r.x,r=>r.y,palette[model]);
  const rows=data.real.filter(r=>r.cancer_type===selected);
  $('real-note').textContent=selected+' · '+rows[0].n.toLocaleString()+' patients. The horizontal width shows uncertainty about the mutation rate.';
  forest('real-forest',data.real);
  table('real-table',['Cancer type','Patients','Observed'],[...new Map(data.real.map(r=>[r.cancer_type,r])).values()].map(r=>[r.cancer_type,r.n,pct(r.observed)]));
}
function subsampling(){
  const id=Number($('combo').value),group=data.groups[id-1], root=$('scale').value==='rmse';
  const err=r=>root?100*Math.sqrt(r.squared_error):r.squared_error;
  const max=Math.max(...data.mse.map(err));
  const g=graph('trend',{xmax:data.groups.at(-1).sd*1.03,ymax:max*1.05,
    xf:v=>(v*100).toFixed(0),yf:v=>v.toFixed(root?1:3),xlabel:'Between-cancer SD (pp)'});
  if(g){
    g.line(g.x(group.sd),g.top,g.x(group.sd),g.bottom,'#6b8991');
    for(const row of data.mse){g.ctx.globalAlpha=row.id===id?1:.45;g.dot(data.groups[row.id-1].sd,err(row),palette[row.model],row.id===id?5:2.8)}
    g.ctx.globalAlpha=1;
  }
  const names=[group.cancer_1,group.cancer_2,group.cancer_3];
  const scored=data.mse.filter(r=>r.id===id).sort((a,b)=>a.squared_error-b.squared_error);
  $('rank').textContent=id+' / 100';
  const guess=$('prediction').value;
  const answer=guess ? (guess===scored[0].model?'Correct. ':'')+
    scored[0].model+' has the smallest average error for this combination.' :
    'Choose a prediction to see which model had the smallest error.';
  $('combo-note').textContent='Between-cancer SD '+(group.sd*100).toFixed(1)+' pp. '+answer;
  table('reference',['Cancer type','Reference rate'],names.map(name=>[name,pct(data.cohort.find(r=>r.cancer_type===name).prevalence)]));
  table('error-table',['Model','MSE','RMSE (pp)'],scored.map(r=>[r.model,r.squared_error.toFixed(5),(100*Math.sqrt(r.squared_error)).toFixed(2)]));
  const first=data.first.filter(r=>r.id===id);
  table('first',['Cancer type','Model','Estimate','Reference'],first.map(r=>[r.cancer_type,r.model,pct(r.posterior_mean),pct(r.p_ref)]));
}
function controlled(){
  const h=$('hetero').value,n=Number($('size').value),metric=$('overall-metric').value;
  const rows=data.example.filter(r=>r.heterogeneity===h&&r.size===n);
  const scores=data.controlled.filter(r=>r.heterogeneity===h&&r.size===n);
  $('scenario-note').textContent=rows.slice(0,3).map(r=>r.cancer_type+' '+pct(r.truth)).join(' · ');
  forest('sim-forest',rows,true);
  const best=[...scores].sort((a,b)=>a.rmse-b.rmse)[0];
  $('controlled-note').textContent=best.model+' had the lowest RMSE in this scenario ('+best.rmse.toFixed(2)+' pp).';
  table('metrics',['Model','Mean absolute bias (pp)','RMSE (pp)','Coverage'],scores.map(r=>[r.model,r.bias.toFixed(2),r.rmse.toFixed(2),r.coverage.toFixed(1)+'%']));
  const max=metric==='coverage'?100:Math.ceil(Math.max(...data.controlled.map(r=>r[metric])));
  for(const level of ['Low','Medium','High']){
    const g=graph('overall-'+level,{xmin:0,xmax:2,ymax:max,xticks:2,
      xf:v=>[20,100,500][v],yf:v=>v.toFixed(0),xlabel:'Patients per cancer type'});
    if(!g)continue;
    if(metric==='coverage')g.line(g.x(0),g.y(95),g.x(2),g.y(95),'#526c77');
    for(const model of data.models){
      const trend=data.controlled.filter(r=>r.heterogeneity===level&&r.model===model).sort((a,b)=>a.size-b.size);
      const index=r=>[20,100,500].indexOf(r.size);
      g.curve(trend,index,r=>r[metric],palette[model]);
      for(const row of trend)g.dot(index(row),row[metric],palette[model]);
    }
  }
}
const options=[...new Set(data.real.map(r=>r.cancer_type))];
for(const name of options)$('cancer').append(element('option',name));
$('cancer').value='Small Bowel Cancer';
const handlers={search:cohort,mu:beta,k:beta,cancer:real,combo:subsampling,scale:subsampling,prediction:subsampling,size:controlled,hetero:controlled,'overall-metric':controlled};
for(const [id,handler] of Object.entries(handlers))$(id).addEventListener('input',handler);
const cp=data.mse.filter(r=>r.model==='Complete pooling');
$('takeaway').textContent='At the lowest and highest heterogeneity in the final resampling study, complete pooling had RMSE of '+
  (100*Math.sqrt(cp.find(r=>r.id===1).squared_error)).toFixed(1)+' and '+
  (100*Math.sqrt(cp.find(r=>r.id===100).squared_error)).toFixed(1)+
  ' pp. Compare the partial-pooling and no-pooling dots before deciding whether borrowing helped in a particular combination.';
function redraw(){beta();real();subsampling();controlled()}
window.addEventListener('resize',redraw);
cohort();redraw();
