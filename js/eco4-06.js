// Atelier du chapitre 6 d'ECO4 : tourner rho jusqu'à ce que chaque témoin se taise.
(async function(){
const base=document.querySelector('script[src$="eco4-06.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco4-06.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('mg-svg'),H=$('mg-h'),[x0,y0,x1,y1]=C.boite,x=D.x,K=['#0B6170','#8FC3CC','#F7F9F7','#F3B08A','#C9500F'],fr=(v,k=2)=>v.toFixed(k).replace('.',',').replace(/^-(?=0,0+$)/,'').replace('-','−');
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const Q=L.map(w=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.setAttribute('class','w');e.appendChild(document.createElementNS(NS,'title'));M.appendChild(e);return e});
const W=v=>L.map(w=>w.v.reduce((a,j)=>a+v[j],0)/w.v.length),som=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),xx=som(x,x);
// retire la constante et x, qui est centrée et réduite
const reste=v=>{const m=v.reduce((a,b)=>a+b,0)/n,p=som(v,x)/xx;return v.map((q,i)=>q-m-p*x[i])};
const resout=(v,r)=>{let u=v,o=v.slice();for(let k=0;k<60;k++){u=W(u).map(q=>r*q);o=o.map((q,i)=>q+u[i])}return o};
const wx=W(x),h1=reste(wx),h2=(b=>{const c=som(b,h1)/som(h1,h1);return b.map((v,i)=>v-c*h1[i])})(reste(W(wx))),I=[h1,h2].map(h=>{const s=Math.sqrt(som(h,h));return h.map(v=>v/s)});
const normale=()=>Math.sqrt(-2*Math.log(1-Math.random()))*Math.cos(2*Math.PI*Math.random());
let a,b,pa,pb,c,t,dl,vrai,vus=new Set(),zc,zs;
function charge(){const s=$('mg-s').value;vus.clear();if(D.e[s]){[a,b,pa,pb]=D.e[s];c=D.c[0];t=D.t[0];dl=n-3;vrai=null}else{vrai=s==='?'?['SAR','SEM','SLX'][Math.floor(3*Math.random())]:s;const e=x.map(normale),m=x.map(v=>2*v);const y=vrai==='SAR'?resout(m.map((v,i)=>v+e[i]),.5):vrai==='SEM'?resout(e,.5).map((v,i)=>v+m[i]):m.map((v,i)=>v+wx[i]+e[i]);a=reste(y);b=reste(W(y));pa=I.map(h=>som(h,a));pb=I.map(h=>som(h,b));c=D.c[1];t=D.t[1];dl=n-2}
$('mg-go').disabled=!vrai;zs=som(pa,pb)/som(pb,pb);
// racines de e'We - c e'e, avec e = a - rho b
const wa=W(a),wb=W(b),A=som(b,wb)-c*som(b,b),B=-(som(a,wb)+som(b,wa)-2*c*som(a,b)),E=som(a,wa)-c*som(a,a),d=B*B-4*A*E;zc=d<0?null:[(-B-Math.sqrt(d))/2/A,(-B+Math.sqrt(d))/2/A].find(v=>Math.abs(v)<1)??null;$('mg-r').value=0;dire()}
function score(r){const e=a.map((v,i)=>v-r*b[i]),q=som(e,e),s2=q/dl;return[e.map(v=>v/Math.sqrt(s2)),(som(e,W(e))-c*q)/(s2*Math.sqrt(t)),som(pb,pa.map((v,i)=>v-r*pb[i]))/Math.sqrt(som(pb,pb)*s2)]}
function dire(){const r=+$('mg-r').value,[e,u,v]=score(r);$('mg-ro').value=fr(r);Q.forEach((p,i)=>{p.style.fill=K[[-1,-.35,.35,1].filter(z=>e[i]>=z).length];p.firstChild.textContent=`${L[i].n} : ${fr(e[i],1)}`});
const X=z=>40+(z+.9)/2.3*480,Y=z=>118-Math.max(-5,Math.min(5,z))*21,mets=(q,o,s)=>{const m=document.createElementNS(NS,q);for(const k in o)m.setAttribute(k,o[k]);if(s)m.textContent=s;H.appendChild(m)};H.replaceChildren();
mets('rect',{x:40,y:Y(1.96),width:480,height:Y(-1.96)-Y(1.96),fill:'currentColor','fill-opacity':.1});mets('path',{d:`M40 ${Y(0)}H520`,stroke:'currentColor'});
for(const z of[-.5,0,.5,1])mets('text',{x:X(z),y:250,'text-anchor':'middle',class:'si-t'},fr(z,1));for(const z of[-4,0,4])mets('text',{x:32,y:Y(z)+5,'text-anchor':'end',class:'si-t'},fr(z,0));
const R=[...Array(116).keys()].map(i=>-.9+i*.02),S=R.map(score);[[1,'var(--c4)'],[2,'var(--choc)']].forEach(([k,q])=>mets('path',{d:'M'+R.map((z,i)=>X(z).toFixed(1)+' '+Y(S[i][k]).toFixed(1)).join('L'),stroke:q,'stroke-width':3.5,fill:'none'}));mets('path',{d:`M${X(r)} 8V228`,stroke:'currentColor','stroke-width':2.5,'stroke-dasharray':'7 5'});
const etat=z=>z>1.96?'demande un ρ plus grand':z<-1.96?'demande un ρ plus petit':'accepte ce réglage',fini=vus.size===2;
$('mg-texte').textContent=`Réglage ρ = ${fr(r)}. Entre voisines, les résidus ${u>1.96?'se ressemblent encore':u<-1.96?'s’opposent : on a trop retiré':'n’ont plus de ressemblance nette'}. La carte ${etat(u)}. Le signal ${etat(v)}. `+(fini?`${zc===null?'La carte ne se tait à aucun réglage':'La carte se tait à '+fr(zc)}, le signal se tait à ${fr(zs)}. `+(vrai?`Le vrai monde est un ${vrai}.`:''):(vrai&&$('mg-s').value==='?'?'Appuyez sur les deux boutons de silence : le nom du monde apparaîtra.':'Appuyez sur les deux boutons de silence pour comparer les témoins.'))}
$('mg-c').addEventListener('click',()=>{vus.add('c');if(zc!==null)$('mg-r').value=zc;dire()});$('mg-i').addEventListener('click',()=>{vus.add('s');$('mg-r').value=zs;dire()});$('mg-r').addEventListener('input',dire);$('mg-s').addEventListener('input',charge);$('mg-go').addEventListener('click',charge);charge();
})();
