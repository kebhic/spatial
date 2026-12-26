// Atelier du chapitre 1 d'ECO4 : l'écho des wilayas, et l'erreur des moindres carrés.
(async function(){
const base=document.querySelector('script[src$="eco4-01.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco4-01.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('ec-svg'),S=$('ec-w'),[x0,y0,x1,y1]=C.boite,B=[.05,.12,.15,.25],x=D.x,fr=(v,k=2)=>v.toFixed(k).replace('.',',').replace('-','−');
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;dire()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Béjaïa');
const W=v=>D.v.map(q=>q.reduce((a,j)=>a+v[j],0)/q.length),xx=x.reduce((a,b)=>a+b*b,0),somme=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
// retire la constante et x, qui est centrée et réduite
const reste=v=>{const m=v.reduce((a,b)=>a+b,0)/n,p=somme(v,x)/xx;return v.map((q,i)=>q-m-p*x[i])};
function vagues(v,r){let u=v,o=v.slice();for(let k=0;k<400;k++){u=W(u).map(q=>r*q);o=o.map((q,i)=>q+u[i]);if(Math.max(...u.map(Math.abs))<1e-7)break}return o}
let r,b,e,lim,tir=null;
function calcul(){r=+$('ec-r').value;b=+$('ec-b').value;$('ec-ro').value=fr(r);tir=null;e=[];let E=0,U=0;for(let j=0;j<n;j++){const d=Array(n).fill(0);d[j]=1;const c=W(vagues(d,r));e[j]=c[j];const m=reste(c);E+=m[j];U+=somme(m,m)}const m=reste(W(vagues(x.map(v=>b*v),r)));lim=r+E/(somme(m,m)+U);dire()}
let z=null;const normale=()=>{if(z!==null){const t=z;z=null;return t}const u=Math.sqrt(-2*Math.log(1-Math.random())),a=2*Math.PI*Math.random();z=u*Math.sin(a);return u*Math.cos(a)};
function tirer(){tir=[];for(let k=0;k<300;k++){const y=vagues(x.map(v=>b*v+normale()),r),w=reste(W(y));tir.push(somme(w,y)/somme(w,w))}tir.sort((a,b)=>a-b);dire()}
function dire(){const s=+S.value;Q.forEach((p,i)=>{p.setAttribute('class','w k'+B.filter(q=>Math.abs(e[i])>=q).length+(i===s?' pm-sel':''));p.firstChild.textContent=`${L[i].n} : écho ${fr(e[i])}`});M.appendChild(Q[s]);
const H=$('ec-h'),X=v=>20+(v+1.6)*160;H.replaceChildren();const mets=(t,a,c)=>{const q=document.createElementNS(NS,t);for(const k in a)q.setAttribute(k,a[k]);if(c)q.textContent=c;H.appendChild(q)};
let m=0;if(tir){m=tir.reduce((a,b)=>a+b,0)/300;const h=Array(31).fill(0);tir.forEach(v=>{const i=Math.floor((v+1.6)*10);if(i>=0&&i<31)h[i]++});const t=Math.max(...h);h.forEach((v,i)=>v&&mets('rect',{x:X(-1.6+i/10)+1,y:140-110*v/t,width:14,height:110*v/t,fill:'var(--c1)',stroke:'#5F7770'}))}
mets('path',{d:'M20 140H508',stroke:'currentColor'});for(const v of[-1.5,-1,-.5,0,.5,1,1.5])mets('text',{x:X(v),y:160,'text-anchor':'middle','font-size':15,fill:'currentColor'},fr(v,1));mets('path',{d:`M${X(r)} 16V140`,stroke:'var(--c4)','stroke-width':4});if(tir)mets('path',{d:`M${X(m)} 16V140`,stroke:'var(--choc)','stroke-width':4});
const N=D.v[s],moy=N.reduce((a,j)=>a+D.v[j].length,0)/N.length;$('ec-texte').textContent=`Un choc de 1 à ${L[s].n} fait bouger la moyenne de ses voisines de ${fr(e[s])}. Elle a ${N.length} voisines, qui en ont elles-mêmes ${fr(moy,1)} en moyenne. Pour tout le pays, la formule annonce des moindres carrés à ${fr(lim)}, au lieu de ${fr(r)}. `+(tir?`Sur 300 cartes tirées, leur moyenne est ${fr(m)}, et 95 % des estimations vont de ${fr(tir[7])} à ${fr(tir[292])}. La formule vaut pour une grande carte : avec 48 wilayas, l’écart est normal.`:'Tirez 300 cartes pour vérifier.')}
$('ec-r').addEventListener('input',calcul);$('ec-b').addEventListener('input',calcul);S.addEventListener('input',dire);$('ec-go').addEventListener('click',tirer);calcul();
})();
