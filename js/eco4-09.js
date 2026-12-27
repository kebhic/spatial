// Atelier du chapitre 9 d'ECO4 : quatre méthodes et la règle des deux clés, sur les mêmes cartes simulées.
(async function(){
const base=document.querySelector('script[src$="eco4-09.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco4-09.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('mc-svg'),[x0,y0,x1,y1]=C.boite,x=D.x,fr=(v,k=2)=>v.toFixed(k).replace('.',',').replace(/^-(?=0,0+$)/,'').replace('-','−');
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const Q=L.map(w=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.setAttribute('class','w k0');e.appendChild(document.createElementNS(NS,'title'));M.appendChild(e);return e});
const W=v=>L.map(w=>{let s=0;for(const j of w.v)s+=v[j];return s/w.v.length}),som=(a,b)=>{let s=0;for(let i=0;i<n;i++)s+=a[i]*b[i];return s};
// bases perpendiculaires : constante, x, Wx, W²x
const B=[];for(const v of[Array(n).fill(1),x,W(x),W(W(x))]){let u=v.slice();for(const b of B){const c=som(u,b);u=u.map((q,i)=>q-c*b[i])}const s=Math.sqrt(som(u,u));B.push(u.map(q=>q/s))}
const reste=(v,k)=>{let u=v.slice();for(let j=0;j<k;j++){const c=som(v,B[j]);for(let i=0;i<n;i++)u[i]-=c*B[j][i]}return u},wx=W(x);
const resout=v=>{let u=v,o=v.slice();for(let k=0;k<45;k++){u=W(u).map(q=>.5*q);o=o.map((q,i)=>q+u[i])}return o};
let z=null;const normale=()=>{if(z!==null){const t=z;z=null;return t}const u=Math.sqrt(-2*Math.log(1-Math.random())),a=2*Math.PI*Math.random();z=u*Math.sin(a);return u*Math.cos(a)};
// vraisemblance profilée : sommet, et test du rapport de vraisemblance contre rho = 0
function vrais(a,b){const p=som(a,a),q=som(a,b),s=som(b,b),l=r=>{let d=0;for(const w of D.o)d+=Math.log(1-r*w);return d-n/2*Math.log(p-2*r*q+r*r*s)};let u=-.99,v=.99;for(let k=0;k<24;k++){const c=u+(v-u)*.382,e=u+(v-u)*.618;l(c)<l(e)?u=c:v=e}const r=(u+v)/2;return[r,2*(l(r)-l(0))>3.84]}
const NOM=['Moindres carrés','Vraisemblance','Instruments','Vraisemblance prudente','Deux clés'];let S,O;
function vide(){S=NOM.map(()=>[]);O=NOM.map(()=>0);Q.forEach((e,i)=>{e.setAttribute('class','w k0');e.firstChild.textContent=L[i].n});ecrit()}
function essai(){const m=$('mc-m').value,e=x.map(normale),d=m==='SLX'||m==='SDEM'?x.map((v,i)=>v+.5*wx[i]):x,y=m==='SAR'?resout(d.map((v,i)=>v+e[i])):m==='SEM'||m==='SDEM'?resout(e).map((v,i)=>v+d[i]):d.map((v,i)=>v+e[i]),w=W(y),a=reste(y,2),b=reste(w,2);
const bb=som(b,b),r=som(a,b)/bb,s=Math.sqrt((som(a,a)-r*r*bb)/(n-3)/bb),pa=[som(a,B[2]),som(a,B[3])],pb=[som(b,B[2]),som(b,B[3])],f=pb[0]**2+pb[1]**2,i=(pa[0]*pb[0]+pa[1]*pb[1])/f,si=Math.sqrt((som(a,a)-2*i*som(a,b)+i*i*bb)/(n-3)/f),v=vrais(a,b),p=vrais(reste(y,3),reste(w,3)),oi=Math.abs(i)>1.96*si;
[[r,Math.abs(r)>1.96*s],v,[i,oi],p,[null,oi&&p[1]&&i*p[0]>0]].forEach(([q,o],k)=>{if(q!==null)S[k].push(q);O[k]+=o});return y}
const med=a=>{const b=a.slice().sort((u,v)=>u-v),m=b.length>>1;return b.length%2?b[m]:(b[m-1]+b[m])/2};
function lance(k){let y;for(let j=0;j<k;j++)y=essai();const t=y.slice().sort((a,b)=>a-b),q=[.2,.4,.6,.8].map(p=>t[Math.floor(p*n)]);Q.forEach((e,i)=>{e.setAttribute('class','w k'+q.filter(b=>y[i]>=b).length);e.firstChild.textContent=`${L[i].n} : ${fr(y[i])}`});ecrit()}
function ecrit(){const m=$('mc-m').value,vrai=m==='SAR'?.5:0,R=S[0].length,c=$('mc-t').tBodies[0];c.replaceChildren();NOM.forEach((t,k)=>{const l=c.insertRow(),h=document.createElement('th');h.scope='row';h.textContent=t;l.appendChild(h);for(const v of R?[k<4?fr(med(S[k])):'—',k<4?fr(med(S[k].map(q=>Math.abs(q-vrai)))):'—',`${Math.round(100*O[k]/R)}\u00a0%`]:['—','—','—'])l.insertCell().textContent=v});
if(!R){$('mc-texte').textContent='Aucun essai pour le moment. Lancez-en un.';return}const e=[0,1,2,3].map(k=>med(S[k].map(q=>Math.abs(q-vrai)))),b=e.indexOf(Math.min(...e)),p=O[1]/R,g=196*Math.sqrt(Math.max(p*(1-p),.0475)/R);
$('mc-texte').textContent=`${R} essai${R>1?'s':''}. Vraie influence : ${fr(vrai,1)}. Plus petite erreur médiane : ${NOM[b].toLowerCase()}. La vraisemblance voit une influence dans ${Math.round(100*p)}\u00a0% des cartes, à ${Math.min(100,Math.round(g))} point${g>=1.5?'s':''} près environ. `+(R<100?'C’est trop peu d’essais pour croire ce classement.':vrai?'Ici, voir une influence est une bonne réponse.':'Ici, voir une influence est une fausse alerte.')}
for(const k of[1,20,500])$('mc-'+k).addEventListener('click',()=>lance(k));$('mc-0').addEventListener('click',vide);$('mc-m').addEventListener('input',vide);vide();
})();
