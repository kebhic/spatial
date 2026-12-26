// Atelier du chapitre 2 d'ECO3 : à qui une wilaya envoie-t-elle un effet ?
(async function(){
const base=document.querySelector('script[src$="eco3-02.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-02.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('sl-svg'),S=$('sl-w'),K=$('sl-v'),[x0,y0,x1,y1]=C.boite,B=[.05,.3,1,3];
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Sidi Bel Abbès');
for(const k of Object.keys(D.m)){const [a,g]=k.split('^-');K.add(new Option(g?`${a==='route'?'Route':'Vol d’oiseau'}, puissance ${g}`:/^\d/.test(k)?`Les ${k}`:'Frontière commune',k))}
const dist=(H,i,j)=>i===j?Infinity:i>j?H[i][j]:H[j][i];
function poids(k){const [a,g]=k.split('^-'),H=/route/.test(k)?D.route:D.vol;return L.map((_,i)=>{let l=Array(n).fill(0);if(k==='frontière')D.f[i].forEach(j=>l[j]=1);else if(g)l=l.map((_,j)=>dist(H,i,j)**-g);else l.map((_,j)=>j).sort((p,q)=>dist(H,i,p)-dist(H,i,q)).slice(0,parseInt(k)).forEach(j=>l[j]=1);const s=l.reduce((p,q)=>p+q,0);return l.map(q=>q/s)})}
function trace(){const k=K.value,[b,t,se,aic]=D.m[k],W=poids(k),s=+S.value,v=W.map((l,i)=>-.1*((i===s?b:0)+t*l[s])),p=v.map(q=>100*(Math.exp(q)-1)),c=W.reduce((a,l)=>a+l[s],0),nb=W.filter(l=>l[s]>0).length;
Q.forEach((e,i)=>{e.setAttribute('class','w k'+B.filter(q=>p[i]>=q).length+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : +${f(p[i])} %`});M.appendChild(Q[s]);
$('sl-texte').textContent=`${L[s].n} : +${f(p[s],1)} % d’emploi industriel. ${nb===0?'Aucune wilaya ne la compte parmi ses voisines : elle n’envoie rien.':`Elle envoie un effet à ${nb} wilaya${nb>1?'s':''}, avec un poids total de ${f(c)} (la moyenne est 1).`} Effet total, si tout le pays changeait : ${f(b+t)} (écart-type ${f(se)}). AIC : ${f(aic,1)}.${se>.4?' Attention : avec ce voisinage large, l’effet est mal mesuré.':''}`}
K.addEventListener('input',trace);S.addEventListener('input',trace);trace();
})();
