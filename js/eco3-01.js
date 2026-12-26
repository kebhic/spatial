// Atelier du chapitre 1 d'ECO3 : trois interrupteurs, huit modèles.
(async function(){
const base=document.querySelector('script[src$="eco3-01.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-01.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,n=L.length,M=$('fa-svg'),S=$('fa-w'),[x0,y0,x1,y1]=C.boite,B=[.02,.2,1,3];
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−');M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Béjaïa');
const moy=v=>D.v.map(l=>l.reduce((s,j)=>s+v[j],0)/l.length),serie=(r,v)=>{let o=[...v],a=v;for(let k=0;k<400&&r;k++){a=moy(a).map(q=>r*q);o=o.map((q,i)=>q+a[i])}return o};
const NOM={'000':'linéaire','010':'SLX','100':'SAR','001':'SEM','110':'SDM','011':'SDEM','101':'SAC','111':'GNS'};
function trace(){const [r,t,l]=['fa-r','fa-t','fa-l'].map(i=>$(i).checked),m=NOM[[r,t,l].map(Number).join('')],[ro,la,b,th,LL,aic]=D.m[m],s=+S.value,u=Array(n).fill(0),x=$('fa-c').value==='x';u[s]=1;let v;
if(x){const w=moy(u);v=serie(ro,u.map((q,i)=>-.1*(b*q+th*w[i])))}else v=serie(ro,serie(la,u.map(q=>.1*q)));const p=v.map(q=>100*(Math.exp(q)-1));
$('fa-eq').textContent=`${m==='linéaire'?'Modèle linéaire':m} : y = ${r?'ρWy + ':''}α + Xβ${t?' + WXθ':''} + ${l?'u, avec u = λWu + ε':'ε'}.  AIC : ${f(aic,1)}`;
Q.forEach((e,i)=>{e.setAttribute('class','w k'+B.filter(q=>p[i]>=q).length+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : ${f(p[i])} %`});M.appendChild(Q[s]);
const vo=D.v[s],a=vo.reduce((q,j)=>q+p[j],0)/vo.length,o=p.filter((_,i)=>i!==s&&!vo.includes(i)),z=o.reduce((q,w)=>q+w,0)/o.length;
$('fa-texte').textContent=`${L[s].n} : ${p[s]>=0?'+':''}${f(p[s])} % d’emploi industriel. Ses ${vo.length} voisines, en moyenne : ${a>0?'+':''}${f(a)} %. Les autres wilayas : ${z>0?'+':''}${f(z)} %. `+(x?`Si toutes les wilayas changeaient ensemble : +${f(100*(Math.exp(-.1*(b+th)/(1-ro))-1),1)} %.`:(!r&&!l?'Un choc imprévu ne voyage pas dans ce modèle.':'Un choc imprévu voyage par ρ et par λ, jamais par θ.'))}
['fa-r','fa-t','fa-l','fa-c','fa-w'].forEach(i=>$(i).addEventListener('input',trace));trace();
})();
