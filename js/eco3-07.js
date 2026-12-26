// Atelier du chapitre 7 d'ECO3 : d'où vient la densité de PME d'une wilaya, selon le SDEM.
(async function(){
const base=document.querySelector('script[src$="eco3-07.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-07.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,M=$('mt-svg'),S=$('mt-w'),K=$('mt-p'),[x0,y0,x1,y1]=C.boite,B=[.8,.95,1.05,1.25],N=['Elle-même','Ses voisines','La pluie','Elle seule'];
const f=x=>x.toLocaleString('fr-FR',{minimumFractionDigits:2,maximumFractionDigits:2});M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Béjaïa');
const cl=v=>'mt'+B.filter(q=>v>=q).length;
function trace(){const s=+S.value,k=+K.value,Z=k<0?D.t:D.p[k],P=D.p.map(p=>p[s]);
Q.forEach((e,i)=>{e.setAttribute('class','w '+cl(Z[i])+(i===s?' pm-sel':''));e.firstChild.textContent=`${L[i].n} : × ${f(Z[i])}`});M.appendChild(Q[s]);
const X=v=>330+Math.log(v)*130;$('mt-axe').innerHTML='<path d="M330 8V182" stroke="var(--encre2)" stroke-dasharray="4 4"/>'+P.map((v,i)=>{const a=Math.min(330,X(v)),b=Math.abs(X(v)-330);return `<text class="si-t" x="140" y="${34+i*42}" text-anchor="end">${N[i]}</text><rect x="${a}" y="${16+i*42}" width="${Math.max(b,1)}" height="26" class="${cl(v)}" stroke="var(--limite)"/><text class="si-t" x="${v>=1?X(v)+8:a-8}" y="${34+i*42}" text-anchor="${v>=1?'start':'end'}">× ${f(v)}</text>`}).join('');
const j=P.map(v=>Math.abs(Math.log(v))).reduce((a,v,i,t)=>v>t[a]?i:a,0),q=['ses propres caractéristiques','ses voisines','la pluie, commune avec ses voisines','ce qu’elle a de propre, et que le modèle n’explique pas'];
$('mt-texte').textContent=`${L[s].n} : ${f(D.t[s])} fois la densité de la wilaya typique, soit ${P.map(f).join(' × ')}. Le facteur le plus fort : ${q[j]}. C’est une association, pas une cause.`}
for(const e of[S,K])e.addEventListener('input',trace);trace();
})();
