// Atelier du chapitre 4 d'ECO3 : deviner une wilaya manquante.
(async function(){
const base=document.querySelector('script[src$="eco3-04.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),[C,D]=await Promise.all(['carte.json','eco3-04.json'].map(async f=>(await fetch(new URL(f,base))).json())),L=C.wilayas,M=$('mq-svg'),S=$('mq-w'),[x0,y0,x1,y1]=C.boite;
const f=(x,d=1)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}).replace('-','−'),K={pu:[D.pme,'u',' PME pour 1 000 habitants',[12,18,24,32]],pa:[D.pme,'a',' PME pour 1 000 habitants',[12,18,24,32]],i:[D.ind,'a',' emplois industriels pour 1 000 habitants',[5,8,13,20]]};
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);const Q=L.map((w,i)=>{const e=document.createElementNS(NS,'path');e.setAttribute('d',w.d);e.appendChild(document.createElementNS(NS,'title'));e.addEventListener('click',()=>{S.value=i;trace()});M.appendChild(e);S.add(new Option(w.n,i));return e});S.value=L.findIndex(w=>w.n==='Béjaïa');
const N=t=>t==='Voisines'?'moyenne des voisines':t.toLowerCase().replace('sem','SEM');
function trace(){const [Z,k,u,B]=K[$('mq-y').value],s=+S.value,P=[['Vraie valeur',Z.vrai[s]],['Régression',Z[k][0][s]],['Voisines',Z.v[s]],['SEM',Z[k][1][s]]];
Q.forEach((e,i)=>{e.setAttribute('class','w k'+(i===s?0:B.filter(q=>Z.vrai[i]>=q).length)+(i===s?' pm-sel aj-vide':''));e.firstChild.textContent=i===s?`${L[i].n} : cachée`:`${L[i].n} : ${f(Z.vrai[i])}${u}`});M.appendChild(Q[s]);
$('mq-leg').innerHTML=[`moins de ${B[0]}`,`${B[0]} à ${B[1]}`,`${B[1]} à ${B[2]}`,`${B[2]} à ${B[3]}`,`${B[3]} et plus`].map((x,i)=>`<li><i style="background:var(--c${i})"></i>${x}</li>`).join('');
const h=Math.max(...P.map(q=>q[1])),X=v=>190+v/h*290;$('mq-axe').innerHTML=P.map(([t,v],i)=>`<text class="si-t" x="180" y="${34+i*42}" text-anchor="end">${t}</text><rect x="190" y="${16+i*42}" width="${X(v)-190}" height="26" class="${i?'mq-b':'mq-v'}"/><text class="si-t" x="${X(v)+8}" y="${34+i*42}">${f(v)}</text>`).join('');
const E=P.slice(1).map(([t,v])=>[t,100*(v/P[0][1]-1)]),m=[...E].sort((a,b)=>Math.abs(Math.log(1+a[1]/100))-Math.abs(Math.log(1+b[1]/100)))[0];$('mq-texte').textContent=`${L[s].n} a en réalité ${f(P[0][1])}${u}. Erreurs : ${E.map(([t,v])=>`${N(t)} ${v>0?'+':''}${f(v,0)} %`).join(', ')}. La plus proche : ${N(m[0])}.`}
for(const e of[S,$('mq-y')])e.addEventListener('input',trace);trace();
})();
