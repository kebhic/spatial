// Atelier du chapitre 2 d'ECO2 : dix paires, cinq divisions, cinq moyennes.
(async function(){
const base=document.currentScript?document.currentScript.src:document.querySelector('script[src$="eco2-02.js"]').src;
const D=await (await fetch(new URL('eco2-02.json',base))).json(),T=D.t,n=5,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const fr=(x,d)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}),lie=(i,j)=>D.l.some(l=>l[0]===Math.min(i,j)&&l[1]===Math.max(i,j));
const el=(t,a,x)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x)e.textContent=x;$('at-svg').appendChild(e);return e};
const court=['Béjaïa','Bouira','T. Ouzou','Sétif','B.B.A.'],P=T.map(t=>el('path',{class:'at-w',d:t.d})),paires=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)paires.push([i,j]);
const L=paires.map(([i,j])=>el('line',{class:'at-l',x1:T[i].x,y1:T[i].y,x2:T[j].x,y2:T[j].y}));
T.forEach((t,i)=>{el('circle',{class:'at-p',cx:t.x,cy:t.y,r:6});el('text',{class:'at-n',x:t.x,y:t.y-13},court[i]);el('text',{class:'at-v',x:t.x,y:t.y+24},fr(t.v,1)+' %')});
const b=$('at-svg').getBBox();$('at-svg').setAttribute('viewBox',`${b.x-10} ${b.y-8} ${b.width+20} ${b.height+16}`);
const voisins=i=>T.map((_,j)=>j).filter(j=>j!==i&&lie(i,j)),N=paires.length+2*n;let e=0;
function voir(){
 const pa=Math.min(e,10),di=Math.max(0,Math.min(e-10,5)),mo=Math.max(0,e-15),act=e<1?[]:e<=10?paires[e-1]:[(e-11)%5];
 P.forEach((p,i)=>p.setAttribute('class','at-w'+(act.includes(i)?' on':'')+(e>10&&act.length&&voisins(act[0]).includes(i)?' vo':'')));
 L.forEach((l,k)=>l.setAttribute('class','at-l'+(k<pa&&lie(...paires[k])?' oui':'')+(k===e-1&&!lie(...paires[k])?' non':'')));
 let h='<caption>'+(di?'W, normalisée ligne par ligne':'C, la contiguïté')+'</caption><thead><tr><td></td>'+court.map(c=>`<th scope="col">${c}</th>`).join('')+(e>=10?`<th scope="col">${mo?'Wy':'sᵢ'}</th>`:'')+'</tr></thead><tbody>';
 for(let i=0;i<n;i++){const v=voisins(i);h+=`<tr class="${e>10&&act[0]===i?'on':''}"><th scope="row">${court[i]}</th>`;
  for(let j=0;j<n;j++){const k=paires.findIndex(p=>p[0]===Math.min(i,j)&&p[1]===Math.max(i,j)),vu=i===j||k<pa,o=lie(i,j)&&i!==j;
   h+=`<td class="${o&&vu?'un ':''}${e<=10&&k===e-1&&i!==j?'on':''}">${!vu?'·':o?(i<di?'1/'+v.length:'1'):'0'}</td>`}
  h+=(e>=10?`<td class="som">${i<mo?fr(v.reduce((s,j)=>s+T[j].v,0)/v.length,3):mo?'·':v.length}</td>`:'')+'</tr>'}
 $('at-mat').innerHTML=h+'</tbody>';
 let t='Dix paires à examiner. La diagonale est déjà remplie : personne n\'est son propre voisin.';
 if(e>0&&e<=10){const[i,j]=paires[e-1];t=`${T[i].n} et ${T[j].n} `+(lie(i,j)?'se touchent : on écrit 1 deux fois, dans les deux sens.':'ne se touchent pas : on écrit 0 deux fois.');if(e===10)t+=' La colonne sᵢ compte les voisins : 14 au total, soit 2 × 7 frontières.'}
 else if(e>10&&e<=15){const i=e-11,d=voisins(i).length;t=`${T[i].n} a ${d} voisines. On divise sa ligne par ${d} : la somme de la ligne vaut 1.`}
 else if(e>15){const i=e-16,v=voisins(i),m=v.reduce((s,j)=>s+T[j].v,0)/v.length;t=`${T[i].n} : (${v.map(j=>fr(T[j].v,1)).join(' + ')}) / ${v.length} = ${fr(m,3)}. Sa propre valeur, ${fr(T[i].v,1)}, est ${T[i].v>m?'au-dessus':'au-dessous'} de ses voisines.`}
 $('at-texte').textContent=t;$('at-pos').textContent=`Étape ${e} sur ${N}`;$('at-prec').disabled=e===0;$('at-suiv').textContent=e===N?'Recommencer':'Suivant'}
$('at-suiv').addEventListener('click',()=>{e=e===N?0:e+1;voir()});$('at-prec').addEventListener('click',()=>{e--;voir()});voir();
})();
