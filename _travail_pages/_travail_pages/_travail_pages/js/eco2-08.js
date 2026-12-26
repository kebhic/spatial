// Atelier du chapitre 8 d'ECO2 : combien de matrices montre-t-on, et que conclut-on ?
(async function(){
const base=document.querySelector('script[src$="eco2-08.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i),J=await (await fetch(new URL('eco2-08.json',base))).json(),M=$('se-svg'),n=J.n.length,vu=new Set(J.n.map((_,i)=>i));
const f=(x,d=2)=>x.toLocaleString('fr-FR',{minimumFractionDigits:d,maximumFractionDigits:d}),el=(t,a,x)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x!==undefined)e.textContent=x;M.appendChild(e);return e};
const L=$('se-liste');J.n.forEach((t,i)=>{const l=document.createElement('label'),c=document.createElement('input');c.type='checkbox';c.checked=true;c.addEventListener('change',()=>{c.checked?vu.add(i):vu.delete(i);voir()});l.append(c,' '+t);L.appendChild(l)});
const coche=g=>{vu.clear();[...L.querySelectorAll('input')].forEach((c,i)=>{c.checked=g(i);if(c.checked)vu.add(i)});voir()};
function voir(){const V=J.v[$('se-var').value],mes=$('se-mes').value,o=[...vu].sort((a,b)=>J.l[a]-J.l[b]||a-b),H=Math.max(1,o.length)*36+58,I=mes==='I',X=x=>I?14+(x+.3)*425:14+(x-.5)*132;M.setAttribute('viewBox',`0 0 340 ${H}`);M.replaceChildren();
 (I?[-.2,0,.2,.4]:[1,1.5,2,2.5]).forEach(x=>{el('path',{class:'se-g',d:`M${X(x)} 6V${H-26}`});el('text',{class:'se-t',x:X(x),y:H-8,'text-anchor':'middle'},f(x,1))});
 o.forEach((k,r)=>{const y=34+r*36,s=V.p[k]<.05;if(I)el('rect',{class:'se-b',x:X(V.b[k][0]),y:y-6,width:X(V.b[k][1])-X(V.b[k][0]),height:12});el('text',{class:'se-n',x:4,y:y-11},J.n[k]);const c=el('circle',{class:s?'se-o':'se-v',cx:X(I?V.I[k]:V.e[k]),cy:y,r:5});const t=document.createElementNS(NS,'title');t.textContent=`${J.n[k]} : Moran ${f(V.I[k],3)}, p = ${f(V.p[k],4)}, effet ${f(V.e[k])}`;c.appendChild(t)});
 const a=o.map(k=>I?V.I[k]:V.e[k]),s=o.filter(k=>V.p[k]<.05).length;
 $('se-texte').textContent=!o.length?'Cochez au moins une matrice.':`${o.length} matrice${o.length>1?'s':''} montrée${o.length>1?'s':''} sur ${n}. p < 0,05 pour ${s} d'entre elles. ${I?'Indice de Moran':'Effet total'} de ${f(Math.min(...a))} à ${f(Math.max(...a))}. `+(o.length<n?'Un lecteur ne voit pas ce que vous avez retiré.':`En tenant compte des quatorze essais, p corrigée = ${f(V.pc,V.pc<.01?4:2)}.`)}
$('se-tout').addEventListener('click',()=>coche(()=>true));$('se-belles').addEventListener('click',()=>{const V=J.v[$('se-var').value],t=J.n.map((_,i)=>i).sort((a,b)=>V.p[a]-V.p[b]).slice(0,3);coche(i=>t.includes(i))});
['se-var','se-mes'].forEach(i=>$(i).addEventListener('input',voir));voir();
})();
