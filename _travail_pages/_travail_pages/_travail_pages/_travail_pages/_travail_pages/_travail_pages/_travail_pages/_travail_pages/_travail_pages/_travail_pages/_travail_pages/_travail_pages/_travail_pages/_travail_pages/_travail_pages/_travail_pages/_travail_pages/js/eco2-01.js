// Ateliers du chapitre 1 d'ECO2 : une grille, puis les 48 wilayas. Les couleurs donnent l'ordre de contiguïté.
(async function(){
const base=document.querySelector('script[src$="eco2-01.js"]').src,NS='http://www.w3.org/2000/svg',$=i=>document.getElementById(i);
const el=(p,t,a,x)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x!==undefined)e.textContent=x;p.appendChild(e);return e};
const pl=(n,m)=>n+' '+m+(n>1?'s':'');
// Grille
const N=9,S=30,G=$('gr-svg'),C=[];G.setAttribute('viewBox',`-1 -1 ${N*S+2} ${N*S+2}`);
for(let i=0;i<N;i++)for(let j=0;j<N;j++){const r=el(G,'rect',{x:j*S,y:i*S,width:S,height:S}),t=el(G,'text',{x:j*S+S/2,y:i*S+S/2+5,'text-anchor':'middle'});C.push([i,j,r,t])}
const DEP={centre:[4,4],bord:[4,0],coin:[0,0]};
function grille(){const[a,b]=DEP[$('gr-pos').value],reine=$('gr-regle').value==='reine',m=+$('gr-max').value,n=[];$('gr-maxv').textContent=m;
 for(const[i,j,r,t]of C){const x=Math.abs(i-a),y=Math.abs(j-b),k=reine?Math.max(x,y):x+y,v=k<=m;r.setAttribute('class','or'+(v?Math.min(k,9):'x'));t.setAttribute('class','ot'+(v&&k<4?' cl':''));t.textContent=v?k:'';if(v&&k)n[k]=(n[k]||0)+1}
 $('gr-texte').textContent=n.slice(1).map((v,k)=>`ordre ${k+1} : ${v}`).join(' ; ')+'.'}
['gr-pos','gr-regle','gr-max'].forEach(i=>$(i).addEventListener('input',grille));grille();
// Carte
const W=(await (await fetch(new URL('carte.json',base))).json()),w=W.wilayas,M=$('ca-svg'),[x0,y0,x1,y1]=W.boite;
M.setAttribute('viewBox',`${x0-8} ${y0-8} ${x1-x0+16} ${y1-y0+16}`);
const P=w.map((v,i)=>{const p=el(M,'path',{d:v.d});el(p,'title',{});p.addEventListener('click',()=>{$('ca-dep').value=i;carte()});return p});
w.map((v,i)=>[v.n,i]).sort((a,b)=>a[0].localeCompare(b[0],'fr')).forEach(([t,i])=>$('ca-dep').add(new Option(t,i)));$('ca-dep').value=w.findIndex(v=>v.c==='06');
function carte(){const d=+$('ca-dep').value,o=Array(w.length).fill(-1);o[d]=0;let f=[d];while(f.length){const g=[];for(const i of f)for(const j of w[i].v)if(o[j]<0){o[j]=o[i]+1;g.push(j)}f=g}
 const haut=Math.max(...o),m=Math.min(+$('ca-max').value,haut);$('ca-maxv').textContent=$('ca-max').value;
 o.forEach((k,i)=>{P[i].setAttribute('class','or'+(k<=m?k:'x'));P[i].firstChild.textContent=w[i].n+(k?', ordre '+k:', départ')});
 const l=[];for(let k=1;k<=m;k++)l.push(o.filter(x=>x===k).length);const s=l.reduce((a,b)=>a+b,0);
 $('ca-texte').textContent=`Depuis ${w[d].n}, ordre 1 : ${w[d].v.map(j=>w[j].n).join(', ')}. En ${pl(m,'pas')}, on atteint ${s} wilayas sur 47`.replace('1 pass','1 pas').replace(/pass\b/,'pas')+(m===haut?` ; la plus lointaine est à l'ordre ${haut}.`:'.')+' Nombre par ordre : '+l.join(', ')+'.'}
['ca-dep','ca-max'].forEach(i=>$(i).addEventListener('input',carte));carte();
})();
