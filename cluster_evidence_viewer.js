'use strict';
(() => {
  const data=JSON.parse(document.getElementById('report-data').textContent);
  const friendlyLabels={other_function_review:'ABC transport function',alternative_redox:'Other respiratory redox function',excluded_manual:'Marked non-candidate by reviewer'};
  for(const n of [...data.nodes,...(data.clusters||[])]){if(n.screening_decision==='unrelated_supported')n.screening_label='Supported function: '+n.annotation_group;else if(friendlyLabels[n.screening_decision])n.screening_label=friendlyLabels[n.screening_decision];}
  const $=id=>document.getElementById(id), canvas=$('network'),ctx=canvas.getContext('2d');
  const sequenceMode=data.view==='sequences',representativeMode=data.view==='representatives';
  const nodeId=n=>sequenceMode?n.protein_id:n.cluster;
  function labelColor(label){const numeric=/^cluster_(\d+)$/.exec(label);let h=2166136261;for(const c of label)h=Math.imul(h^c.charCodeAt(0),16777619);h^=h>>>16;const index=numeric?Number(numeric[1]):h>>>0;return `hsl(${(index*137.50776405)%360} 60% 43%)`;}
  if(sequenceMode){
    const families=new Map(data.clusters.map(n=>[n.cluster,n]));
    data.nodes=data.nodes.map(row=>{
      const family=families.get(row.cluster),known=row.heme_motif_count!==null;
      return {...row,n_proteins:1,predicted_gene:family.predicted_gene,predicted_product:family.predicted_product,
        notes:family.notes,group:family.group,annotation_group:family.annotation_group,color:family.color,
        candidate_status:family.candidate_status,status_reason:family.status_reason,
        screening_decision:family.screening_decision,screening_label:family.screening_label,focus:family.focus,
        decision_reason:family.decision_reason,decision_source:family.decision_source,screening_color:family.screening_color,
        cluster_color:labelColor(row.cluster),surface_proteins:row.surface_domain==='Yes'?1:0,
        heme_protein:known?(row.heme_motif_count>0?'Yes':'No'):'Unavailable',
        heme_proteins:known?(row.heme_motif_count>0?1:0):null,
        heme_motifs_median:row.heme_motif_count,heme_motifs_min:row.heme_motif_count,heme_motifs_max:row.heme_motif_count,
        heme_surface_same_protein:known?(row.heme_motif_count>0&&row.surface_domain==='Yes'?1:0):null,
        g5_context_proteins:row.g5_context?1:0,sortase_machinery_proteins:row.sortase_machinery?1:0,
        prevalent_domains:row.domains.join(' | '),domains:row.domains.map(name=>({name,proteins:1,fraction:1}))};
    });
    data.edges=data.edges.map(e=>({...e,mean_identity:e.identity_percent,protein_pairs:1}));
  }
  const byId=new Map(data.nodes.map(n=>[nodeId(n),n]));
  const clusterSizes=new Map();let shownDegree=new Map(),plottedDegree=new Map(),shownClusterSizes=new Map();
  for(const n of data.nodes)clusterSizes.set(n.cluster,(clusterSizes.get(n.cluster)||0)+1);
  let visible=[],edges=[],renderedEdges=[],highlightedIds=new Set(),highlightedEdges=new Set(),camera={x:0,y:0,scale:1},selected=null,drag=null,ticks=0,sortKey='n_proteins',ascending=false;
  let width=800,height=610,resizeTimer,layoutEpoch=0,tablePage=0,updateTimer,layoutSettled=false,drawPending=false;
  const pageSize=200;
  const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const fmt=v=>v===null||v===undefined?'Unavailable':Number.isInteger(v)?String(v):Number(v).toFixed(1);
  const defaultSupport=1;
  const disposition={prioritize_surface_heme:'Review: same-protein heme + surface',review_eet_annotation:'Review: EET-related annotation',deprioritized_alternative:'Deprioritized: alternative function',review_alternative_redox:'Review: alternative redox',review_function:'Retained: annotated function',retain_unresolved:'Retained: unresolved'};
  const range=n=>n.heme_motifs_median===null?'Unavailable':`${fmt(n.heme_motifs_median)}; ${n.heme_motifs_min}–${n.heme_motifs_max}`;
  const triage=(n,compact)=>`<p class="mini"><b>${esc(n.screening_label||'Screening not assessed')}</b></p>${compact?'':`<p class="mini">${esc(n.decision_reason||'')}</p>`}`;
  const count=(v,n)=>v===null||v===undefined?'Unavailable':`${v}/${n} proteins`;
  function details(n,compact=false){
    const ds=compact?n.domains.filter(d=>d.fraction>=data.rules.prevalent_domain_min_fraction).slice(0,3):n.domains;
    const structurePanel=()=>`<h3>Experimental structure evidence</h3><p class="mini">${sequenceMode?esc(n.structure_lookup_status.join(', ')):`Assessed: ${n.structure_assessed_proteins}/${n.n_proteins}; identical-sequence matches: ${n.structure_identical_proteins}; templates/partial matches: ${n.structure_template_proteins}; lookup errors: ${n.structure_error_proteins}`}</p><ul class="domain-list">${(n.structure_matches||[]).map(r=>`<li><a href="https://www.rcsb.org/structure/${encodeURIComponent(r.pdb_id)}" target="_blank" rel="noopener noreferrer">${esc(r.pdb_id)}</a> ${esc(r.match_type.replaceAll('_',' '))}; identity ${Math.round(Number(r.sequence_identity)*100)}%, query coverage ${Math.round(Number(r.query_coverage)*100)}%</li>`).join('')}</ul>`;
    const domains=ds.length?'<ul class="domain-list">'+ds.map(d=>`<li>${esc(d.name)} <span class="muted">${d.proteins}/${n.n_proteins} (${Math.round(d.fraction*100)}%)</span></li>`).join('')+'</ul>':'<p class="muted">None'+(compact?' at the prevalence threshold':' detected')+'</p>';
    if(sequenceMode){
      const matches=compact?'':`<h3>Sequence connections</h3><p class="mini">${data.similarity.available?`${plottedDegree.get(n.protein_id)||0} direct matches plotted; ${shownDegree.get(n.protein_id)||0} highlighted. ${shownClusterSizes.get(n.cluster)||0}/${clusterSizes.get(n.cluster)||0} family members highlighted. ${data.similarity.display_mode==='balanced'?'This is a sparse overview; additional pairwise matches are in the similarity CSV.':'Shared cluster membership can be indirect.'}${data.similarity.truncated?' Additional matches may be outside the HTML edge limit.':''}${data.similarity.source_scope==='exported_preview'?' Only a partial saved network was recovered.':''}`:'Similarity data unavailable. The cluster label comes from saved membership; no alignment lines can be drawn.'}</p>`;
      return `<h2>${esc(n.protein_id)}</h2><span class="badge">${esc(n.cluster)}</span>${matches}${triage(n,compact)}<h3>Top NR product</h3><p>${esc(n.top_nr_product)}</p>${compact?'':`<p class="mini">NR hit organism: ${esc(n.top_nr_taxon)}</p><p class="mini">Cluster prediction: ${esc(n.predicted_gene||'not inferred')} — ${esc(n.predicted_product||'not inferred')}</p>`}<dl class="facts"><dt>Surface-domain</dt><dd>${n.surface_domain}</dd><dt>Heme-protein (motif screen)</dt><dd>${esc(n.heme_protein)}</dd><dt># hemes: motif estimate</dt><dd>${fmt(n.heme_motif_count)}</dd><dt>Heme + surface, same protein</dt><dd>${n.heme_surface_same_protein===null?'Unavailable':n.heme_surface_same_protein?'Yes':'No'}</dd><dt>G5 / adhesive context</dt><dd>${n.g5_context?'Yes':'No'}</dd><dt>Sortase machinery</dt><dd>${n.sortase_machinery?'Yes':'No'}</dd></dl><h3>Protein domains</h3>${domains}<p class="mini">Cluster disposition: ${esc(disposition[n.candidate_status])}</p>${compact?'':structurePanel()}<div class="notes"><b>Cluster notes</b><p>${esc((compact&&n.notes.length>100?n.notes.slice(0,100)+'… (click for full notes)':n.notes)||'None')}</p></div>`;
    }
    return `<h2>${esc(n.cluster)}</h2>${representativeMode?`<p class="mini">Representative: ${esc(n.representative_protein)} (${n.representative_length} aa)</p>`:''}<strong>${esc(n.predicted_product||'Prediction unavailable')}</strong><p class="mini">${esc(n.predicted_gene||'Gene unavailable')} · ${n.n_proteins} proteins</p><span class="badge">${esc(n.annotation_group)}</span>${triage(n,compact)}<dl class="facts"><dt>Surface-domain</dt><dd>${n.surface_domain} (${count(n.surface_proteins,n.n_proteins)})</dd><dt>Heme-protein (motif screen)</dt><dd>${esc(n.heme_protein)}${n.heme_proteins===null?'':` (${count(n.heme_proteins,n.n_proteins)})`}</dd><dt># hemes: motif estimate</dt><dd>${range(n)}${n.heme_motifs_median===null?'':' median; range'}</dd><dt>Heme + surface, same protein</dt><dd>${count(n.heme_surface_same_protein,n.n_proteins)}</dd><dt>G5 / adhesive context</dt><dd>${count(n.g5_context_proteins,n.n_proteins)}</dd><dt>Sortase machinery</dt><dd>${count(n.sortase_machinery_proteins,n.n_proteins)}</dd></dl><h3>${compact?'Prevalent':'All detected'} domains</h3>${domains}<p class="mini"><b>${esc(disposition[n.candidate_status])}</b></p>${compact?'':`<p class="mini">${esc(n.status_reason)}</p><details><summary>Observed NR labels and rule support</summary><ul>${n.product_counts.slice(0,30).map(p=>`<li>${esc(p.label)}: ${p.proteins}/${n.n_proteins}</li>`).join('')}</ul><p class="mini">Uninformative NR labels: ${n.uninformative_nr_proteins}/${n.n_proteins}. Rule-support counts: ${esc(JSON.stringify(n.category_counts))}. Concordant product + domain counts: ${esc(JSON.stringify(n.concordant_counts))}.</p></details>`}${compact?'':structurePanel()}<div class="notes"><b>Other notes</b><p>${esc((compact&&n.notes.length>100?n.notes.slice(0,100)+'… (click for full notes)':n.notes)||'None')}</p></div>`;
  }
  function color(n){
    if($('color').value==='screening')return n.screening_color;
    if($('color').value==='cluster') return n.cluster_color;
    if($('color').value==='function') return n.color;
    let h=0;for(const c of n.predicted_product||'Unavailable')h=(Math.imul(31,h)+c.charCodeAt(0))|0;
    return `hsl(${(h>>>0)%360} 55% 43%)`;
  }
  function filterState(){
    return {query:$('search').value.trim().toLowerCase(),status:$('status').value,
      groups:new Set([...$('group').querySelectorAll('input:checked')].map(el=>el.value)),surface:$('surface-group').value,cluster:$('cluster-filter').value};
  }
  function pass(n,f){
    const category=f.status==='heme_surface'?n.heme_surface_same_protein>0:f.status==='known_other'?n.screening_decision==='unrelated_supported'&&['dna_rna','protein_homeostasis'].includes(n.group):f.status==='unresolved'?['unknown','mixed_review'].includes(n.screening_decision):true;
    const surface=f.surface==='all'||(f.surface==='yes'?n.surface_domain==='Yes':n.surface_domain==='No');
    return category&&surface&&f.groups.has(n.group)&&(f.cluster==='all'||n.cluster===f.cluster)&&(!f.query||[n.protein_id||'',n.top_nr_product||'',n.top_nr_taxon||'',n.cluster,n.predicted_product,n.predicted_gene,n.prevalent_domains,...n.domains.map(d=>d.name)].join(' ').toLowerCase().includes(f.query));
  }
  function selectionPrompt(){
    $('details').innerHTML=`<h2>Select a ${sequenceMode?'protein':'cluster'}</h2><p class="muted">Click any dot or a highlighted table row to see its details.</p>`;
  }
  function groupSummary(){
    const boxes=[...$('group').querySelectorAll('input')],checked=boxes.filter(el=>el.checked);
    $('group-summary').textContent='Function groups: '+(checked.length===boxes.length?'All':checked.length===0?'None':checked.length===1?groups.get(checked[0].value):checked.length+' selected')+($('surface-group').value==='all'?'':$('surface-group').value==='yes'?' · Surface detected':' · No surface detected');
  }
  function networkNotice(){
    const notice=$('network-notice'),partial=data.similarity.source_scope==='exported_preview';
    notice.classList.toggle('warning',!data.similarity.available||partial||!!data.similarity.truncated||(!edges.length&&visible.length>1));
    if(!data.similarity.available){notice.textContent='No sequence-match data loaded. Dots show saved cluster membership only; no similarity lines can be drawn. Refresh with the completed clustering folder, or rebuild its missing work data.';return;}
    if(sequenceMode&&data.similarity.display_mode==='balanced'){
      notice.textContent=(partial?'Partial similarity data: only the saved preview is available. ':'')+`Balanced display: ${renderedEdges.length.toLocaleString()} lines from ${data.similarity.eligible_edges.toLocaleString()} available matches at ≥${data.similarity.min_identity}% identity. Strongest ${data.similarity.neighbors} per protein plus a connectivity backbone; all proteins remain. `;
      if(Number($('identity').value)>data.similarity.min_identity)notice.textContent+=`Current display cutoff: ${$('identity').value}%. `;
      if(data.similarity.full_csv){const link=document.createElement('a');link.href=data.similarity.full_csv;link.download=data.similarity.full_csv;link.textContent='All available matches (CSV)';notice.append(link);}
      return;
    }
    const prefix=partial?'Partial similarity data: only previously exported links were recovered. ':data.similarity.truncated?'Link limit: only '+data.edges.length.toLocaleString()+' of '+data.similarity.total_edges.toLocaleString()+' retained matches are loaded. ':'';
    if(!edges.length&&visible.length>1){notice.textContent=prefix+(data.edges.length?'No lines match the current highlight selection; no qualifying connections for the current selection. Other proteins remain plotted. ':'No saved connections are available in this report. ')+(sequenceMode?'Members of one MCL cluster may be linked indirectly through other proteins.':'Family-view lines connect different clusters; within-family matches appear in the sequence view.');return;}
    if(representativeMode){notice.textContent='Independent MMseqs2 representative search. '+data.similarity.metric+'. Local matches may cover only part of a protein; this is not an all-member family comparison.';return;}
    notice.textContent=prefix+(sequenceMode?'Lines show retained direct sequence matches; members of one MCL cluster need not have a line between every pair.':'Lines summarize retained matches between different MCL clusters. Within-family matches appear in the sequence view.');
  }
  function update(){
    const filters=filterState();visible=data.nodes.filter(n=>pass(n,filters));const ids=new Set(visible.map(nodeId));
    const identity=Math.max(0,Math.min(100,Number($('identity').value)||0)),support=Math.max(1,Number($('support').value)||1);
    // Biological selections highlight; numeric thresholds actually reduce lines drawn.
    renderedEdges=data.edges.filter(e=>e.mean_identity>=identity&&e.protein_pairs>=support);
    edges=renderedEdges.filter(e=>ids.has(e.source)||ids.has(e.target));
    highlightedIds=ids;highlightedEdges=new Set(edges);
    shownDegree=new Map();plottedDegree=new Map();for(const e of renderedEdges)for(const id of [e.source,e.target])plottedDegree.set(id,(plottedDegree.get(id)||0)+1);shownClusterSizes=new Map();for(const n of visible)shownClusterSizes.set(n.cluster,(shownClusterSizes.get(n.cluster)||0)+1);for(const e of edges)for(const id of [e.source,e.target])shownDegree.set(id,(shownDegree.get(id)||0)+1);
    networkNotice();groupSummary();$('tooltip').style.display='none';
    $('count').textContent=sequenceMode?`${data.nodes.length.toLocaleString()} sequence dots · ${renderedEdges.length.toLocaleString()} lines plotted · ${visible.length.toLocaleString()} proteins highlighted in ${new Set(visible.map(n=>n.cluster)).size} families.`:`${data.nodes.length.toLocaleString()} families · ${renderedEdges.length.toLocaleString()} lines plotted · ${visible.length.toLocaleString()} families highlighted. All proteins remain visible; evidence selections only change highlighting.`;
    if(data.similarity.truncated)$('count').textContent+=' Explicit export limit: '+data.edges.length.toLocaleString()+' of '+data.similarity.total_edges.toLocaleString()+' saved lines loaded.';
    if(data.similarity.source_scope==='exported_preview')$('count').textContent+=' Partial exported network only; full similarity graph unavailable.';
    const cats=new Map();for(const n of visible){const key=$('color').value==='screening'?n.screening_label:$('color').value==='cluster'?n.cluster:$('color').value==='function'?n.annotation_group:(n.predicted_product||'Unavailable');if(!cats.has(key))cats.set(key,n);}
    $('legend').innerHTML=[...cats].slice(0,24).map(([k,n])=>`<span><i class="swatch" style="background:${color(n)}"></i>${esc(k)}</span>`).join('')+(cats.size>24?`<span>+ ${cats.size-24} labels; click a cluster for its annotation</span>`:'');
    if(visible.length&&visible.length!==data.nodes.length)$('legend').innerHTML+='<span><i class="swatch" style="background:transparent;border:2px solid #d87912"></i>Outlined dots match selections; others remain as context</span>';
    tablePage=0;renderTable();draw();
    if(selected)$('details').innerHTML=details(selected);
  }
  function renderTable(){
    const sorted=[...visible].sort((a,b)=>{const x=a[sortKey],y=b[sortKey];const d=typeof x==='number'&&typeof y==='number'?x-y:String(x??'').localeCompare(String(y??''));return (ascending?d:-d)||a.cluster.localeCompare(b.cluster);});
    const pages=Math.max(1,Math.ceil(sorted.length/pageSize));tablePage=Math.min(tablePage,pages-1);
    $('table-page').textContent=`Page ${tablePage+1}/${pages} · ${visible.length.toLocaleString()} highlighted rows; downloads include all highlighted rows`;
    $('table-prev').disabled=tablePage===0;$('table-next').disabled=tablePage===pages-1;
    const slice=sorted.slice(tablePage*pageSize,(tablePage+1)*pageSize);
    if(sequenceMode){$('rows').innerHTML=slice.map(n=>`<tr data-node="${esc(nodeId(n))}"><td>${esc(n.protein_id)}</td><td>${esc(n.cluster)}</td><td>${esc(n.top_nr_product)}</td><td>${esc(n.top_nr_taxon)}</td><td>${n.surface_domain}</td><td>${esc(n.heme_protein)}</td><td>${fmt(n.heme_motif_count)}</td><td>${esc(n.prevalent_domains||'None detected')}</td></tr>`).join('');return;}
    $('rows').innerHTML=slice.map(n=>`<tr data-cluster="${esc(n.cluster)}"><td>${esc(n.cluster)}</td><td>${n.n_proteins}</td><td>${esc(n.predicted_gene)}</td><td>${esc(n.predicted_product)}</td><td>${esc(n.annotation_group)}</td><td>${esc(n.screening_label||disposition[n.candidate_status])}</td><td>${n.surface_domain} (${n.surface_proteins}/${n.n_proteins})</td><td>${esc(n.heme_protein)}</td><td>${range(n)}</td><td>${esc(n.prevalent_domains||'None at threshold')}</td></tr>`).join('');
  }
  function select(id){selected=byId.get(id);if(selected){$('details').innerHTML=details(selected);draw();}}
  function layout(){
    // Components use retained similarity links, never annotation/color groups.
    // Large sequence views use static component placement and interactive zoom.
    // Initialize each connected component separately, then relax springs and
    // local spatial-grid repulsion. Function colors never determine positions.
    const adj=new Map(visible.map(n=>[nodeId(n),[]]));for(const e of edges){adj.get(e.source).push(e.target);adj.get(e.target).push(e.source);}
    const seen=new Set(),components=[];
    for(const n of visible){if(seen.has(nodeId(n)))continue;const list=[nodeId(n)];seen.add(nodeId(n));for(let i=0;i<list.length;i++)for(const j of adj.get(list[i]))if(!seen.has(j)){seen.add(j);list.push(j);}components.push(list);}
    components.sort((a,b)=>b.length-a.length||a[0].localeCompare(b[0]));
    const target=Math.max(800,Math.sqrt(visible.length)*75);let x=0,y=0,rowh=0;
    for(const component of components){const side=Math.max(55,Math.sqrt(component.length)*47);if(x+side>target&&x){x=0;y+=rowh+35;rowh=0;}for(let i=0;i<component.length;i++){const n=byId.get(component[i]),angle=i*2.399963229728653,r=component.length>1?Math.sqrt(i)*20:0;n.x=x+side/2+r*Math.cos(angle);n.y=y+side/2+r*Math.sin(angle);n.homeX=x+side/2;n.homeY=y+side/2;n.vx=n.vy=0;}x+=side+35;rowh=Math.max(rowh,side);}
    ticks=0;const epoch=++layoutEpoch;layoutSettled=!edges.length||visible.length>10000||edges.length>50000;fit();if(edges.length&&visible.length<=10000&&edges.length<=50000){const nodes=[...visible],links=[...edges];requestAnimationFrame(()=>relax(epoch,nodes,links));}else draw();
  }
  function relax(epoch,layoutNodes,layoutEdges){
    if(epoch!==layoutEpoch)return;
    if(ticks++>180||!layoutEdges.length){layoutSettled=true;draw();return;}
    const cell=55,grid=new Map();
    for(const n of layoutNodes){const k=`${Math.floor(n.x/cell)},${Math.floor(n.y/cell)}`;if(!grid.has(k))grid.set(k,[]);grid.get(k).push(n);}
    for(const n of layoutNodes){const gx=Math.floor(n.x/cell),gy=Math.floor(n.y/cell);for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++)for(const m of grid.get(`${gx+dx},${gy+dy}`)||[]){if(m===n)continue;let x=n.x-m.x,y=n.y-m.y,d2=x*x+y*y+1;n.vx+=x*65/d2;n.vy+=y*65/d2;}n.vx+=(n.homeX-n.x)*.002;n.vy+=(n.homeY-n.y)*.002;}
    for(const e of layoutEdges){const a=byId.get(e.source),b=byId.get(e.target),dx=b.x-a.x,dy=b.y-a.y,d=Math.hypot(dx,dy)||1,target=40+(100-e.mean_identity)*1.5,f=(d-target)*.015;a.vx+=dx/d*f;a.vy+=dy/d*f;b.vx-=dx/d*f;b.vy-=dy/d*f;}
    for(const n of layoutNodes){if(drag&&drag.node===n)continue;n.vx*=.65;n.vy*=.65;n.x+=Math.max(-8,Math.min(8,n.vx));n.y+=Math.max(-8,Math.min(8,n.vy));}
    draw();requestAnimationFrame(()=>relax(epoch,layoutNodes,layoutEdges));
  }
  function fit(){
    if(!data.nodes.length){camera={x:width/2,y:height/2,scale:1};draw();return;}
    let minx=Infinity,maxx=-Infinity,miny=Infinity,maxy=-Infinity;for(const n of data.nodes){minx=Math.min(minx,n.x);maxx=Math.max(maxx,n.x);miny=Math.min(miny,n.y);maxy=Math.max(maxy,n.y);}
    camera.scale=Math.min(2,(width-70)/(maxx-minx+50),(height-70)/(maxy-miny+50));camera.x=width/2-(minx+maxx)/2*camera.scale;camera.y=height/2-(miny+maxy)/2*camera.scale;draw();
  }
  const radius=n=>Math.min(22,5+Math.log2(n.n_proteins+1)*1.6);
  function point(n){return {x:n.x*camera.scale+camera.x,y:n.y*camera.scale+camera.y};}
  function draw(){
    if(drawPending)return;drawPending=true;requestAnimationFrame(()=>{drawPending=false;paint();});
  }
  function paint(){
    ctx.clearRect(0,0,width,height);ctx.fillStyle='#fff';ctx.fillRect(0,0,width,height);
    const active=highlightedIds.size!==data.nodes.length;
    for(const e of renderedEdges){
      const a=point(byId.get(e.source)),b=point(byId.get(e.target)),emphasized=highlightedEdges.has(e);
      ctx.lineWidth=(sequenceMode||representativeMode)?.4+2.6*e.identity_percent/100:.5+Math.min(7,Math.log2(e.protein_pairs+1));
      ctx.globalAlpha=emphasized?.85:.4;
      ctx.strokeStyle=selected&&(e.source===nodeId(selected)||e.target===nodeId(selected))?'#395570':emphasized?'#5e7892':'#9cabb9';
      ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke();
    }
    for(const n of data.nodes){
      const p=point(n),emphasized=highlightedIds.has(nodeId(n)),r=radius(n)*Math.min(1.4,Math.max(.35,camera.scale));
      ctx.globalAlpha=active&&!emphasized?.4:1;ctx.beginPath();ctx.arc(p.x,p.y,r,0,Math.PI*2);ctx.fillStyle=color(n);ctx.fill();
      if(selected===n||active&&emphasized){ctx.globalAlpha=1;ctx.lineWidth=selected===n?2.5:2;ctx.strokeStyle=selected===n?'#172b3c':'#d87912';ctx.stroke();}
      if(data.nodes.length<35){ctx.fillStyle='#29465e';ctx.font='11px system-ui';ctx.fillText(nodeId(n),p.x+r+3,p.y+4);}
    }
    ctx.globalAlpha=1;
  }
  function hit(x,y){let best=null,distance=Infinity;for(const n of data.nodes){const p=point(n),d=Math.hypot(p.x-x,p.y-y);if(d<radius(n)*Math.min(1.4,Math.max(.35,camera.scale))+5&&d<distance){best=n;distance=d;}}return best;}
  function download(text,name){const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'text/csv;charset=utf-8'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}
  function makeCSV(rows,fields){const cell=v=>'"'+String(v??'').replace(/"/g,'""')+'"';return [fields.map(cell).join(','),...rows.map(r=>fields.map(f=>cell(r[f])).join(','))].join('\r\n')+'\r\n';}
  canvas.addEventListener('pointerdown',e=>{const r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;drag={node:null,selectNode:hit(x,y),x,y,moved:false};canvas.setPointerCapture(e.pointerId);$('tooltip').style.display='none';});
  canvas.addEventListener('pointermove',e=>{const r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;if(drag){const dx=x-drag.x,dy=y-drag.y;if(Math.hypot(dx,dy)>1)drag.moved=true;if(drag.node){drag.node.x+=dx/camera.scale;drag.node.y+=dy/camera.scale;}else{camera.x+=dx;camera.y+=dy;}drag.x=x;drag.y=y;draw();return;}const n=hit(x,y);$('tooltip').style.display=n?'block':'none';if(n){$('tooltip').innerHTML=details(n,true);$('tooltip').style.left=`${Math.max(0,Math.min(width-345,x+15))}px`;$('tooltip').style.top=`${Math.max(0,Math.min(height-400,y+10))}px`;}});
  canvas.addEventListener('pointerup',()=>{if(drag&&!drag.moved&&drag.selectNode)select(nodeId(drag.selectNode));drag=null;});
  canvas.addEventListener('pointercancel',()=>{drag=null;});canvas.addEventListener('pointerleave',()=>{$('tooltip').style.display='none';});
  canvas.addEventListener('wheel',e=>{e.preventDefault();const r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top,old=camera.scale;camera.scale=Math.max(.02,Math.min(15,old*Math.exp(-e.deltaY*.001)));camera.x=x-(x-camera.x)*camera.scale/old;camera.y=y-(y-camera.y)*camera.scale/old;draw();},{passive:false});
  $('rows').addEventListener('click',e=>{const row=e.target.closest('tr[data-node],tr[data-cluster]');if(row)select(row.dataset.node||row.dataset.cluster);});

  for(const id of ['search','status','surface-group','cluster-filter','color','identity','support'])$(id).addEventListener(id==='search'||id==='identity'||id==='support'?'input':'change',()=>{clearTimeout(updateTimer);if(data.nodes.length>10000&&id==='search')updateTimer=setTimeout(update,200);else update();});
  $('reset').addEventListener('click',()=>{$('search').value='';$('status').value=data.default_view||'all';for(const el of $('group').querySelectorAll('input'))el.checked=true;$('cluster-filter').value='all';$('surface-group').value='all';$('identity').value=data.similarity.min_identity??0;$('support').value=defaultSupport;update();fit();});
  $('download').addEventListener('click',()=>download(makeCSV(sequenceMode?visible.map(n=>({...n,domains:n.domains.map(d=>d.name).join(' | ')})):visible,data.node_csv.split(/\r?\n/)[0].split(',')),sequenceMode?'visible_sequence_evidence.csv':'visible_cluster_evidence.csv'));
  const groups=new Map(data.nodes.map(n=>[n.group,n.annotation_group]));
  for(const [value,label]of [...groups].sort((a,b)=>a[1].localeCompare(b[1]))){const item=document.createElement('label'),box=document.createElement('input');box.type='checkbox';box.value=value;box.checked=true;item.append(box,document.createTextNode(label));$('group').append(item);}
  $('group').addEventListener('change',update);
  for(const [id,checked]of [['group-all',true],['group-clear',false]])$(id).addEventListener('click',()=>{for(const el of $('group').querySelectorAll('input'))el.checked=checked;update();});
  document.addEventListener('click',e=>{if(!$('group-picker').contains(e.target))$('group-picker').open=false;});
  $('group-picker').addEventListener('keydown',e=>{if(e.key==='Escape'){$('group-picker').open=false;$('group-summary').focus();}});
  for(const id of [...new Set(data.nodes.map(n=>n.cluster))].sort()){const o=document.createElement('option');o.value=id;o.textContent=id;$('cluster-filter').append(o);}
  const screeningOption=document.createElement('option');screeningOption.value='screening';screeningOption.textContent='Screening decision';$('color').prepend(screeningOption);if(!sequenceMode)$('color').value='screening';
  const nav=document.createElement('a');nav.textContent=representativeMode?'Detailed family overview':sequenceMode?'Family overview':'Sequence view (colored by cluster)';nav.href=representativeMode||sequenceMode?data.family_report:data.sequence_report;$('report-links').append(nav);
  if(sequenceMode){
    $('search-label').textContent='Highlight protein, cluster or domain';document.title='EET protein sequences — MCL clusters';$('report-title').textContent='EET protein sequences';
    $('report-description').textContent='One dot per protein sequence. Color = MCL cluster. Every sequence from the selected prediction clusters is retained, including singletons.';
    canvas.setAttribute('aria-label','Protein sequence similarity network');
    const o=document.createElement('option');o.value='cluster';o.textContent='MCL cluster';$('color').prepend(o);$('color').value='cluster';
    $('support-control').hidden=true;$('support').value=1;
    $('table-head').innerHTML='<tr><th data-sort="protein_id">Protein</th><th data-sort="cluster">MCL cluster</th><th data-sort="top_nr_product">Top NR product</th><th data-sort="top_nr_taxon">NR hit organism</th><th data-sort="surface_domain">Surface domain</th><th data-sort="heme_protein">Heme protein</th><th data-sort="heme_motif_count">Heme motifs</th><th>Protein domains</th></tr>';
  }
  if(representativeMode){
    document.title='EET family representative search';$('report-title').textContent='Family representative similarity network';
    $('report-description').textContent=`One dot per ${data.cluster_method==='mmseqs'?'new MMseqs2':'existing MCL'} family, searched independently using one representative. All families are shown initially; screening filters remain available.`;
    $('cluster-filter').closest('label').firstChild.textContent='Family';
    $('support-control').hidden=true;$('support').value=defaultSupport;
  }
  $('table-prev').addEventListener('click',()=>{tablePage--;renderTable();});$('table-next').addEventListener('click',()=>{tablePage++;renderTable();});
  for(const th of document.querySelectorAll('[data-sort]'))th.addEventListener('click',()=>{ascending=sortKey===th.dataset.sort?!ascending:true;sortKey=th.dataset.sort;renderTable();});
  if(data.annotation_method==='not_inferred'){$('report-description').textContent+=' Cluster gene/product names have not been inferred; per-protein NR annotations remain available.';const option=$('color').querySelector('option[value="annotation"]');if(option)option.disabled=true;}
  $('identity').min=data.similarity.min_identity??0;$('identity').value=data.similarity.min_identity??0;
  $('layout-note').textContent=sequenceMode?(data.similarity.available?'Links are retained DIAMOND protein-pair alignments. Line width increases with amino-acid identity. Components use the exported edges; positions are schematic, not ANI distances. Force relaxation is disabled above 10,000 visible sequences.':data.similarity.reason):data.similarity.available?'Links summarize retained DIAMOND protein pairs. Line width = pair count (log scale); spring length uses mean identity. Positions are schematic, with no calibrated distance or ANI axes. All retained links, including single-pair links, are shown by default.':'Sequence similarity unavailable. Dots are an inventory layout only; no similarity is inferred from annotations.';
  if(representativeMode)$('layout-note').textContent='Independent MMseqs2 representative alignments. Line width increases with reported identity. Positions are schematic, not a calibrated distance scale. Short local alignments can join families sharing only a domain.';
  if(sequenceMode&&data.similarity.display_mode==='balanced')$('layout-note').textContent='Sparse overview: strongest matches plus a maximum-identity spanning forest preserve available connected components at the chosen cutoff. Missing lines may be omitted display redundancy; full pairwise matches remain in the CSV. Coordinates are schematic.';
  if(data.similarity.source_notice)$('layout-note').textContent=data.similarity.source_notice+' '+$('layout-note').textContent;
  $('methods').innerHTML='<ul>'+data.limitations.map(x=>`<li>${esc(x)}</li>`).join('')+`<li>Functional group: one nonconflicting product/domain category in at least ${Math.round(data.rules.category_min_fraction*100)}% of all proteins. Deprioritization additionally needs concordant product AND domain evidence within at least ${Math.round(data.rules.deprioritize_min_fraction*100)}%, known motif counts, no registered same-protein heme+surface combination and no detected cytochrome-family domains. Only rule categories explicitly marked for deprioritization qualify.</li><li>Prevalent domains: detected in at least ${Math.round(data.rules.prevalent_domain_min_fraction*100)}% of proteins; repeats count once per protein.</li><li>${esc(data.similarity.reason||data.similarity.metric)}. ${representativeMode?'Representative edges come from a new search, not aggregated MCL input pairs. The browser filters one reported identity per representative pair. ':''}${sequenceMode?'Sequence edges include within-cluster and between-cluster pairs; no self-pairs. The browser identity filter applies to each protein pair. Edge capping can split displayed components; it never removes a sequence dot.':''} Missing cross-family edges may reflect the original search filters; this is not an exhaustive representative-sequence alignment.</li>${sequenceMode||representativeMode?'':'<li>The identity control filters edges by their precomputed mean over pairs passing the report-generation cutoff; it does not reapply individual HSP filters. Full edge measurements remain in the saved similarity CSV beside the report.</li>'}</ul><details><summary>Exact configured screening rules</summary><pre id="rule-source"></pre></details>`;
  $('rule-source').textContent=JSON.stringify(data.rules,null,2);
  function resize(){const rect=canvas.getBoundingClientRect();width=rect.width;height=rect.height;const dpr=window.devicePixelRatio||1;canvas.width=width*dpr;canvas.height=height*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);fit();}
  window.addEventListener('resize',()=>{clearTimeout(resizeTimer);resizeTimer=setTimeout(resize,100);});
  $('support').value=defaultSupport;$('status').value=data.default_view||'all';
  const families=sequenceMode?data.clusters:data.nodes;
  $('triage-summary').textContent=`Family evidence: ${families.filter(n=>n.heme_surface_same_protein>0).length} heme + surface domain · ${families.filter(n=>n.screening_decision==='unrelated_supported').length} DNA/RNA or chaperone function · ${families.filter(n=>['unknown','mixed_review'].includes(n.screening_decision)).length} unresolved. Evidence selections highlight matches without hiding proteins.`;selectionPrompt();
  resize();visible=data.nodes;edges=data.edges;layout();update();
  window.clusterEvidence={data,isSettled:()=>layoutSettled&&!drawPending,select,getVisible:()=>({nodes:visible,edges}),getHighlighted:()=>({nodes:visible,edges}),getRendered:()=>({nodes:data.nodes,edges:renderedEdges}),getCamera:()=>({...camera}),coordinates:()=>data.nodes.map(n=>({id:nodeId(n),x:n.x,y:n.y})),point:id=>point(byId.get(id)),details};
})();
