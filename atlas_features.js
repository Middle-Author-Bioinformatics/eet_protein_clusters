// Runs inside the atlas script, sharing its selected protein and CA viewer.
let currentFeatures=null,activeFeature=null,highlightedResidues=new Set();
const featurePalette=['#70d6cd','#a5b4fc','#ffbd89','#e6a2d8','#9bd989','#8cc9fc'];
function featureColor(f){return f.kind==='motif'?'#ffae91':featurePalette[hash(f.accession||f.label)%featurePalette.length]}
function svgElement(tag,attributes={},text=''){
  const element=document.createElementNS('http://www.w3.org/2000/svg',tag);
  for(const [key,value]of Object.entries(attributes))element.setAttribute(key,value);
  if(text)element.textContent=text;
  return element;
}
function chooseFeature(f){
  activeFeature=f;highlightedResidues=new Set();
  const mapping=currentFeatures?.mapping||{},positions=mapping.model_to_query||[];
  if(f)for(let i=0;i<positions.length;i++)if(positions[i]>=f.start&&positions[i]<=f.end)highlightedResidues.add(i);
  for(const button of $('featureList').children)button.classList.toggle('feature-active',f&&Number(button.dataset.feature)===f.index);
  for(const shape of $('featureTrack').querySelectorAll('[data-feature]')){
    shape.setAttribute('stroke',f&&Number(shape.dataset.feature)===f.index?'#fff0b3':'none');
    shape.setAttribute('stroke-width','3');
  }
  if(!f)$('featureSelection').textContent='Click a domain or motif to highlight its mapped residues in 3D.';
  else{
    const same=new Set(mapping.identical||[]),substitutions=[...highlightedResidues].filter(i=>!same.has(i)).length;
    $('featureSelection').textContent=`${f.label}${f.accession?' ('+f.accession+')':''} · query ${f.start}–${f.end}`+
      (positions.length?` · ${highlightedResidues.size}/${f.end-f.start+1} residues mapped · ${f.end-f.start+1-highlightedResidues.size} absent from coordinates · ${substitutions} template substitutions`:
        ' · 3D projection unavailable: '+(mapping.note||mapping.status||'no coordinate model').replaceAll('_',' '));
    const authorIds=[...highlightedResidues].map(i=>selectedModel?.backbone.residue_ids?.[i]).filter(v=>v!==undefined);
    if(authorIds.length)$('featureSelection').textContent+=` · model chain ${selectedModel.backbone.chain}: `+(authorIds.length<=10?authorIds.join(', '):authorIds[0]+'…'+authorIds.at(-1));
  }
  if(selectedModel){const b=selectedModel.backbone;const mode=$('featureColor').value;
    $('viewerLabel').textContent=`3D Cα backbone · chain ${b.chain} · ${b.xyz.length/3} residues · `+
      (f?'selected feature projection':mode==='domains'?'domain colors':mode==='motifs'?'motif colors':trace?.predicted?'pLDDT colors':'N → C colors');}
  scheduleViewer();
}
function renderFeatures(protein){
  currentFeatures=D.features?.[protein.protein_id]||{domains:[],motifs:[],mapping:{status:'feature_data_unavailable'}};
  activeFeature=null;highlightedResidues=new Set();
  const f=currentFeatures,track=$('featureTrack'),list=$('featureList');track.replaceChildren();list.replaceChildren();
  const calls=[...(f.domains||[]),...(f.motifs||[])].map((call,index)=>({...call,index}));
  const notes=[];
  if(!f.domains_available)notes.push('Domain boundaries unavailable in the saved results. Domain names remain in the annotations.');
  else if(!f.domains?.length)notes.push('No selected domain calls for this protein.');
  if(!f.sequence_available)notes.push('Original query sequence unavailable; motif positions are not inferred from a homolog.');
  else notes.push(`${(f.motifs||[]).filter(m=>m.motif==='cxxch').length} canonical CXXCH matches; ${f.motifs?.length||0} heme-related pattern matches including extended motifs.`);
  if(f.mapping?.status==='aligned_template')notes.push('3D colors project query positions onto a homolog template.');
  else if(f.mapping?.note)notes.push(f.mapping.note);
  $('featureStatus').textContent=notes.join(' ');
  $('featureColor').disabled=!(f.mapping?.model_to_query?.length);
  const length=f.length||0,left=48,width=800,lanes=[];
  if(length){
    track.append(svgElement('line',{x1:left,x2:left+width,y1:24,y2:24,stroke:'#728da5','stroke-width':2}));
    track.append(svgElement('text',{x:left,y:14},'1'));
    track.append(svgElement('text',{x:left+width,y:14,'text-anchor':'end'},String(length)));
    for(const call of calls.filter(c=>c.kind==='domain')){
      let lane=lanes.findIndex(end=>end<call.start);if(lane<0){lane=lanes.length;lanes.push(0)}lanes[lane]=call.end;
      call.y=38+lane*22;
    }
    const motifY=48+Math.max(lanes.length,1)*22;
    track.append(svgElement('text',{x:0,y:motifY+10},'Motifs'));
    for(const call of calls){
      const x=left+(call.start-1)/length*width,w=Math.max(call.kind==='motif'?4:2,(call.end-call.start+1)/length*width);
      const shape=svgElement('rect',{x,y:call.kind==='domain'?call.y:motifY,width:w,height:call.kind==='domain'?15:10,
        fill:featureColor(call),rx:3,'data-feature':call.index,tabindex:0,role:'button',
        'aria-label':`${call.kind}: ${call.label}, query residues ${call.start} to ${call.end}`});
      shape.append(svgElement('title',{},`${call.label}${call.accession?' ('+call.accession+')':''}: ${call.start}–${call.end}${call.match?' · '+call.match:''}${call.selection==='reported'?' · reported call; selection flag not saved':''}`));
      shape.addEventListener('click',()=>chooseFeature(call));
      shape.addEventListener('keydown',event=>{if(event.key==='Enter'||event.key===' '){event.preventDefault();chooseFeature(call)}});
      track.append(shape);
    }
    track.setAttribute('viewBox',`0 0 900 ${motifY+28}`);
  }else{
    track.setAttribute('viewBox','0 0 900 70');
    track.append(svgElement('text',{x:15,y:35},'Query sequence length unavailable.'));
  }
  for(const call of calls){
    const button=add(list,'button','');button.dataset.feature=call.index;
    const swatch=add(button,'span','','featureSwatch');swatch.style.background=featureColor(call);
    add(button,'span',`${call.label} ${call.start}–${call.end}`);
    button.title=[call.accession,call.match,call.selection==='reported'?'Reported call; selection flag not saved':''].filter(Boolean).join(' · ');
    button.onclick=()=>chooseFeature(call);
  }
  chooseFeature(null);
}
function featureResidueColor(index){
  if(highlightedResidues.has(index))return '#ffe2a1';
  if(activeFeature)return '#52677b';
  const mode=$('featureColor').value;
  if(mode!=='default'){
    const q=currentFeatures?.mapping?.model_to_query?.[index];
    const calls=currentFeatures?.[mode]||[];
    const feature=q?calls.find(f=>f.start<=q&&q<=f.end):null;
    return feature?featureColor(feature):'#52677b';
  }
  return trace?.predicted?plddtColor(trace.bfactor[index]):`hsl(${190+120*index/(trace?.points.length||1)},70%,68%)`;
}
$('featureColor').onchange=()=>{chooseFeature(null);scheduleViewer()};
$('clearFeature').onclick=()=>chooseFeature(null);
$('viewerHeight').oninput=()=>{$('viewerbox').style.height=$('viewerHeight').value+'px';resized()};
let expanded=false;
function expandModel(value){
  expanded=value;$('modelPanel').classList.toggle('expanded',value);
  $('modelPanel').setAttribute('role',value?'dialog':'region');
  if(value)$('modelPanel').setAttribute('aria-modal','true');else $('modelPanel').removeAttribute('aria-modal');
  $('expandModel').setAttribute('aria-expanded',String(value));
  $('expandModel').textContent=value?'Restore model size':'Expand model';
  document.body.style.overflow=value?'hidden':'';$('expandModel').focus();resized();
}
$('expandModel').onclick=()=>expandModel(!expanded);
document.addEventListener('keydown',event=>{
  if(!expanded)return;
  if(event.key==='Escape'){event.preventDefault();expandModel(false)}
  if(event.key==='Tab'){
    const buttons=[...$('modelPanel').querySelectorAll('button:not(:disabled),select:not(:disabled),input:not(:disabled),[tabindex="0"]')].filter(e=>e.getClientRects().length);
    const first=buttons[0],last=buttons.at(-1);
    if(event.shiftKey&&document.activeElement===first){event.preventDefault();last.focus()}
    else if(!event.shiftKey&&document.activeElement===last){event.preventDefault();first.focus()}
  }
});
