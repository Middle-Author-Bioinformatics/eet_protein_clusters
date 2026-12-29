/* Present scientific evidence first; keep secondary controls available. */
(() => {
  function apply(){
    document.body.classList.add('academic-view');
    const embedded=window.parent!==window;
    if(!embedded)return;
    document.body.classList.add(window.clusterEvidence||window.networkView||window.structureAtlas?'embedded-figure':'embedded-document');
    const byId=id=>document.getElementById(id);
    window.addEventListener('message',event=>{
      if(event.source!==window.parent||event.data?.type!=='eet-search')return;
      const input=byId('search');if(!input||input.value===event.data.query)return;
      input.value=event.data.query||'';input.dispatchEvent(new Event('input',{bubbles:true}));
    });
    // Remove packaging instructions from legacy pages as well as newly built
    // views. Scientific results and their underlying payloads remain intact.
    for(const p of document.querySelectorAll('p')){
      if(/The main interactive views are embedded|Keep the results folder for downloads|Open a family profile to access|Click a cluster for its protein-by-domain table/.test(p.textContent))p.hidden=true;
    }
    for(const id of ['report-description','report-links','layout-note','triage-summary']){const e=byId(id);if(e)e.hidden=true;}
    document.querySelectorAll('.connection-help').forEach(e=>e.hidden=true);
    function options(parent,title,id){
      let detail=byId(id);if(detail)return detail.lastElementChild;
      detail=document.createElement('details');detail.id=id;detail.className='science-options';
      const summary=document.createElement('summary');summary.textContent=title;detail.append(summary);
      const content=document.createElement('div');detail.append(content);parent.append(detail);return content;
    }
    function move(target,ids){for(const id of ids){const e=byId(id);if(!e)continue;const label=e.closest('label')||document.querySelector(`label[for="${id}"]`);if(label&&label.contains(e))target.append(label);else{if(label)target.append(label);target.append(e)}}}
    function observe(id,fn){const e=byId(id);if(e){fn(e);new MutationObserver(()=>fn(e)).observe(e,{childList:true})}}
    if(window.clusterEvidence){
      const primary=document.querySelector('.primary-controls');
      if(primary){const target=options(primary,'Selection options','evidence-selection-options');move(target,['status','group-picker','cluster-filter','download']);}
      const display=byId('display-options');if(display?.firstElementChild)display.firstElementChild.textContent='Network options';
      const data=window.clusterEvidence.data;
      if(!data.similarity?.available||data.similarity?.source_scope==='exported_preview'){
        const note=document.createElement('p');note.className='science-caption';
        note.textContent=!data.similarity?.available?'Pairwise sequence comparisons are unavailable; this figure shows saved family membership.':'Only a subset of saved pairwise comparisons is represented in this figure.';
        document.querySelector('.workspace')?.before(note);
      }
      const methods=byId('methods');if(methods){
        methods.replaceChildren();
        for(const text of ['Sequence comparisons and MCL clustering delineate protein families. Connections represent retained pairwise similarities; family membership can also reflect indirect connections.',
          'Putative functions are summarized from NR annotations, domain composition and heme-related sequence motifs. Surface-associated domains provide evidence of protein architecture, rather than measured localization. These observations do not by themselves establish electron-transfer activity.']){
          const p=document.createElement('p');p.textContent=text;methods.append(p);
        }
        const summary=methods.parentElement.querySelector('summary');if(summary)summary.textContent='Methods';
      }
      const details=byId('details');if(details&&details.querySelector('h2')?.textContent.startsWith('Select')){
        const p=details.querySelector('p');if(p)p.textContent='Select a protein or family to examine its annotations.';
      }
    }
    if(window.networkView){
      const data=window.networkView.data;
      if(data.nodes.length<data.total_nodes||data.edges.length<data.total_edges){
        const note=document.createElement('p');note.className='science-caption';
        note.textContent='The figure contains a subset of the saved associations. An unshown domain or connection does not establish biological absence.';
        byId('controls')?.after(note);
      }
      const controls=byId('controls');if(controls){
        const target=options(controls,'Network options','domain-network-options');
        move(target,['group','include-neighbors','threshold','pair','labels','hide-isolated','reset','relax','download-data','download-table','download-image']);
      }
      const cluster=byId('protein-cluster');
      if(cluster){const update=()=>{const c=window.networkView.data.members?.cluster_index?.clusters?.find(c=>c.id===cluster.value);if(c&&byId('cluster-status'))byId('cluster-status').textContent=`${c.id}: domain composition of ${c.proteins.toLocaleString()} proteins.`};cluster.addEventListener('input',update);update();}
    }
    if(window.structureAtlas){
      const left=byId('left'),filters=document.querySelector('.filters');
      if(left&&filters){
        const target=options(left,'Structure filters','structure-filter-options');
        const detail=target.parentElement;filters.before(detail);target.append(filters);
        const color=document.querySelector('.colorbox');if(color)target.append(color);
      }
      const method=left?.querySelector('details.section');if(method)method.hidden=true;
      if(byId('mapSubtitle'))byId('mapSubtitle').textContent='Protein fold similarity';
      const model=byId('modelPanel');if(model){
        const target=options(model,'Model options','model-display-options');target.parentElement.classList.add('model-options');
        const anchor=byId('featureSection');if(anchor)anchor.before(target.parentElement);
        const height=document.querySelector('.sizeControl');if(height)target.append(height);
        move(target,['spin','reset3d','featureColor']);
      }
      const list=byId('featureList');if(list){
        const detail=document.createElement('details');detail.className='feature-call-list';detail.id='feature-call-list';
        const summary=document.createElement('summary');summary.textContent='Domain and motif calls';detail.append(summary);list.before(detail);detail.append(list);
      }
      observe('details',element=>{
        for(const key of element.querySelectorAll('.key')){
          if(['Model status','Cluster status'].includes(key.textContent)){key.classList.add('metadata-detail');key.nextElementSibling?.classList.add('metadata-detail')}
          if(key.textContent==='NR taxon')key.textContent='Best-hit taxon';
          if(key.textContent==='NR product')key.textContent='Best-hit product';
        }
      });
      observe('neighborList',element=>{
        if(element.querySelector('.more-neighbors'))return;
        const buttons=[...element.children].filter(e=>e.tagName==='BUTTON');if(buttons.length<=8)return;
        const detail=document.createElement('details');detail.className='more-neighbors';
        const summary=document.createElement('summary');summary.textContent=`All ${buttons.length} structural neighbors`;detail.append(summary);
        for(const button of buttons.slice(8))detail.append(button);element.append(detail);
      });
    }
    if(document.body.classList.contains('embedded-document')){
      for(const p of document.querySelectorAll('body>p')){
        if(p.querySelectorAll('a').length>=3||/alignment_status:.*hmm_status:.*tree_status:/.test(p.textContent)){
          const target=options(document.body,'Analysis files','family-analysis-files');target.append(p);
        }
      }
      for(const p of document.querySelectorAll('p.note')){
        if(/selected domains: 1 = detected/.test(p.textContent))p.textContent='Domain columns: 1 = detected; 0 = no call at the configured thresholds. Repeats count once.';
      }
    }
  }
  if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',apply,{once:true});else apply();
  if(document.fonts)document.fonts.ready.then(()=>window.dispatchEvent(new Event('resize')));
})();
