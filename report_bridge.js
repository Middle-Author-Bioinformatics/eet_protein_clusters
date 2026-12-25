/* Link embedded scientific views without changing their analyses. */
(() => {
  if (window.parent === window) return;
  const send = value => window.parent.postMessage(value, '*');
  let receiving = false;
  window.addEventListener('message', event => {
    if (event.source !== window.parent || !event.data) return;
    const message = event.data;
    receiving = true;
    if (message.type === 'eet-select-protein' && window.clusterEvidence) {
      const api = window.clusterEvidence;
      const id = api.data.view === 'sequences' ? message.protein_id : message.cluster;
      if (api.data.nodes.some(n => (n.protein_id || n.cluster) === id)) api.select(id);
    }
    if (message.type === 'eet-select-family' && window.clusterEvidence) {
      const api = window.clusterEvidence;
      if (api.data.view !== 'sequences') api.select(message.cluster);
      else {
        const field = document.getElementById('cluster-filter');
        if (field) { field.value = message.cluster; field.dispatchEvent(new Event('change')); }
      }
    }
    if (window.networkView && message.cluster) {
      const field = document.getElementById('protein-cluster');
      if (field) { field.value = message.cluster; field.dispatchEvent(new Event('input')); }
    }
    queueMicrotask(() => { receiving = false; });
  });
  const details = document.getElementById('details');
  if (details && window.clusterEvidence) {
    new MutationObserver(() => {
      if (receiving) return;
      const heading = details.querySelector('h2');
      if (!heading) return;
      const api = window.clusterEvidence, id = heading.textContent;
      const node = api.data.nodes.find(n => (n.protein_id || n.cluster) === id);
      if (!node) return;
      send(api.data.view === 'sequences' ? {type:'eet-protein-selected',protein_id:id} : {type:'eet-family-selected',cluster:id});
    }).observe(details, {childList:true});
  }
  document.addEventListener('click', event => {
    const member = event.target.closest('.member-id');
    if (member) send({type:'eet-protein-selected',protein_id:member.textContent.trim()});
    if (!window.clusterEvidence && !window.networkView && !window.structureAtlas) {
      const row = event.target.closest('tbody tr');
      if (row && row.cells.length) send({type:'eet-protein-selected',protein_id:row.cells[0].textContent.trim()});
    }
    const link = event.target.closest('a[href]');
    if (!link) return;
    const url = new URL(link.href, document.baseURI), base = new URL(document.baseURI);
    if (url.pathname.endsWith('.html') && url.protocol === base.protocol && url.origin === base.origin) {
      event.preventDefault(); send({type:'eet-open-document',href:url.href});
    } else if (url.protocol === base.protocol && url.origin === base.origin) {
      link.target = '_blank'; link.rel = 'noopener noreferrer';
    }
  });
  send({type:'eet-view-ready'});
})();
