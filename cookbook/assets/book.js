(() => {
  'use strict';
  const base = document.body.dataset.base;
  const models = window.cookbookModels || [];
  const page = document.body.dataset.page;
  const filters = [...document.querySelectorAll('.family-filter')];
  const cards = [...document.querySelectorAll('.recipe-card')];
  for (const button of filters) {
    button.addEventListener('click', () => {
      let count = 0;
      for (const card of cards) {
        card.hidden = button.dataset.family !== 'All' && card.dataset.family !== button.dataset.family;
        count += Number(!card.hidden);
      }
      for (const item of filters) {
        item.classList.toggle('active', item === button);
        item.setAttribute('aria-pressed', String(item === button));
      }
      document.querySelector('#result-count').textContent = count + (count === 1 ? ' recipe' : ' recipes');
    });
  }

  const dialog = document.getElementById('search-dialog');
  const field = document.getElementById('search-field');
  const results = document.getElementById('search-results');
  const entries = models.map(m => ({...m, href: 'recipes/' + m.slug + '.html'})).concat([
    {title: 'How to choose a Stage 2 model', family: 'Decision guide', summary: 'Choose a prior or exploratory route from observed phenotypes, PC loadings and lead profiles.', keywords: 'decision guide flowchart prior PCA model choice ambiguous zero censoring mixture missing broad peak long tail', href: 'decisions.html'},
    {title: 'G-MoQ 101', family: 'Guide', summary: 'From unconditional quantile GWAS through whitening, PCA and Stage 2.', keywords: 'method guide covariance RIF weights allele', href: 'methods.html'},
    {title: 'Sources and code', family: 'Reference', summary: 'Data releases, source repositories and editable Quarto project.', keywords: 'download Github add page', href: 'resources.html'}
  ]);
  function search() {
    const normalize = value => value.toLowerCase().normalize('NFKD').replace(/[^a-z0-9 ]/g, '');
    const query = normalize(field.value.trim()).split(/\s+/);
    const found = entries.filter(e => {
      const terms = normalize([e.title,e.family,e.example,e.summary,e.keywords].join(' '));
      return query.every(word => terms.includes(word));
    });
    results.replaceChildren();
    for (const hit of found) {
      const link = document.createElement('a');
      link.href = base + '/' + hit.href;
      const title = document.createElement('strong');
      title.textContent = hit.title;
      const detail = document.createElement('span');
      detail.textContent = hit.example || hit.family;
      link.append(title, detail);
      results.append(link);
    }
    if (!found.length) results.textContent = 'No matching pages. Try a phenotype or model family.';
  }
  function openSearch() {
    if (dialog.open) return;
    dialog.showModal();
    field.value = '';
    search();
    field.focus();
  }
  document.querySelector('.search-open').addEventListener('click', openSearch);
  document.getElementById('search-close').addEventListener('click', () => dialog.close());
  dialog.addEventListener('click', e => {if(e.target === dialog && !e.target.closest('.dialog-head')) {
    const rect=dialog.getBoundingClientRect();
    if(e.clientX<rect.left || e.clientX>rect.right || e.clientY<rect.top || e.clientY>rect.bottom) dialog.close();
  }});
  field.addEventListener('input', search);
  field.addEventListener('keydown', event => {
    if(event.key === 'ArrowDown') {event.preventDefault(); results.querySelector('a')?.focus();}
    if(event.key === 'Enter') results.querySelector('a')?.click();
  });
  document.addEventListener('keydown', event => {
    if(event.key === '/' && !event.metaKey && !event.ctrlKey && !event.altKey && !event.target.closest('input,textarea,[contenteditable]')) {
      event.preventDefault(); openSearch();
    }
  });

  for (const block of document.querySelectorAll('.prose pre')) {
    if (block.closest('.console-transcript')) continue;
    const container = block.closest('div.sourceCode') || block;
    const toolbar = document.createElement('div');
    toolbar.className = 'code-tools';
    const lang = document.createElement('span');
    lang.textContent = /bash|shell/.test(block.className) ? 'Shell' : 'R';
    const button = document.createElement('button');
    button.type = 'button';
    button.textContent = 'Copy code';
    button.addEventListener('click', async () => {
      const code = block.querySelector('code') || block;
      try {
        await navigator.clipboard.writeText(code.innerText);
        button.textContent = 'Copied ✓';
      } catch {
        const range = document.createRange();
        range.selectNodeContents(code);
        const selection = window.getSelection();
        selection.removeAllRanges(); selection.addRange(range);
        button.textContent = 'Code selected';
      }
      setTimeout(() => {button.textContent = 'Copy code';}, 1500);
    });
    toolbar.append(lang,button);
    container.before(toolbar);
  }
  const next = document.querySelector('.next-recipe');
  const index = models.findIndex(m => m.slug === page);
  if (next && index >= 0 && index+1 < models.length) {
    next.href = models[index+1].slug + '.html';
    next.textContent = models[index+1].title + ' →';
    next.hidden = false;
  }
  const sectionLinks=[...document.querySelectorAll('.page-nav nav a[href^="#"]')];
  if(sectionLinks.length && 'IntersectionObserver' in window) {
    const tracker = new IntersectionObserver(entries => {
      for (const entry of entries) if(entry.isIntersecting) {
        for(const a of sectionLinks) a.classList.toggle('reading',a.hash === '#' + entry.target.id);
      }
    }, {rootMargin:'-7% 0px -66% 0px'});
    for(const a of sectionLinks) {const anchor=document.getElementById(a.hash.slice(1)); if(anchor)tracker.observe(anchor);}
  }
})();
