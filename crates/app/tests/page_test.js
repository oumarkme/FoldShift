// Page test, run inside the page by page_test.ps1 after it has put two files from disk in the file boxes: checks the
// paths a user takes and leaves the report (JSON) in window.__pageTest, which page_test.ps1 reads.
window.__pageTest = '';
(async () => {
  const checks = [];
  const check = (name, ok, detail) => checks.push({ name, ok: !!ok, detail: String(detail ?? '') });
  const sleep = ms => new Promise(r => setTimeout(r, ms));
  const until = async (f, ms) => { const t = Date.now(); while (Date.now() - t < ms) { if (f()) return true; await sleep(200); } return false; };
  const json = async r => { const t = await r.text(); try { return JSON.parse(t); } catch (_) { return { text: t.slice(0, 200) }; } };
  try {
    const v = await json(await fetch('api/version'));
    check('version', !!v.version, v.version);
    // the files chosen from disk, then Compare
    const btn = document.querySelector('#goCmp');
    check('Compare enabled after choosing files', await until(() => !btn.disabled, 5000));
    btn.click();
    const done = await until(() => !document.querySelector('#nav [data-n="3"]').disabled && btn.textContent === 'Compare', 180000);
    check('comparison finished in the page', done, document.querySelector('#cmpErr')?.textContent || '');
    const imgs = [...document.querySelectorAll('.figs img')];
    await until(() => imgs.length && imgs.every(i => i.complete), 30000);
    check('figures shown', imgs.length >= 3 && imgs.every(i => i.naturalWidth > 500), imgs.map(i => i.naturalWidth).join(','));
    // the uploaded run (the example's files) must equal the built-in example run
    const hist = await json(await fetch('api/history'));
    const up = hist[0];
    const fd = new FormData(); fd.append('example', '1');
    const job = (await json(await fetch('api/compare', { method: 'POST', body: fd }))).job;
    let s;
    for (let i = 0; i < 900; i++) { s = await json(await fetch('api/job/' + job)); if (s.status !== 'running') break; await sleep(200); }
    check('example run', s.status === 'done', s.error || '');
    const a = up && (await json(await fetch('api/job/' + up.id))).summary, x = s.summary;
    check('upload equals built-in example', a && x && JSON.stringify(a.stats) === JSON.stringify(x.stats), a ? `RMSD ${a.stats?.rmsd_all_aligned} vs ${x?.stats?.rmsd_all_aligned}` : 'no uploaded run');
    const img = await fetch(`api/view?job=${job}&kind=overlay&yaw=30&pitch=20`);
    const ib = new Uint8Array(await img.arrayBuffer());
    check('rotated view', img.ok && ib[0] === 0xff && ib[1] === 0xd8 && ib.length > 10000, `${ib.length} bytes`);
    const dl = await fetch(`api/view?job=${job}&kind=distance&dl=1`);
    check('saved view has a file name', /filename="distance_map_this_view.jpeg"/.test(dl.headers.get('Content-Disposition') || ''), dl.headers.get('Content-Disposition'));
    const vd = await json(await fetch(`api/viewdata?job=${job}&kind=overlay`));
    check('view data', Array.isArray(vd.chains) && vd.chains.length > 0);
    const sq = await json(await fetch('api/sequence', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ example: true }) }));
    check('sequences of the example', (sq.reference || '').length > 300 && sq.reference !== sq.case, sq.error || sq.case_name);
    // Reset asks first, and Cancel keeps everything
    document.querySelector('#resetAll').click();
    const asked = await until(() => document.querySelector('#ask').open, 3000);
    check('Reset asks first', asked, document.querySelector('#askText').textContent);
    if (asked) document.querySelector('#askNo').click();
    await sleep(500);
    const after = await json(await fetch('api/history'));
    check('Cancel keeps the runs', after.length === hist.length + 1, `${after.length} runs`);
  } catch (err) {
    check('no script error', false, err && err.stack || err);
  }
  window.__pageTest = JSON.stringify({ ok: checks.every(c => c.ok), userAgent: navigator.userAgent, checks });
})();
