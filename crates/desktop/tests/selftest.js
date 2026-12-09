// Self-test of the page inside the real window (FOLDSHIFT_SELFTEST=<report.json>). Runs once after the page has
// loaded, checks the paths a user takes, and sends a report; the app then writes it and quits.
(() => {
  if (window.top !== window || window.__foldshiftSelftest) return;
  window.__foldshiftSelftest = true;
  const checks = [];
  const check = (name, ok, detail) => checks.push({ name, ok: !!ok, detail: detail ?? '' });
  const sleep = ms => new Promise(r => setTimeout(r, ms));
  const until = async (f, ms) => { const t = Date.now(); while (Date.now() - t < ms) { if (f()) return true; await sleep(200); } return false; };
  const json = async r => { const t = await r.text(); try { return JSON.parse(t); } catch (_) { return { text: t.slice(0, 200) }; } };
  const report = extra => fetch('selftest/report', { method: 'POST', body: JSON.stringify({ ok: checks.every(c => c.ok), userAgent: navigator.userAgent, checks, ...extra }) });
  async function run() {
    check('page loaded', !!document.querySelector('#goCmp'), location.href);
    const v = await json(await fetch('api/version'));
    check('version', !!v.version, v.version);
    // a large upload arrives whole (48 MB, like a big AlphaFold zip)
    const n = 48 << 20, b = new Uint8Array(n);
    for (let i = 0; i < n; i++) b[i] = (Math.imul(i, 2654435761) >>> 24) & 255;
    let sum = 0; for (let i = 0; i < n; i += 4093) sum = (sum + b[i]) % 1000000007;
    const e = await json(await fetch('selftest/echo', { method: 'POST', body: new Blob([b]) }));
    check('48 MB upload intact', e.len === n && e.sum === sum, `${e.len} bytes, sum ${e.sum} (expected ${n}, ${sum})`);
    // the example files, chosen in the page's file boxes, then Compare
    const file = async (url, name) => new File([await (await fetch(url)).blob()], name, { type: 'application/zip' });
    const put = (id, f) => { const dt = new DataTransfer(); dt.items.add(f); const el = document.getElementById(id); el.files = dt.files; el.dispatchEvent(new Event('change', { bubbles: true })); };
    put('rz', await file('selftest/reference.zip', 'BSCL2_reference.zip'));
    put('cz', await file('selftest/case.zip', 'BSCL2_c.974dupG.zip'));
    const btn = document.querySelector('#goCmp');
    check('Compare enabled after choosing files', await until(() => !btn.disabled, 5000));
    btn.click();
    const done = await until(() => !document.querySelector('#nav [data-n="3"]').disabled && btn.textContent === 'Compare', 180000);
    check('comparison finished in the page', done, document.querySelector('#cmpErr')?.textContent || '');
    const imgs = [...document.querySelectorAll('.figs img')];
    await until(() => imgs.length && imgs.every(i => i.complete), 30000);
    check('figures shown', imgs.length >= 3 && imgs.every(i => i.naturalWidth > 500), imgs.map(i => i.naturalWidth).join(','));
    // the uploaded run must equal the built-in example run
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
    const vd = await json(await fetch(`api/viewdata?job=${job}&kind=overlay`));
    check('view data', Array.isArray(vd.chains) && vd.chains.length > 0);
    const sq = await json(await fetch('api/sequence', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ example: true }) }));
    check('sequences of the example', (sq.reference || '').length > 300 && sq.reference !== sq.case, sq.error || sq.case_name);
    // Reset asks first, and Cancel keeps everything (the browser's confirm() does not work in the window)
    document.querySelector('#resetAll').click();
    const asked = await until(() => document.querySelector('#ask').open, 3000);
    check('Reset asks first', asked, document.querySelector('#askText').textContent);
    if (asked) document.querySelector('#askNo').click();
    await sleep(500);
    const after = await json(await fetch('api/history'));
    check('Cancel keeps the runs', after.length === hist.length + 1, `${after.length} runs`);
    // a save that fails tells why in the page's own message
    await save({ url: 'runs/0000000000/none.jpeg', name: 'none.jpeg' });
    const told = document.querySelector('#ask').open;
    check('failed save shows a message', told && /no longer available/.test(document.querySelector('#askText').textContent), document.querySelector('#askText').textContent);
    if (told) document.querySelector('#askYes').click();
    await report({ version: v.version });
  }
  const start = () => run().catch(err => { check('no script error', false, String(err && err.stack || err)); return report({}); });
  if (document.readyState === 'complete') setTimeout(start, 500); else addEventListener('load', () => setTimeout(start, 500));
})();
