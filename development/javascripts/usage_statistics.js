// Usage statistics page (doc_usage_statistics.md): live charts populated from the telemetry database.
// Loaded on every page via extra_javascript; does nothing on pages without the #telem-charts container.
// Chart.js and supabase-js are loaded by <script src> tags on that page only.
(function () {
  if (!document.getElementById('telem-charts')) return;

  const URL = 'https://lruelxwhkjibezkgipme.supabase.co';
  const KEY = 'sb_publishable_p18tafIOjIJuGwXb4szLSg_84vF3FL2';
  const PAL = ['#6366f1','#22d3ee','#f59e0b','#10b981','#f43f5e','#a855f7','#14b8a6','#fb923c','#84cc16','#e879f9'];

  // Build category and code month of each version string, generated with git by
  // tests/docs/gen_usage_versions.py (usage_versions.js, loaded before this file):
  // "category|YYYY-MM". Categories follow semantic-versioning practice: a release
  // (vX.Y.Z, the tag commit), its fixes on main (vX.Y.Z + fixes), a pre-release
  // (a build before a release that contains it), or development towards the next
  // release (vN.N.N development). The string alone can mislead: git describe names
  // the newest tag the client's clone knows, older clients sent bare hashes, and the
  // VERSION file read v0.6.1 on development until 23 Nov 2026.
  const VMAP = window.PRESTUS_USAGE_VERSIONS || {};
  const VMETA = window.PRESTUS_USAGE_VERSIONS_META || {};

  // The version as sent, last line only (some clients prefixed shell error text).
  function cleanVer(row) {
    const lines = (row.prestus_ver || '').split('\n').map(l => l.trim()).filter(Boolean);
    return lines.length ? lines[lines.length - 1] : '';
  }

  // [category, code month]: from the generated map; strings newer than the map are
  // categorised from the string (no code month): 'vX.Y.Z-dev' is development, a plain
  // tag is unverified (release and development builds both sent it), and a describe
  // string after the latest release is a fix on main if it is no further from the tag
  // than main is, else development.
  function releaseOf(row) {
    const v = cleanVer(row);
    if (VMAP[v]) return VMAP[v].split('|');
    let m = v.match(/^(v\d+\.\d+\.\d+)-dev(?:-\d+)?(?:-g[0-9a-f]+)?$/);   // VERSION-<n>-g<hash> on development
    if (m) return [m[1] + ' development', ''];
    m = v.match(/^(v\d+\.\d+\.\d+)-rc\d+(?:-\d+-g[0-9a-f]+)?$/);         // a release candidate, or after one
    if (m) return [m[1] + ' pre-release', ''];
    if (/^v\d+\.\d+\.\d+$/.test(v)) return [v + ', unverified (no git)', ''];
    m = v.match(/^(v\d+\.\d+\.\d+)-(\d+)-g[0-9a-f]+$/);
    if (m && m[1] === VMETA.latest) {
      if (VMETA.main_after_latest != null && +m[2] <= VMETA.main_after_latest) return [m[1] + ' + fixes', ''];
      if (VMETA.next) return [VMETA.next + ' development', ''];
    }
    return ['unresolved', ''];
  }

  // Order: by version, then pre-release < development < release < unverified < fixes.
  const RANK = { 'pre-release': 0, 'development': 0.5, '': 1, 'unverified (no git)': 1.5, '+ fixes': 2, '+ unreleased branch': 3 };
  function catKey(c) {
    const m = c.match(/^v(\d+)\.(\d+)\.(\d+)/);
    if (!m) return [999, 0, 0, 9];
    const rest = c.slice(m[0].length).replace(/^[ ,]+/, '');
    return [+m[1], +m[2], +m[3], RANK[rest] ?? 5];
  }
  const cmpCat = (a, b) => { const x = catKey(a), y = catKey(b); for (let i = 0; i < 4; i++) if (x[i] !== y[i]) return x[i] - y[i]; return 0; };
  const isBuild = c => /^v\d+\.\d+\.\d+/.test(c);

  // Valid values of the category charts (track_usage.m, KNOWN_VALUES; pipeline
  // modes as in doc_telemetry.md). A chart counts only runs with a valid value:
  // left out are config typos (sent as typed by older clients, as 'other' from
  // telemetry_schema 4; all such runs failed at the start) and runs from
  // clients that did not send the field yet (pipeline_mode before 18 May 2026).
  const KNOWN = {
    sim_platform:  ['matlab', 'slurm', 'qsub', 'auto'],
    code_type:     ['matlab_cpu', 'matlab_gpu', 'cpp_cpu', 'cpp_gpu', 'cpp_mlx'],
    pipeline_mode: ['single', 'async', 'multi_isppa', 'sequential'],
  };
  function countKnown(rows, field) {
    const c = countBy(rows.filter(r => KNOWN[field].includes(r[field])), r => r[field]);
    const keys = KNOWN[field].filter(k => c[k]);       // fixed order across windows
    return [keys, keys.map(k => c[k])];
  }

  function classifyMedium(row) {
    const med = row.medium || 'unknown';
    if (med === 'layered' && row.pct_enabled) return 'layered + pCT';
    return med;
  }

  function fg()   { return getComputedStyle(document.body).getPropertyValue('--md-default-fg-color')         || '#333'; }
  function fgL()  { return getComputedStyle(document.body).getPropertyValue('--md-default-fg-color--light')  || '#999'; }
  function gridC(){ return getComputedStyle(document.body).getPropertyValue('--md-default-fg-color--lightest')|| '#e0e0e0'; }

  // Rows are monthly totals: each carries its event count in n.
  function countBy(arr, fn) {
    return arr.reduce((a, r) => { const v = fn(r); a[v] = (a[v]||0) + r.n; return a; }, {});
  }

  // All rows of a view, 1000 per request (the API's row cap), in row_id order.
  async function fetchAll(client, view) {
    const rows = [], page = 1000;
    for (let from = 0; ; from += page) {
      const { data, error } = await client.from(view).select('*')
        .order('row_id').range(from, from + page - 1);
      if (error) return { data: null, error };
      rows.push(...data);
      if (data.length < page) return { data: rows, error: null };
    }
  }

  function doughnutChart(id, labels, data) {
    new Chart(document.getElementById(id), {
      type: 'doughnut',
      data: { labels, datasets: [{ data, backgroundColor: PAL.slice(0, labels.length), borderWidth: 2 }] },
      options: { plugins: { legend: { position: 'right', labels: { color: fg(), boxWidth: 12, font: { size: 11 } } } }, cutout: '60%' }
    });
  }

  async function init() {
    const client = supabase.createClient(URL, KEY);

    // Monthly totals (public.usage_summary) and the installs lower bound
    // (public.usage_installs); the page never reads individual events.
    // Weekly totals (public.usage_weekly) feed only the timeline's weeks option;
    // without that view the option is disabled and the rest of the page works.
    const [{ data: rawData, error: e1 }, { data: inst, error: e2 }, { data: weekData, error: e3 }] = await Promise.all([
      fetchAll(client, 'usage_summary'),
      client.from('usage_installs').select('installs_min'),
      fetchAll(client, 'usage_weekly'),
    ]);
    const error = e1 || e2;

    document.getElementById('telem-loading').style.display = 'none';

    if (error) {
      const el = document.getElementById('telem-error');
      el.textContent = 'Could not load telemetry data: ' + error.message;
      el.style.display = 'block';
      return;
    }

    // run_type is absent on events sent before this field existed, and
    // defaults to 'deployment' server-side (see doc_telemetry.md); treat a
    // missing value here the same way so old and new rows agree.
    const runType = r => r.run_type ?? 'deployment';

    // Window: the current month and the two before it (UTC; the view holds
    // monthly totals, so a window starts on the 1st), or all time when the
    // tickbox is set. Every card and chart redraws on a change.
    const now       = new Date();
    const start     = new Date(Date.UTC(now.getUTCFullYear(), now.getUTCMonth() - 2, 1));
    const since     = start.toISOString().slice(0, 7);
    const sinceText = '1 ' + start.toLocaleString('en-GB', { month: 'short', year: 'numeric', timeZone: 'UTC' });
    const allTimeBox = document.getElementById('telem-alltime');
    document.getElementById('telem-window').style.display = 'flex';

    // One colour per medium across every selection, so a medium keeps its colour.
    const srOrder   = ['water', 'phantom', 'layered', 'layered + pCT'];
    const srAll     = [...new Set(rawData.map(classifyMedium))];
    const srMedia   = [...srOrder.filter(m => srAll.includes(m)), ...srAll.filter(m => !srOrder.includes(m))];
    const srColour  = m => PAL[srMedia.indexOf(m) % PAL.length];

    // ── Timeline: the last 12 months by default (all time with the tickbox),
    //    in months or weeks; every month or week of the span gets a bar, so
    //    gaps (no events received) stay visible.
    const tlUnit  = document.getElementById('tc-tl-unit');
    const tlNoSplit = document.getElementById('tc-tl-nosplit');
    const tlCodebar = document.getElementById('tc-tl-codebar');
    const tlStart = new Date(Date.UTC(now.getUTCFullYear(), now.getUTCMonth() - 11, 1));
    if (e3) {
      tlUnit.querySelector('option[value="week"]').disabled = true;
      tlUnit.title = 'Weekly totals are not available';
    }
    const isoDay = d => d.toISOString().slice(0, 10);
    function monthSpan(first) {
      const out = [];
      for (let d = new Date(Date.UTC(+first.slice(0, 4), +first.slice(5, 7) - 1, 1));
           d <= now; d = new Date(Date.UTC(d.getUTCFullYear(), d.getUTCMonth() + 1, 1))) {
        out.push(d.toISOString().slice(0, 7));
      }
      return out;
    }
    function weekSpan(first) {
      const out = [];
      for (let d = new Date(first + 'T00:00:00Z'); d <= now; d = new Date(d.getTime() + 7 * 864e5)) {
        out.push(isoDay(d));
      }
      return out;
    }
    function drawTimeline() {
      const allTime = allTimeBox.checked;
      const weekly  = tlUnit.value === 'week' && !e3;
      const key     = weekly ? 'week' : 'month';
      const rows    = (weekly ? weekData : rawData).filter(r => runType(r) === 'deployment' && r[key]);
      let first;
      if (allTime) {
        first = rows.map(r => r[key]).sort()[0] || (weekly ? isoDay(tlStart) : isoDay(tlStart).slice(0, 7));
      } else if (weekly) {
        const d = new Date(tlStart.getTime() - ((tlStart.getUTCDay() + 6) % 7) * 864e5);   // its Monday
        first = isoDay(d);
      } else {
        first = isoDay(tlStart).slice(0, 7);
      }
      const labels = weekly ? weekSpan(first) : monthSpan(first);
      const shown  = rows.filter(r => r[key] >= labels[0]);
      // Release lines in version order; the newest line with code dates is split by
      // the month of its code (an ordered ramp, older code lighter).
      const rel     = r => releaseOf(r)[0];
      const rels    = [...new Set(shown.map(rel))].filter(isBuild).sort(cmpCat);
      // "Group by build only" (tickbox) keeps the development line in one piece.
      const split   = tlNoSplit.checked ? undefined
        : [...rels].reverse().find(t => t.endsWith(' development') && shown.some(r => rel(r) === t && releaseOf(r)[1]));
      const monthTxt = ym => new Date(ym + '-01T00:00:00Z').toLocaleString('en-GB', { month: 'short', year: 'numeric', timeZone: 'UTC' });
      const cat = r => {
        const [t, cm] = releaseOf(r);
        if (t !== split) return isBuild(t) ? t : 'unknown';
        return cm ? `${t}, code ${monthTxt(cm)}` : `${t}, code date unknown`;
      };
      const codeMonths = [...new Set(shown.filter(r => rel(r) === split).map(r => releaseOf(r)[1]).filter(Boolean))].sort();
      const subCats = codeMonths.map(cm => `${split}, code ${monthTxt(cm)}`);
      const versions = [];
      rels.forEach(t => {
        if (t !== split) { versions.push(t); return; }
        versions.push(...subCats);
        if (shown.some(r => cat(r) === `${t}, code date unknown`)) versions.push(`${t}, code date unknown`);
      });
      if (shown.some(r => cat(r) === 'unknown')) versions.push('unknown');
      const RAMP  = ['#c7d2fe', '#a5b4fc', '#818cf8', '#6366f1', '#4f46e5', '#4338ca', '#3730a3', '#312e81'];
      const OTHERS = PAL.slice(1);                           // PAL[0] is the ramp's hue
      let k = 0;
      const colour = {};
      versions.forEach(v => {
        const si = subCats.indexOf(v);
        if (si >= 0) colour[v] = RAMP[Math.round(si * (RAMP.length - 1) / Math.max(subCats.length - 1, 1))];
        else if (v === 'unknown' || v.endsWith('code date unknown') || v.endsWith('(no git)')) colour[v] = '#9e9e9e';
        else colour[v] = OTHERS[k++ % OTHERS.length];
      });
      const count = {};
      shown.forEach(r => {
        const k2 = r[key] + '|' + cat(r);
        count[k2] = (count[k2] || 0) + r.n;
      });
      document.getElementById('tc-tl-label').textContent = allTime
        ? 'All time' : 'Last 12 months (since 1 ' + tlStart.toLocaleString('en-GB', { month: 'short', year: 'numeric', timeZone: 'UTC' }) + ')';
      const canvas = document.getElementById('tc-timeline');
      Chart.getChart(canvas)?.destroy();
      new Chart(canvas, {
        type: 'bar',
        data: {
          labels,
          datasets: versions.map(ver => ({
            label: ver,
            data: labels.map(m => count[m + '|' + ver] || 0),
            backgroundColor: colour[ver],
            borderRadius: 2,
            borderSkipped: false,
          }))
        },
        options: {
          plugins: {
            legend: {
              position: 'bottom',                             // in version order; long labels fit
              // code months are shown by the colour bar below the chart, not as legend entries
              labels: { color: fg(), boxWidth: 10, font: { size: 11 }, filter: item => !subCats.includes(item.text) }
            },
            tooltip: { callbacks: { title: items => (weekly ? 'Week of ' : '') + items[0].label } }
          },
          scales: {
            x: { stacked: true, ticks: { color: fgL(), maxRotation: 45, autoSkip: true, font: { size: 10 } }, grid: { display: false } },
            y: { stacked: true, ticks: { color: fgL() }, grid: { color: gridC() }, beginAtZero: true }
          }
        }
      });
      // discrete colour bar of the development line's code months (empty when not split)
      tlCodebar.innerHTML = subCats.length ? `<span class="telem-note">${split}, code date:</span>` + subCats.map(c =>
        `<span class="telem-codebar-cell"><span class="telem-codebar-swatch" style="background:${colour[c]}"></span>${c.split('code ')[1]}</span>`).join('') : '';
    }
    tlUnit.addEventListener('change', drawTimeline);
    tlNoSplit.addEventListener('change', drawTimeline);

    function render() {
      const allTime = allTimeBox.checked;
      document.getElementById('telem-window-label').textContent = allTime
        ? 'All time' : `Last three months (since ${sinceText})`;
      const windowRows = allTime ? rawData : rawData.filter(r => (r.month || '') >= since);
      document.querySelectorAll('#telem-charts canvas').forEach(c => Chart.getChart(c)?.destroy());

      // All charts/stats below are deployment-only so technical/CI runs
      // (run_all_tests, tagged 'technical') don't skew real usage stats; only
      // the success-rate chart offers technical runs, through its selector.
      const data = windowRows.filter(r => runType(r) === 'deployment');

      // ── Stat cards ─────────────────────────────────────────────────
      const total     = data.reduce((a, r) => a + r.n, 0);
      const layeredRuns = data.filter(r => classifyMedium(r).startsWith('layered'));
      const sumN = rows => rows.reduce((a, r) => a + r.n, 0);
      const layeredSucc = layeredRuns.filter(r => r.status === 'success');
      const successPct  = sumN(layeredRuns) ? Math.round(sumN(layeredSucc) / sumN(layeredRuns) * 100) + '%' : '—';
      const installs  = inst?.[0]?.installs_min ?? '—';
      // distinct PRESTUS builds: cleaned version strings with a known build category
      const versions  = new Set(data.filter(r => isBuild(releaseOf(r)[0])).map(cleanVer)).size;

      const statsEl = document.getElementById('telem-stats');
      statsEl.innerHTML = '';
      statsEl.style.display = 'grid';
      [
        ['Finished runs',  total],
        ['Success rate (layered)', successPct],
        ['Versions',       versions],
        ['Installs (at least, all time)', installs],
      ].forEach(([label, val]) => {
        statsEl.insertAdjacentHTML('beforeend',
          `<div class="telem-stat"><div class="tv">${val}</div><div class="tl">${label}</div></div>`);
      });

      document.getElementById('telem-charts').style.display = 'grid';

      // ── Simulations over time, stacked by tag family ───────────────
      drawTimeline();

      // ── Execution platform ─────────────────────────────────────────
      doughnutChart('tc-platform', ...countKnown(data, 'sim_platform'));

      // ── Execution backend (code_type) ──────────────────────────────
      doughnutChart('tc-codetype', ...countKnown(data, 'code_type'));

      // ── Pipeline mode ──────────────────────────────────────────────
      doughnutChart('tc-pipemode', ...countKnown(data, 'pipeline_mode'));

      // ── Simulation medium (layered+pCT as its own category) ────────
      const mc = countBy(data, classifyMedium);
      doughnutChart('tc-medium', Object.keys(mc), Object.values(mc));

      // ── Mean run duration by medium (runs that report a duration) ─
      const durByMedium = {};
      data.filter(r => r.n_duration > 0).forEach(r => {
        const med = classifyMedium(r);
        if (!durByMedium[med]) durByMedium[med] = { sum: 0, n: 0 };
        durByMedium[med].sum += r.duration_s_sum / 60;
        durByMedium[med].n   += r.n_duration;
      });
      const durOrder  = ['water', 'phantom', 'layered', 'layered + pCT'];
      const durLabels = [...durOrder.filter(m => durByMedium[m]),
                         ...Object.keys(durByMedium).filter(m => !durOrder.includes(m))];
      const durMeans  = durLabels.map(m => {
        return +(durByMedium[m].sum / durByMedium[m].n).toFixed(1);
      });
      new Chart(document.getElementById('tc-duration'), {
        type: 'bar',
        data: {
          labels: durLabels,
          datasets: [{
            data: durMeans,
            backgroundColor: durLabels.map((_, i) => PAL[i % PAL.length]),
            borderRadius: 4,
            borderSkipped: false,
          }]
        },
        options: {
          plugins: { legend: { display: false } },
          scales: {
            x: { ticks: { color: fgL(), font: { size: 11 } }, grid: { display: false } },
            y: { ticks: { color: fgL(), callback: v => v + ' min' }, grid: { color: gridC() }, beginAtZero: true }
          }
        }
      });
      // ── Success rate by medium, per run type and period ────────────
      // Rows are monthly totals, so "last month" is the previous calendar month
      // plus the current month to date (UTC); the option label names the start.
      const srChart = new Chart(document.getElementById('tc-success-rate'), {
        type: 'bar',
        data: { labels: [], datasets: [{ data: [], totals: [], backgroundColor: [], borderRadius: 4, borderSkipped: false }] },
        options: {
          plugins: {
            legend: { display: false },
            tooltip: { callbacks: { label: c => `${c.parsed.y}% of ${c.dataset.totals[c.dataIndex]} runs` } }
          },
          scales: {
            x: { ticks: { color: fgL(), font: { size: 11 } }, grid: { display: false } },
            y: { min: 0, max: 100, ticks: { color: fgL(), callback: v => v + '%' }, grid: { color: gridC() } }
          }
        }
      });

      const srType   = document.getElementById('tc-sr-runtype');
      function renderSuccessRate() {
        const rows = windowRows.filter(r => runType(r) === srType.value);
        const sr = {};
        rows.forEach(r => {
          const med = classifyMedium(r);
          if (!sr[med]) sr[med] = { ok: 0, total: 0 };
          sr[med].total += r.n;
          if (r.status === 'success') sr[med].ok += r.n;
        });
        const labels = srMedia.filter(m => sr[m]?.total > 0);
        const ds = srChart.data.datasets[0];
        srChart.data.labels = labels;
        ds.data            = labels.map(m => +(sr[m].ok / sr[m].total * 100).toFixed(1));
        ds.totals          = labels.map(m => sr[m].total);
        ds.backgroundColor = labels.map(srColour);
        srChart.update();
        document.getElementById('tc-sr-empty').style.display = labels.length ? 'none' : 'block';
      }
      srType.onchange = renderSuccessRate;   // replaced on each render
      renderSuccessRate();
    }

    allTimeBox.addEventListener('change', render);
    render();
  }

  if (typeof Chart !== 'undefined' && typeof supabase !== 'undefined') {
    init();
  } else {
    window.addEventListener('load', init);
  }
})();
