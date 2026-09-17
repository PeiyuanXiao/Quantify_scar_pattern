// R/null_model/explorer/explorer.js
// -----------------------------------------------------------------------------
// The page logic of gradient_explorer.html. Inlined into the page by
// R/null_model/27_gradient_explorer.R, together with the JSON it reads.
//
// It draws and formats; it derives nothing. Parameter values, their readings
// against the baseline, the simulation curves and the baseline bounds all
// arrive computed from R. The only arithmetic here is drawing geometry: an
// arrow's tip is its start plus a fixed display length along its direction.
// -----------------------------------------------------------------------------

(function () {
  'use strict';

  const DATA = JSON.parse(document.getElementById('explorer-data').textContent);
  const META = DATA.meta;
  const FAM = DATA.families;
  const PARAMS = META.params;
  const DEG_PARAMS = new Set(['CPI', 'PRA']);

  const PLOT_CONFIG = {
    displaylogo: false,
    responsive: true,
    modeBarButtonsToRemove: ['toImage', 'resetCameraLastSave3d', 'hoverClosest3d',
      'orbitRotation', 'tableRotation', 'zoom2d', 'pan2d', 'select2d', 'lasso2d',
      'zoomIn2d', 'zoomOut2d', 'autoScale2d', 'resetScale2d',
      'hoverClosestCartesian', 'hoverCompareCartesian', 'toggleSpikelines']
  };

  const READING = { above: 'Above ▲', below: 'Below ▼', within: 'Within' };

  const state = {
    fam: 0,
    step: 0,
    n: String(META.default_n),
    // each gradient opens on one of its sets at random
    sets: FAM.map(() => Math.floor(Math.random() * META.n_sets)),
    timer: null
  };

  const $ = (id) => document.getElementById(id);

  // ---- helpers ---------------------------------------------------------------

  function tokens() {
    const cs = getComputedStyle(document.documentElement);
    const g = (k) => cs.getPropertyValue(k).trim();
    return {
      surface: g('--surface'), ink: g('--ink'), ink2: g('--ink-2'), muted: g('--muted'),
      grid: g('--grid'), axis: g('--axis'), s1: g('--series-1'),
      s1wash: g('--series-1-wash'), s2: g('--series-2'), band: g('--band')
    };
  }

  function fmt(par, v) {
    if (v === null || v === undefined) return '–';
    return DEG_PARAMS.has(par) ? v.toFixed(1) + '°' : v.toFixed(3);
  }

  function hoverFmt(par) {
    return DEG_PARAMS.has(par) ? ':.1f}°' : ':.3f}';
  }

  // "P_gird" with a real subscript; everything else as text
  function appendParName(el, par) {
    if (par === 'P_gird') {
      el.appendChild(document.createTextNode('P'));
      const sub = document.createElement('sub');
      sub.textContent = 'gird';
      el.appendChild(sub);
    } else {
      el.appendChild(document.createTextNode(par));
    }
  }

  function parLabelPlotly(par) {
    return par === 'P_gird' ? 'P<sub>gird</sub>' : par;
  }

  function current() {
    const f = FAM[state.fam];
    const set = f.sets[state.sets[state.fam]];
    return { f: f, set: set, fr: set.frames[state.step] };
  }

  function scarIndices(set) {
    if (Number(state.n) === META.scars_per_model) {
      return Array.from({ length: META.scars_per_model }, (_, i) => i);
    }
    return set.subset;
  }

  const CIRCLE = (() => {
    const x = [], y = [], z = [];
    for (let i = 0; i <= 144; i++) {
      const t = 2 * Math.PI * i / 144;
      x.push(Math.cos(t)); y.push(Math.sin(t)); z.push(0);
    }
    return { x: x, y: y, z: z };
  })();

  // ---- 3D view ---------------------------------------------------------------

  function render3d(T, c, idx) {
    const L = META.arrow_len.plan;
    const S = c.fr.S, V = c.fr.V;
    const lx = [], ly = [], lz = [], px = [], py = [], pz = [];
    const cx = [], cy = [], cz = [], cu = [], cv = [], cw = [];
    idx.forEach((i) => {
      const sx = S[3 * i], sy = S[3 * i + 1], sz = S[3 * i + 2];
      const vx = V[3 * i], vy = V[3 * i + 1], vz = V[3 * i + 2];
      const tx = sx + L * vx, ty = sy + L * vy, tz = sz + L * vz;
      lx.push(sx, tx, null); ly.push(sy, ty, null); lz.push(sz, tz, null);
      px.push(sx); py.push(sy); pz.push(sz);
      cx.push(tx); cy.push(ty); cz.push(tz);
      cu.push(vx); cv.push(vy); cw.push(vz);
    });

    // the junction plane, a disc fanned from the centre
    const mx = [0], my = [0], mz = [0], mi = [], mj = [], mk = [];
    const R = 1.2, K = 72;
    for (let k = 0; k <= K; k++) {
      const t = 2 * Math.PI * k / K;
      mx.push(R * Math.cos(t)); my.push(R * Math.sin(t)); mz.push(0);
      if (k > 0) { mi.push(0); mj.push(k); mk.push(k + 1); }
    }

    const traces = [
      { type: 'mesh3d', x: mx, y: my, z: mz, i: mi, j: mj, k: mk,
        color: T.muted, opacity: 0.08, flatshading: true,
        lighting: { ambient: 1, diffuse: 0, specular: 0, fresnel: 0 },
        hoverinfo: 'skip' },
      { type: 'scatter3d', mode: 'lines', x: CIRCLE.x, y: CIRCLE.y, z: CIRCLE.z,
        line: { color: T.muted, width: 3 }, hoverinfo: 'skip' },
      { type: 'scatter3d', mode: 'lines', x: lx, y: ly, z: lz,
        line: { color: T.s1, width: 4 }, hoverinfo: 'skip' },
      { type: 'cone', x: cx, y: cy, z: cz, u: cu, v: cv, w: cw,
        anchor: 'tip', sizemode: 'absolute', sizeref: 0.5,
        colorscale: [[0, T.s1], [1, T.s1]], showscale: false,
        lighting: { ambient: 0.9, diffuse: 0.2, specular: 0 }, hoverinfo: 'skip' },
      { type: 'scatter3d', mode: 'markers', x: px, y: py, z: pz,
        marker: { size: 2.5, color: T.s1 }, hoverinfo: 'skip' }
    ];

    const axis = (r) => ({ range: r, visible: false, showspikes: false });
    const layout = {
      margin: { l: 0, r: 0, t: 0, b: 0 },
      paper_bgcolor: T.surface,
      showlegend: false,
      uirevision: 'keep-camera',
      scene: {
        xaxis: axis([-1.35, 1.35]), yaxis: axis([-1.35, 1.35]), zaxis: axis([-0.6, 0.6]),
        aspectmode: 'manual', aspectratio: { x: 1, y: 1, z: 0.45 },
        bgcolor: T.surface, dragmode: 'turntable',
        camera: { eye: { x: 0.64, y: -1.05, z: 0.78 } }
      }
    };
    Plotly.react('view3d', traces, layout, PLOT_CONFIG);
  }

  // ---- 2D view: plan, or a side section for the plunge gradient --------------

  function render2d(T, c, idx) {
    const side = c.f.view === 'side';
    const L = side ? META.arrow_len.side : META.arrow_len.plan;
    const S = c.fr.S, V = c.fr.V;
    const px = [], py = [], ann = [];
    idx.forEach((i) => {
      const sx = S[3 * i], sy = side ? S[3 * i + 2] : S[3 * i + 1];
      const vx = V[3 * i], vy = side ? V[3 * i + 2] : V[3 * i + 1];
      px.push(sx); py.push(sy);
      ann.push({
        x: sx + L * vx, y: sy + L * vy, ax: sx, ay: sy,
        xref: 'x', yref: 'y', axref: 'x', ayref: 'y',
        text: '', showarrow: true, arrowhead: 2, arrowsize: 1, arrowwidth: 1.6,
        arrowcolor: T.s1, standoff: 0, startstandoff: 0
      });
    });

    const traces = [];
    const shapes = [];
    if (side) {
      const ex = [], ey = [];
      for (let k = 0; k <= 144; k++) {
        const t = 2 * Math.PI * k / 144;
        ex.push(Math.cos(t)); ey.push(-0.42 + 0.42 * Math.sin(t));
      }
      traces.push({ type: 'scatter', mode: 'lines', x: ex, y: ey,
        line: { color: T.muted, width: 1.2 }, hoverinfo: 'skip' });
      shapes.push({ type: 'line', x0: -1.25, x1: 1.25, y0: 0, y1: 0,
        line: { color: T.muted, width: 1.2, dash: 'dash' } });
      ann.push({ x: 1.25, y: 0.05, text: 'junction plane', showarrow: false,
        xanchor: 'right', yanchor: 'bottom', font: { size: 11, color: T.muted } });
    } else {
      traces.push({ type: 'scatter', mode: 'lines', x: CIRCLE.x, y: CIRCLE.y,
        line: { color: T.muted, width: 1.2 }, hoverinfo: 'skip' });
    }
    traces.push({ type: 'scatter', mode: 'markers', x: px, y: py,
      marker: { size: 5, color: T.s1 }, hoverinfo: 'skip' });

    const ax = { visible: false, fixedrange: true, zeroline: false };
    const layout = {
      margin: { l: 4, r: 4, t: 4, b: 4 },
      paper_bgcolor: T.surface, plot_bgcolor: T.surface,
      showlegend: false, hovermode: false, dragmode: false,
      xaxis: Object.assign({ range: [-1.4, 1.4] }, ax),
      yaxis: Object.assign({ range: side ? [-0.95, 0.45] : [-1.4, 1.4],
        scaleanchor: 'x', scaleratio: 1 }, ax),
      annotations: ann, shapes: shapes
    };
    Plotly.react('view2d', traces, layout, Object.assign({}, PLOT_CONFIG, { displayModeBar: false }));
  }

  // ---- parameter table -------------------------------------------------------

  function renderTable(c) {
    const p = c.fr.params[state.n];
    const base = DATA.baseline[state.n];
    const body = $('paramRows');
    body.textContent = '';
    PARAMS.forEach((par) => {
      const tr = document.createElement('tr');
      if (par === c.f.target) tr.className = 'target';

      const name = document.createElement('td');
      appendParName(name, par);
      if (par === c.f.target) {
        const tag = document.createElement('span');
        tag.className = 'tag';
        tag.textContent = 'target';
        name.appendChild(tag);
      }

      const val = document.createElement('td');
      val.className = 'num';
      val.textContent = fmt(par, p.value[par]);

      const band = document.createElement('td');
      band.className = 'num';
      band.textContent = fmt(par, base[par].lower) + ' – ' + fmt(par, base[par].upper);

      const rd = document.createElement('td');
      rd.textContent = READING[p.reading[par]] || '–';

      tr.append(name, val, band, rd);
      body.appendChild(tr);
    });
    $('paramsSub').textContent = '· ' + state.n + ' scars';
  }

  // ---- curves along the gradient ---------------------------------------------

  function renderCurves(T, c) {
    const f = c.f;
    const curves = f.curves[state.n];
    const base = DATA.baseline[state.n];
    const p = c.fr.params[state.n];
    const xs = f.x_display;
    const xNow = xs[state.step];

    const width = $('curves').clientWidth || 900;
    const cols = width < 560 ? 2 : 3;
    const rows = Math.ceil(PARAMS.length / cols);

    const traces = [], shapes = [], annotations = [];
    const layout = {
      height: rows * 190 + 20,
      margin: { l: 44, r: 12, t: 26, b: 28 },
      paper_bgcolor: T.surface, plot_bgcolor: T.surface,
      showlegend: false, hovermode: 'x unified',
      hoverlabel: { bgcolor: T.surface, bordercolor: T.axis, font: { color: T.ink, size: 12 } },
      font: { family: 'system-ui, -apple-system, "Segoe UI", sans-serif', size: 11, color: T.muted },
      grid: { rows: rows, columns: cols, pattern: 'independent', xgap: 0.1, ygap: 0.32 }
    };

    PARAMS.forEach((par, i) => {
      const sfx = i === 0 ? '' : String(i + 1);
      const xa = 'x' + sfx, ya = 'y' + sfx;
      const cv = curves[par], b = base[par];
      const isTarget = par === f.target;
      const hf = hoverFmt(par);

      traces.push({ type: 'scatter', mode: 'lines', x: xs, y: cv.q25, xaxis: xa, yaxis: ya,
        line: { width: 0, color: T.s1 }, hoverinfo: 'skip' });
      traces.push({ type: 'scatter', mode: 'lines', x: xs, y: cv.q75, xaxis: xa, yaxis: ya,
        line: { width: 0, color: T.s1 }, fill: 'tonexty', fillcolor: T.s1wash, hoverinfo: 'skip' });
      traces.push({ type: 'scatter', mode: 'lines', x: xs, y: cv.median, xaxis: xa, yaxis: ya,
        line: { width: 2, color: T.s1, shape: 'linear' },
        customdata: xs.map((_, k) => [cv.q25[k], cv.q75[k]]),
        hovertemplate: 'median %{y' + hf + ' (IQR %{customdata[0]' + hf +
          ' – %{customdata[1]' + hf + ')<extra></extra>' });
      traces.push({ type: 'scatter', mode: 'markers', x: [xNow], y: [p.value[par]],
        xaxis: xa, yaxis: ya,
        marker: { size: 10, color: T.s2, line: { color: T.surface, width: 2 } },
        hovertemplate: 'these scars %{y' + hf + '<extra></extra>' });

      shapes.push({ type: 'rect', xref: xa + ' domain', yref: ya, x0: 0, x1: 1,
        y0: b.lower, y1: b.upper, fillcolor: T.band, line: { width: 0 }, layer: 'below' });
      shapes.push({ type: 'line', xref: xa, yref: ya + ' domain', x0: xNow, x1: xNow,
        y0: 0, y1: 1, line: { color: T.ink2, width: 1 }, layer: 'above' });

      annotations.push({
        xref: xa + ' domain', yref: ya + ' domain', x: 0, y: 1.03,
        xanchor: 'left', yanchor: 'bottom', showarrow: false, align: 'left',
        text: '<b>' + parLabelPlotly(par) + '</b>' + (isTarget ? '  · target' : ''),
        font: { size: 12, color: T.ink }
      });

      layout['xaxis' + sfx] = {
        autorange: f.reversed ? 'reversed' : true, fixedrange: true,
        showgrid: false, zeroline: false, showline: true, linecolor: T.axis,
        ticks: 'outside', tickcolor: T.axis, ticklen: 3, nticks: 6,
        tickfont: { color: T.muted, size: 10 }
      };
      layout['yaxis' + sfx] = {
        range: META.param_limits[par], fixedrange: true,
        gridcolor: T.grid, zeroline: false, showline: false, nticks: 4,
        tickfont: { color: T.muted, size: 10 }
      };
    });

    layout.shapes = shapes;
    layout.annotations = annotations;
    Plotly.react('curves', traces, layout, Object.assign({}, PLOT_CONFIG, { displayModeBar: false }));

    $('curvesSub').textContent = '· median and interquartile range of ' + META.draws_per_n +
      ' random draws of ' + state.n + ' scars at each position';
    $('curvesX').textContent = f.axis_label;
  }

  // ---- labels and controls ---------------------------------------------------

  function renderLabels(c) {
    const f = c.f;
    $('stepText').textContent = f.step_text[state.step];
    const pos = document.createElement('span');
    pos.className = 'pos';
    pos.textContent = '  · position ' + (state.step + 1) + ' of ' + META.n_positions;
    $('stepText').appendChild(pos);
    $('fromLabel').textContent = f.from;
    $('toLabel').textContent = f.to;
    $('step').value = state.step;
    $('setInfo').textContent = 'Set ' + (state.sets[state.fam] + 1) + ' of ' + META.n_sets +
      ' · seed ' + c.set.seed;

    const title = $('view2dTitle');
    title.textContent = f.view === 'side' ? 'Side view ' : 'Plan view ';
    const hint = document.createElement('span');
    hint.textContent = f.view === 'side'
      ? '· section through the core, looking along y'
      : '· looking down the junction-plane normal';
    title.appendChild(hint);

    document.querySelectorAll('.tab').forEach((b, i) => {
      b.setAttribute('aria-selected', String(i === state.fam));
      b.tabIndex = i === state.fam ? 0 : -1;
    });
    document.querySelectorAll('#nButtons button').forEach((b) => {
      b.setAttribute('aria-pressed', String(b.dataset.n === state.n));
    });
  }

  function draw() {
    const T = tokens();
    const c = current();
    const idx = scarIndices(c.set);
    renderLabels(c);
    render3d(T, c, idx);
    render2d(T, c, idx);
    renderTable(c);
    renderCurves(T, c);
  }

  // one redraw per frame while dragging; a hidden page gets no animation frames,
  // so it falls back to a timer rather than never drawing
  let frameRequested = false;
  function render() {
    if (frameRequested) return;
    frameRequested = true;
    const run = () => { frameRequested = false; draw(); };
    if (document.hidden) setTimeout(run, 0); else requestAnimationFrame(run);
  }

  function stop() {
    if (state.timer) clearInterval(state.timer);
    state.timer = null;
    $('play').innerHTML = '&#9654;';
    $('play').setAttribute('aria-label', 'Play');
  }

  function play() {
    if (state.step >= META.n_positions - 1) state.step = 0;
    $('play').innerHTML = '&#10074;&#10074;';
    $('play').setAttribute('aria-label', 'Pause');
    render();
    state.timer = setInterval(() => {
      if (state.step >= META.n_positions - 1) { stop(); return; }
      state.step += 1;
      render();
    }, 450);
  }

  function selectFamily(i) {
    stop();
    state.fam = i;
    state.step = 0;
    render();
  }

  function buildControls() {
    const tabs = $('tabs');
    FAM.forEach((f, i) => {
      const b = document.createElement('button');
      b.type = 'button';
      b.className = 'tab';
      b.id = 'tab-' + f.id;
      b.setAttribute('role', 'tab');
      b.appendChild(document.createTextNode(f.label));
      const small = document.createElement('small');
      small.appendChild(document.createTextNode('target: '));
      appendParName(small, f.target);
      b.appendChild(small);
      b.addEventListener('click', () => selectFamily(i));
      tabs.appendChild(b);
    });
    tabs.addEventListener('keydown', (e) => {
      if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return;
      e.preventDefault();
      const next = (state.fam + (e.key === 'ArrowRight' ? 1 : FAM.length - 1)) % FAM.length;
      selectFamily(next);
      document.querySelectorAll('.tab')[next].focus();
    });

    const slider = $('step');
    slider.max = META.n_positions - 1;
    slider.addEventListener('input', () => {
      stop();
      state.step = Number(slider.value);
      render();
    });

    $('play').addEventListener('click', () => (state.timer ? stop() : play()));

    const nWrap = $('nButtons');
    META.n_options.forEach((n) => {
      const b = document.createElement('button');
      b.type = 'button';
      b.dataset.n = String(n);
      b.textContent = String(n);
      b.addEventListener('click', () => { state.n = String(n); render(); });
      nWrap.appendChild(b);
    });

    $('newSet').addEventListener('click', () => {
      let k = state.sets[state.fam];
      if (META.n_sets > 1) {
        while (k === state.sets[state.fam]) k = Math.floor(Math.random() * META.n_sets);
      }
      state.sets[state.fam] = k;
      render();
    });

    $('generated').textContent = 'Generated ' + META.generated + ' · ' +
      META.scars_per_model + ' scars per model · simulation: ' +
      META.models_per_position + ' models per position, ' + META.draws_per_n +
      ' draws per scar count.';
  }

  // redraw with the other palette when the theme changes
  const dark = window.matchMedia('(prefers-color-scheme: dark)');
  if (dark.addEventListener) dark.addEventListener('change', render);
  new MutationObserver(render).observe(document.documentElement,
    { attributes: true, attributeFilter: ['data-theme'] });

  // the curve grid reflows between three and two columns
  let resizeTimer = null;
  window.addEventListener('resize', () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(render, 150);
  });

  buildControls();
  render();
})();
