/* specforge for 4MOST: the reduction step by step.
 *
 * Every value and image comes from data/*.json and img/*.png (scripts/build_showcase.py).
 * Each section has a sticky figure and text steps. When a step reaches the reading line,
 * the figure of its section goes to the state of that step. A state depends only on the
 * step number, so a jump over several steps gives the same figure as a slow scroll.
 * Images are 8-bit gray PNGs; the page colors them with the theme ramps.
 */
(function () {
  'use strict';

  const FILES = ['meta', 's01', 's02', 's03', 's04', 's05', 's06', 's07', 's08', 's09', 's10', 's11', 's12'];
  const D = {};
  const motion = window.matchMedia('(prefers-reduced-motion: reduce)');
  const DUR = () => (motion.matches ? 0 : 850);
  let C = {};
  let uidCount = 0;
  const uid = (p) => `${p}-${++uidCount}`;

  // ------------------------------------------------------------------ theme
  function readColors() {
    const s = getComputedStyle(document.documentElement);
    const v = (n) => s.getPropertyValue(n).trim();
    C = {
      ink: v('--ink'), ink2: v('--ink-2'), muted: v('--muted'), grid: v('--grid'), axis: v('--axis'),
      surface: v('--surface'), obj: v('--obj'), sky: v('--sky'), simcal: v('--simcal'), unused: v('--unused'),
      model: v('--model'), mark: v('--mark'), hl: v('--hl'), ov: v('--ov'), good: v('--good'),
      imgBg: v('--img-bg'), seqLo: v('--seq-lo'), seqHi: v('--seq-hi'), divNeg: v('--div-neg'),
      divMid: v('--div-mid'), divPos: v('--div-pos'), cond: v('--cond'), bad: v('--bad'),
    };
    C.key = C.ov;
    C.type = { OBJECT: C.obj, SKY: C.sky, SIMCAL: C.simcal, UNUSED: C.unused, NONE: C.grid,
      OB: C.obj, SK: C.sky, SI: C.simcal, UN: C.unused };
    C.arm = { blue: v('--armb'), green: v('--armg'), red: v('--armr') };
    C.spec = { LRA: v('--lra'), LRB: v('--lrb'), HR: v('--hrs') };
    C.state = { met: C.good, 'met with a condition': C.cond, 'not met': C.bad, 'not measured': C.muted };
  }
  const TYPE_LABEL = { OBJECT: 'target', SKY: 'sky', SIMCAL: 'calibration fiber', UNUSED: 'no target',
    NONE: 'no trace' };
  const SPEC_LABEL = { LRA: 'LRS-A', LRB: 'LRS-B', HR: 'HRS' };

  // ------------------------------------------------------------------ images
  const rawImages = new Map();
  const tinted = new Map();
  function loadImage(src) {
    if (!rawImages.has(src)) {
      rawImages.set(src, new Promise((resolve, reject) => {
        const im = new Image();
        im.onload = () => resolve(im);
        im.onerror = reject;
        im.src = src;
      }));
    }
    return rawImages.get(src);
  }
  // Color maps of the detector images: counts (inferno), errors (cividis), the scattered-light model (viridis),
  // and flagged pixels (the overlay color, transparent elsewhere).
  const RAMPS = { inferno: d3.interpolateInferno, cividis: d3.interpolateCividis, viridis: d3.interpolateViridis };
  function lut(ramp) {
    const out = new Uint8ClampedArray(256 * 4);
    for (let v = 0; v < 256; v++) {
      const c = d3.rgb(ramp === 'mask' ? C.ov : RAMPS[ramp](v / 255));
      out[4 * v] = c.r; out[4 * v + 1] = c.g; out[4 * v + 2] = c.b;
      out[4 * v + 3] = ramp === 'mask' ? (v > 127 ? 255 : 0) : 255;
    }
    return out;
  }
  function tint(src, ramp) {
    const key = `${src}|${ramp}|${C.key}`;
    if (!tinted.has(key)) {
      tinted.set(key, loadImage(src).then((im) => {
        const cv = document.createElement('canvas');
        cv.width = im.naturalWidth; cv.height = im.naturalHeight;
        const ctx = cv.getContext('2d', { willReadFrequently: true });
        ctx.drawImage(im, 0, 0);
        const px = ctx.getImageData(0, 0, cv.width, cv.height);
        const t = lut(ramp);
        const a = px.data;
        for (let i = 0; i < a.length; i += 4) {
          const o = a[i] * 4;
          a[i] = t[o]; a[i + 1] = t[o + 1]; a[i + 2] = t[o + 2]; a[i + 3] = t[o + 3];
        }
        ctx.putImageData(px, 0, 0);
        return new Promise((resolve) => cv.toBlob((b) => resolve(URL.createObjectURL(b))));
      }));
    }
    return tinted.get(key);
  }
  function setImage(sel, src, ramp) {
    sel.attr('data-src', src);
    tint(src, ramp).then((url) => { if (sel.attr('data-src') === src) sel.attr('href', url); });
    return sel;
  }

  // ------------------------------------------------------------------ text values
  // The text values of a data file are in its key t; an optional part of a file has its own key t.
  function value(path) {
    const [file, key] = path.split('.');
    const d = D[file];
    if (!d) return null;
    const t = [d.t].concat(Object.values(d).map((p) => p && p.t)).find((q) => q && typeof q === 'object' && key in q);
    return t ? t[key] : null;
  }
  function fillText() {
    // An element with data-if stays only if its value is not empty; data-ifnot is the reverse.
    document.querySelectorAll('[data-if], [data-ifnot]').forEach((el) => {
      const on = el.hasAttribute('data-if');
      const v = value(el.getAttribute(on ? 'data-if' : 'data-ifnot'));
      const has = v !== null && v !== '' && v !== '0';
      if (has !== on) el.remove();
    });
    const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
    const nodes = [];
    while (walker.nextNode()) nodes.push(walker.currentNode);
    nodes.forEach((n) => {
      if (n.parentElement.closest('script, style')) return;
      if (!/\{\w+\.\w+\}/.test(n.nodeValue)) return;
      n.nodeValue = n.nodeValue.replace(/\{(\w+)\.(\w+)\}/g, (m, f, k) => {
        const v = value(`${f}.${k}`);
        if (v === null) return m;
        const s = String(v);
        return /^-0(?:\.0+)?$/.test(s) ? s.slice(1) : s.replace(/^-/, '−');
      });
    });
  }

  // ------------------------------------------------------------------ tooltip
  const tipEl = document.querySelector('.tooltip');
  function tipShow(ev, rows) {
    tipEl.replaceChildren();
    rows.forEach(([v, label]) => {
      const div = document.createElement('div');
      const b = document.createElement('b');
      b.textContent = v;
      div.append(b, document.createTextNode(label ? ` ${label}` : ''));
      tipEl.append(div);
    });
    const r = tipEl.getBoundingClientRect();
    let x = ev.clientX + 14;
    let y = ev.clientY + 14;
    if (x + r.width > window.innerWidth - 8) x = ev.clientX - r.width - 14;
    if (y + r.height > window.innerHeight - 8) y = ev.clientY - r.height - 14;
    tipEl.style.left = `${Math.max(8, x)}px`;
    tipEl.style.top = `${Math.max(8, y)}px`;
    tipEl.style.opacity = 1;
  }
  function tipHide() { tipEl.style.opacity = 0; }
  function hover(sel, rows) {
    sel.on('pointerenter pointermove', (ev, d) => tipShow(ev, rows(d))).on('pointerleave', tipHide);
  }

  // ------------------------------------------------------------------ chart helpers
  const fmt = {
    int: d3.format(','), f1: d3.format('.1f'), f2: d3.format('.2f'), f3: d3.format('.3f'),
    pm: (v, d) => {
      const a = Math.abs(v).toFixed(d);
      return Number(a) === 0 ? a : (v >= 0 ? '+' : '−') + a;
    },
  };
  const minus = (s) => String(s).replace(/-/g, '−');
  const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶',
    7: '⁷', 8: '⁸', 9: '⁹' };
  // Tick label of a log axis: 1, 10, 10², ... and 10⁻¹, 10⁻², ...; no label between the powers of ten.
  const powerOfTen = (v) => {
    const e = Math.round(Math.log10(v));
    if (Math.abs(Math.log10(v) - e) > 1e-6) return '';
    return e === 0 ? '1' : (e === 1 ? '10' : `10${String(e).split('').map((c) => SUP[c]).join('')}`);
  };
  function axisBottom(g, x, y0, ticks, format) {
    const a = d3.axisBottom(x).ticks(ticks).tickSizeOuter(0).tickSize(4).tickPadding(8);
    if (format) a.tickFormat(format);
    return g.append('g').attr('class', 'axis').attr('transform', `translate(0,${y0})`).call(a)
      .call((s) => s.selectAll('text').text(function () { return minus(this.textContent); }));
  }
  function axisLeft(g, y, x0, ticks, format) {
    const a = d3.axisLeft(y).ticks(ticks).tickSizeOuter(0).tickSize(4).tickPadding(6);
    if (format) a.tickFormat(format);
    return g.append('g').attr('class', 'axis').attr('transform', `translate(${x0},0)`).call(a)
      .call((s) => s.selectAll('text').text(function () { return minus(this.textContent); }));
  }
  function gridY(g, y, x0, x1, ticks) {
    return g.append('g').attr('class', 'grid').selectAll('line').data(y.ticks(ticks)).join('line')
      .attr('x1', x0).attr('x2', x1).attr('y1', (d) => y(d)).attr('y2', (d) => y(d));
  }
  function text(g, x, y, str, opt = {}) {
    return g.append('text').attr('x', x).attr('y', y).attr('class', opt.cls || 'axis-label')
      .attr('text-anchor', opt.anchor || 'start').attr('dominant-baseline', opt.base || 'auto')
      .attr('transform', opt.rotate ? `rotate(-90,${x},${y})` : null).text(str);
  }
  // breaks a text into lines no wider than maxW; returns the number of lines
  function wrap(t, maxW, lh = 18) {
    const words = t.text().split(' ');
    const x = t.attr('x');
    t.text(null);
    let line = [];
    let span = t.append('tspan').attr('x', x);
    let n = 1;
    words.forEach((w) => {
      line.push(w);
      span.text(line.join(' '));
      if (line.length > 1 && span.node().getComputedTextLength() > maxW) {
        line.pop();
        span.text(line.join(' '));
        line = [w];
        span = t.append('tspan').attr('x', x).attr('dy', lh).text(w);
        n += 1;
      }
    });
    return n;
  }
  function legend(fig, items, pos) {
    const el = fig.append('div').attr('class', 'legend').style('top', `${pos.y}px`);
    if (pos.r !== undefined) el.style('right', `${pos.r}px`).style('justify-content', 'flex-end');
    else el.style('left', `${pos.x}px`);
    if (pos.w) el.style('width', `${pos.w}px`);
    items.forEach((it) => {
      const s = el.append('span');
      const i = s.append('i').attr('class', it.kind || '');
      if (it.kind === 'ring') i.style('border-color', it.color); else i.style('background', it.color);
      s.append('span').text(it.label);
    });
    return el;
  }
  // the height of a legend before it is placed: on phones legends wrap, and the layouts make room for them
  function legendHeight(fig, items, w) {
    const el = legend(fig, items, { x: 0, y: 0, w }).style('visibility', 'hidden');
    const h = el.node().offsetHeight;
    el.remove();
    return h;
  }
  // A named transition: a fade must not stop the transition of the shape of the same element (a path that gets its
  // points and fades in at one step kept no points).
  function fade(sel, on, dur, max = 1) {
    sel.interrupt('fade').style('pointer-events', on ? null : 'none')
      .transition('fade').duration(dur).style('opacity', on ? max : 0);
    return sel;
  }
  function svgFor(fig) {
    fig.selectAll('*').remove();
    const W = fig.node().clientWidth;
    const H = fig.node().clientHeight;
    const svg = fig.append('svg').attr('width', W).attr('height', H).attr('viewBox', `0 0 ${W} ${H}`);
    return { svg, W, H, small: W < 560 };
  }
  function linePath(x, y, xs, ys) {
    return d3.line().defined((i) => ys[i] !== null && xs[i] !== null).x((i) => x(xs[i])).y((i) => y(ys[i]))(d3.range(xs.length));
  }
  // The mean of each bin of n samples (a bin needs half of its samples): a spectrum shown at the resolution of the
  // screen. Many native pixels per screen pixel would draw the envelope of the noise, not the spectrum.
  function binned(xs, ys, n) {
    if (n <= 1) return [xs, ys];
    const bx = [], by = [];
    for (let i = 0; i < xs.length; i += n) {
      let sx = 0, sy = 0, k = 0;
      for (let j = i; j < Math.min(i + n, xs.length); j++) {
        if (xs[j] !== null && ys[j] !== null) { sx += xs[j]; sy += ys[j]; k++; }
      }
      bx.push(k >= n / 2 ? sx / k : null);
      by.push(k >= n / 2 ? sy / k : null);
    }
    return [bx, by];
  }
  // Points beyond a clamped y scale are not drawn: a point at the edge of a panel would look like a value there.
  function dotsPath(x, y, xs, ys) {
    let p = '';
    const [lo, hi] = d3.extent(y.domain());
    const skip = typeof y.clamp === 'function' && y.clamp();
    for (let i = 0; i < xs.length; i++) {
      if (xs[i] === null || ys[i] === null || (skip && (ys[i] < lo || ys[i] > hi))) continue;
      p += `M${x(xs[i]).toFixed(1)},${y(ys[i]).toFixed(1)}h0`;
    }
    return p;
  }

  /* A view of the detector: images and overlays in detector coordinates (x: row, y: column).
     setView() moves the view to another region with a smooth zoom. */
  function detector(svg, x, y, w, h, view) {
    const id = uid('clip');
    const g = svg.append('g').attr('transform', `translate(${x},${y})`);
    g.append('clipPath').attr('id', id).append('rect').attr('width', w).attr('height', h);
    const body = g.append('g').attr('clip-path', `url(#${id})`);
    body.append('rect').attr('width', w).attr('height', h).attr('fill', C.imgBg);
    g.classed('on-image', true);
    const inner = body.append('g');
    const over = body.append('g');
    let cur = { ...view };
    const tf = (v) => {
      const sx = w / (v.r1 - v.r0);
      const sy = h / (v.c1 - v.c0);
      return `translate(${-v.r0 * sx},${-v.c0 * sy}) scale(${sx},${sy})`;
    };
    inner.attr('transform', tf(cur));
    const ticks = [];
    const api = {
      g, inner, over, w, h,
      px: (r) => (r - cur.r0) * w / (cur.r1 - cur.r0),
      py: (c) => (c - cur.c0) * h / (cur.c1 - cur.c0),
      onTick(fn) { ticks.push(fn); fn(); },
      image(desc, ramp, crisp) {
        const im = inner.append('image').attr('x', desc.rows[0]).attr('y', desc.cols[0])
          .attr('width', desc.rows[1] - desc.rows[0]).attr('height', desc.cols[1] - desc.cols[0])
          .attr('preserveAspectRatio', 'none').attr('class', crisp ? 'crisp' : null);
        return setImage(im, desc.src, ramp);
      },
      setView(v, dur) {
        const from = { ...cur };
        if (!dur) {
          cur = { ...v };
          inner.interrupt().attr('transform', tf(cur));
          ticks.forEach((fn) => fn());
          return;
        }
        const it = d3.interpolateObject(from, v);
        inner.interrupt().transition().duration(dur).ease(d3.easeCubicInOut)
          .attrTween('transform', () => (t) => { cur = it(t); ticks.forEach((fn) => fn()); return tf(cur); });
      },
    };
    return api;
  }
  function frame(g, x, y, w, h) {
    return g.append('rect').attr('x', x + 0.5).attr('y', y + 0.5).attr('width', w - 1).attr('height', h - 1)
      .attr('fill', 'none').attr('stroke', C.axis);
  }
  // A label with a leader line to the point (x, y); the label sits at (x + dx, y + dy).
  // a label with a leader line to a point; with bounds [x0, x1] the label goes to the other side when it leaves them
  function callout(g, x, y, dx, dy, label, bounds) {
    const c = g.append('g');
    const line = c.append('path').attr('class', 'callout-line');
    c.append('circle').attr('cx', x).attr('cy', y).attr('r', 3).attr('class', 'callout-dot');
    const t = c.append('text').attr('class', 'callout halo-text').attr('y', y + dy + 4).text(label);
    const place = (ddx) => {
      line.attr('d', `M${x},${y}L${x + ddx},${y + dy}`);
      t.attr('x', x + ddx + (ddx < 0 ? -4 : 4)).attr('text-anchor', ddx < 0 ? 'end' : 'start');
    };
    place(dx);
    if (bounds) {
      let b = t.node().getBBox();
      if (b.x < bounds[0] || b.x + b.width > bounds[1]) {
        place(-dx);
        b = t.node().getBBox();
      }
      // a label that fits on neither side moves along its line until it is inside the plot
      const off = b.x < bounds[0] ? bounds[0] - b.x : Math.min(0, bounds[1] - b.x - b.width);
      if (off) t.attr('x', +t.attr('x') + off);
    }
    return c;
  }
  // a figure whose data file is missing: a note in its place
  function note(fig, message) {
    fig.selectAll('*').remove();
    fig.append('div').attr('class', 'missing').text(message);
  }
  const viewOf = (im) => ({ r0: im.rows[0], r1: im.rows[1], c0: im.cols[0], c1: im.cols[1] });

  // ================================================================== 1. raw frame
  function secRaw(fig, d) {
    let st;
    const t = d.t;
    const p = d.pixel;
    // the lines of the readout box in each state (1 and 3 show a chart in its place)
    const LINES = [
      [`pixel at row ${p.row}, column ${p.col}`, `${t.px_du} DU`, ''],
      [`bias of its readout line (amplifier ${t.px_amp})`, `${t.px_bias} DU`, ''],
      [`(${t.px_du} − ${t.px_bias}) DU × ${t.gain}`, `${t.px_e} e⁻`, ''],
      [`variance ${t.px_e} + ${t.read_noise}²`, `${t.px_var} e⁻²`, `, error ${t.px_sigma} e⁻`],
      ['saturated pixels', `${t.n_sat}`, ` at or above ${t.saturation} DU`],
    ];
    const SHOWN = [[0], [], [0, 1, 2], [], [0, 1, 2, 3], [4]];
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 58 : 64, r: 12, t: 12 };
      const w = W - m.l - m.r;
      const ih = Math.min(w * 0.6, H * 0.48);
      const rawView = { r0: 0, r1: d.raw_shape[0], c0: 0, c1: d.raw_shape[1] };
      const mosView = { r0: 0, r1: d.shape[0], c0: 0, c1: d.shape[1] };
      // the raw frame with its strips without light and its amplifiers
      const rdet = detector(svg, m.l, m.t, w, ih, rawView);
      rdet.image(d.img.raw, 'inferno');
      const strips = rdet.inner.append('g');
      d.strips.x.forEach(([a, b]) => strips.append('rect').attr('x', a).attr('width', b - a).attr('y', 0)
        .attr('height', d.raw_shape[1]).attr('fill', C.ov));
      d.strips.y.forEach(([a, b]) => strips.append('rect').attr('y', a).attr('height', b - a).attr('x', 0)
        .attr('width', d.raw_shape[0]).attr('fill', C.ov));
      const over = rdet.inner.append('g').style('opacity', 0);
      d.strips.overscan.forEach(([a, b]) => over.append('rect').attr('x', a).attr('width', b - a).attr('y', 0)
        .attr('height', d.raw_shape[1]).attr('fill', C.ov));
      const amps = rdet.over.append('g').style('opacity', 0);
      d.amps.forEach((a) => {
        amps.append('rect').attr('x', rdet.px(a.x[0])).attr('width', rdet.px(a.x[1]) - rdet.px(a.x[0]))
          .attr('y', rdet.py(a.y[0])).attr('height', rdet.py(a.y[1]) - rdet.py(a.y[0])).attr('fill', 'none')
          .attr('stroke', C.ov).attr('stroke-width', 1.5);
        text(amps, rdet.px((a.x[0] + a.x[1]) / 2), rdet.py((a.y[0] + a.y[1]) / 2) + 5,
          small ? `${a.bias} DU` : `amplifier ${a.n}: ${a.bias} DU`, { anchor: 'middle', cls: 'img-note halo-text' });
      });
      const lp = text(svg, m.l + 6, m.t + 16, 'cyan: strips without light', { cls: 'img-note halo-text' });
      const rpix = rdet.over.append('circle').attr('r', 8).attr('fill', 'none').attr('stroke', C.ov)
        .attr('stroke-width', 2.5).attr('cx', rdet.px(p.raw[0] + 0.5)).attr('cy', rdet.py(p.raw[1] + 0.5));
      // the image in electrons (the mosaic of the four data regions) and its error
      const mdet = detector(svg, m.l, m.t, w, ih, mosView);
      mdet.g.style('opacity', 0);
      const imgs = { e: mdet.image(d.img.e, 'inferno'), noise: mdet.image(d.img.noise, 'cividis').style('opacity', 0) };
      const mpix = mdet.over.append('circle').attr('r', 8).attr('fill', 'none').attr('stroke', C.ov)
        .attr('stroke-width', 2.5).attr('cx', mdet.px(p.row + 0.5)).attr('cy', mdet.py(p.col + 0.5));
      let satBox = null;
      if (d.img.sat_crop) {
        const s = d.img.sat_crop;
        satBox = mdet.over.append('rect').attr('x', mdet.px(s.rows[0]) - 4).attr('y', mdet.py(s.cols[0]) - 4)
          .attr('width', mdet.px(s.rows[1]) - mdet.px(s.rows[0]) + 8).attr('height', mdet.py(s.cols[1]) - mdet.py(s.cols[0]) + 8)
          .attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 2).style('opacity', 0);
      }
      const dx = d3.scaleLinear().domain([0, d.raw_shape[0]]).range([m.l, m.l + w]);
      const cy = d3.scaleLinear().domain([0, d.raw_shape[1]]).range([m.t, m.t + ih]);
      const axB = axisBottom(svg, dx, m.t + ih, small ? 4 : 8);
      const axL = axisLeft(svg, cy, m.l, 4);
      text(svg, m.l + w, m.t + ih + 40, 'row (dispersion) →', { anchor: 'end' });
      text(svg, 14, m.t + ih / 2, 'column', { anchor: 'middle', rotate: true });
      // lower area: the bias of one amplifier
      const itemsB = [{ label: 'mean of the overscan of one line', color: C.ink2, kind: 'dot' },
        { label: 'smoothed bias', color: C.model }];
      const lhB = legendHeight(fig, itemsB, w);
      const itemsT = [{ label: 'pair of lamp flats, fiber centers', color: C.mark, kind: 'dot' },
        { label: `gain ${t.gain} (pipeline)`, color: C.model }, { label: `gain ${t.gain_header} (header)`, color: C.muted }];
      const lhT = legendHeight(fig, itemsT, w);
      const top2 = m.t + ih + Math.max(92, Math.max(lhB, lhT) + 70);  // room for the taller legend of the two charts
      const h2 = H - top2 - 40;
      const bias = svg.append('g').style('opacity', 0);
      const xb = d3.scaleLinear().domain(d.bias.cols).range([m.l, m.l + w]);
      const yb = d3.scaleLinear().domain(d3.extent(d.bias.raw.concat(d.bias.smooth))).nice().range([top2 + h2, top2]);
      gridY(bias, yb, m.l, m.l + w, 4);
      axisLeft(bias, yb, m.l, 4);
      axisBottom(bias, xb, top2 + h2, small ? 4 : 8);
      bias.append('path').attr('d', dotsPath(xb, yb, d.bias.col, d.bias.raw)).attr('stroke', C.ink2)
        .attr('stroke-width', 3).attr('stroke-linecap', 'round').attr('opacity', 0.5);
      bias.append('path').attr('d', linePath(xb, yb, d.bias.col, d.bias.smooth)).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2);
      text(bias, m.l + 4, top2 - 8, `bias (DU) of amplifier ${t.px_amp}`, { cls: 'panel-title' });
      text(bias, m.l + w, top2 + h2 + 38, 'column: one readout line each →', { anchor: 'end' });
      const lgB = legend(fig, itemsB, { x: m.l, y: top2 - 28 - lhB, w });
      // lower area: the photon transfer of two lamp flats
      const tr = svg.append('g').style('opacity', 0);
      const f = d.transfer;
      const xt = d3.scaleLinear().domain([0, d3.max(f.level) * 1.05]).range([m.l, m.l + w]);
      const line = (g) => [0, d3.max(f.level) * 1.05].map((v) => v / g + f.read_noise ** 2);
      const yt = d3.scaleLinear().domain([0, line(f.header)[1]]).nice().range([top2 + h2, top2]);
      gridY(tr, yt, m.l, m.l + w, 4);
      axisLeft(tr, yt, m.l, 4, d3.format('~s'));
      axisBottom(tr, xt, top2 + h2, small ? 4 : 8, d3.format('~s'));
      [[f.header, C.muted, '4 4'], [f.adopted, C.model, null]].forEach(([g, col, dash]) => tr.append('line')
        .attr('x1', xt(0)).attr('x2', xt(d3.max(f.level) * 1.05)).attr('y1', yt(line(g)[0])).attr('y2', yt(line(g)[1]))
        .attr('stroke', col).attr('stroke-width', 2).attr('stroke-dasharray', dash));
      const tp = tr.selectAll('circle').data(f.level).join('circle').attr('cx', (v) => xt(v)).attr('cy', (v, i) => yt(f.var[i]))
        .attr('r', 4.5).attr('fill', C.mark).attr('stroke', C.surface).attr('stroke-width', 1.5);
      hover(tp, (v) => {
        const i = f.level.indexOf(v);
        return [[`${fmt.int(v)} DU`, 'level'], [`${fmt.int(f.var[i])} DU²`, 'variance'], [`${fmt.f2(f.gain[i])} e⁻/DU`, 'gain']];
      });
      text(tr, m.l + 4, top2 - 8, small ? 'variance (DU²) against level' : `variance (DU²) of one flat against its level, amplifier ${t.px_amp}`,
        { cls: 'panel-title' });
      text(tr, m.l + w, top2 + h2 + 38, 'level (DU) →', { anchor: 'end' });
      const lgT = legend(fig, itemsT, { x: m.l, y: top2 - 28 - lhT, w });
      // lower area: a cut-out at the native scale and the readout box
      const ro = fig.append('div').attr('class', 'readout');
      const cutTop = small ? m.t + ih + 52 : top2;
      let cw = Math.min(w * 0.5, (h2 + 6) * 2.0);
      if (small) {
        ro.style('left', `${m.l}px`).style('max-width', `${w}px`);
        fillReadout(ro, 4);  // the longest readout
        cw = Math.max(60, Math.min(w * 0.6, 2 * (H - cutTop - 32 - ro.node().offsetHeight)));
      }
      const ch = cw / 2;
      const cut = svg.append('g');
      const cdet = detector(cut, m.l, cutTop, cw, ch, viewOf(d.img.e_crop));
      const cimgs = { e: cdet.image(d.img.e_crop, 'inferno', true),
        noise: cdet.image(d.img.noise_crop, 'cividis', true).style('opacity', 0) };
      const x0 = cdet.px(p.row);
      const y0 = cdet.py(p.col);
      cdet.over.append('rect').attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 2).attr('x', x0 - 1)
        .attr('y', y0 - 1).attr('width', cdet.px(p.row + 1) - x0 + 2).attr('height', cdet.py(p.col + 1) - y0 + 2);
      let sdet = null;
      if (d.img.sat_crop) {
        sdet = detector(cut, m.l, cutTop, cw, ch, viewOf(d.img.sat_crop));
        sdet.g.style('opacity', 0);
        sdet.image(d.img.sat_crop, 'inferno', true);
        sdet.image(d.img.sat_mask, 'mask', true).style('opacity', 0.9);
      }
      frame(cut, m.l, cutTop, cw, ch);
      const ctitle = text(cut, m.l, cutTop + ch + 16, '', { cls: 'note' });
      if (small) ro.style('top', `${cutTop + ch + 26}px`);
      else ro.style('left', `${m.l + cw + 18}px`).style('top', `${top2}px`).style('max-width', `${w - cw - 18}px`);
      st = { rdet, mdet, imgs, strips, over, amps, lp, rpix, mpix, satBox, bias, lgB, tr, lgT, cut, cimgs, cdet, sdet,
        ctitle, ro, axB, axL, dx, cy, rawView, mosView, small, H };
    }
    function fillReadout(ro, i) {
      ro.selectAll('*').remove();
      let lines = SHOWN[i].map((k) => LINES[k]);
      if (st && st.small && st.H < 420) lines = lines.slice(-2);  // a short phone shows the last two lines
      lines.forEach(([a, b, c], j, arr) => {
        const div = ro.append('div');
        div.append('span').text(`${a}: `);
        div.append('b').text(b);
        div.append('span').text(c);
        if (j < arr.length - 1) div.style('opacity', 0.6);
      });
    }
    function update(i, dur) {
      const s = st;
      const raw = i <= 1;
      const lower = i === 0 || i === 2 || i >= 4;  // the cut-out and the readout box
      fade(s.rdet.g, raw, dur);
      fade(s.mdet.g, !raw, dur);
      fade(s.imgs.noise, i === 4, dur);
      fade(s.strips, i <= 1, dur, i === 1 ? 0.12 : 0.3);
      fade(s.over, i === 1, dur, 0.75);
      fade(s.amps, i === 1, dur);
      fade(s.lp, i === 0, dur);
      fade(s.rpix, raw, dur);
      fade(s.mpix, i >= 2 && i <= 4, dur);
      if (s.satBox) fade(s.satBox, i === 5, dur);
      fade(s.bias, i === 1, dur);
      fade(s.lgB, i === 1, dur);
      fade(s.tr, i === 3, dur);
      fade(s.lgT, i === 3, dur);
      fade(s.cut, lower, dur);
      fade(s.cimgs.noise, i === 4, dur);
      fade(s.cdet.g, i !== 5 || !s.sdet, dur);
      if (s.sdet) fade(s.sdet.g, i === 5, dur);
      s.ctitle.text(i === 5 && s.sdet ? 'zoom: native pixels; cyan: saturated' : 'zoom: native pixels');
      fade(s.ro, lower, dur);
      fillReadout(s.ro, i);
      const v = raw ? s.rawView : s.mosView;
      s.axB.transition().duration(dur).call(d3.axisBottom(s.dx.copy().domain([v.r0, v.r1])).ticks(s.small ? 4 : 8)
        .tickSizeOuter(0).tickSize(4));
      s.axL.transition().duration(dur).call(d3.axisLeft(s.cy.copy().domain([v.c0, v.c1])).ticks(4).tickSizeOuter(0)
        .tickSize(4));
    }
    return { render, update };
  }

  // ================================================================== 2. traces
  function secTraces(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 58 : 64, r: 12, t: 12 };
      const w = W - m.l - m.r;
      const ih = Math.min(w * 0.5, H * 0.38);
      const full = { r0: 0, r1: d.ny, c0: 0, c1: d.nx };
      const cr = d.img.crop;
      const crop = viewOf(cr);
      // overview: the whole flat, the region of the detail panel, and the layout of the slit
      const det = detector(svg, m.l, m.t, w, ih, full);
      det.image(d.img.flat, 'inferno');
      const allT = det.inner.append('g').style('opacity', 0);
      const trace = (c, col) => allT.append('path').attr('d', d3.line().x((_, j) => d.rows[j]).y((v) => v)(c))
        .attr('fill', 'none').attr('stroke', col).attr('stroke-width', 1).attr('class', 'nscale').attr('opacity', 0.85);
      d.first.forEach((c) => trace(c, C.ov));
      d.simcal.forEach((c) => trace(c, C.simcal));
      const box = det.inner.append('rect').attr('x', crop.r0).attr('y', crop.c0).attr('width', crop.r1 - crop.r0)
        .attr('height', crop.c1 - crop.c0).attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 2)
        .attr('class', 'nscale').style('opacity', 0);
      const dx = d3.scaleLinear().domain([0, d.ny]).range([m.l, m.l + w]);
      axisBottom(svg, dx, m.t + ih, small ? 4 : 8);
      axisLeft(svg, d3.scaleLinear().domain([0, d.nx]).range([m.t, m.t + ih]), m.l, 4);
      text(svg, m.l + w, m.t + ih + 40, 'row (dispersion) →', { anchor: 'end' });
      text(svg, 14, m.t + ih / 2, 'column', { anchor: 'middle', rotate: true });
      const label = text(svg, m.l + 6, m.t + 16, '', { cls: 'img-note halo-text' });
      // detail: the region at the native pixel scale, with the seeds, the traces and their widths
      const top2 = m.t + ih + 92;
      const h2 = H - top2 - 36;
      const detail = svg.append('g').style('opacity', 0);
      const z = detector(detail, m.l, top2, w, h2, crop);
      z.image(cr, 'inferno', true);
      const clipId = uid('grow');
      const clip = z.inner.append('clipPath').attr('id', clipId).append('rect')
        .attr('x', d.mid_row).attr('width', 0).attr('y', crop.c0 - 50).attr('height', crop.c1 - crop.c0 + 100);
      const grown = z.inner.append('g').attr('clip-path', `url(#${clipId})`);
      const rows = d.crop.rows;
      const bands = grown.append('g').style('opacity', 0);
      d.crop.center.forEach((c, j) => {
        const sg = d.crop.sigma[j];
        // the edges at one sigma (cyan) and the center (dark: it lies on the bright core of the fiber)
        [-1, 1].forEach((sgn) => bands.append('path').attr('d', d3.line().x((_, i) => rows[i])
          .y((v, i) => v + sgn * sg[i])(c)).attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 1.2)
          .attr('class', 'nscale'));
        grown.append('path').attr('d', d3.line().x((_, i) => rows[i]).y((v) => v)(c)).attr('fill', 'none')
          .attr('stroke', '#050505').attr('stroke-width', 1.6).attr('class', 'nscale');
      });
      const mid = Math.round((d.mid_row - rows[0]) / (rows[1] - rows[0]));
      const seedX = d.crop.center.map((c) => c[mid]);
      const seeds = z.over.append('g');
      seeds.selectAll('circle').data(seedX).join('circle').attr('r', small ? 3 : 4).attr('fill', C.ov)
        .attr('stroke', C.surface).attr('stroke-width', 1.2).attr('cx', z.px(d.mid_row)).attr('cy', (v) => z.py(v));
      axisBottom(detail, d3.scaleLinear().domain([crop.r0, crop.r1]).range([m.l, m.l + w]), top2 + h2, small ? 4 : 8);
      axisLeft(detail, d3.scaleLinear().domain([crop.c0, crop.c1]).range([top2, top2 + h2]), m.l, 4);
      text(detail, m.l + 4, top2 - 8, 'detail: native pixels', { cls: 'panel-title' });
      const cs = seedX.slice().sort(d3.ascending);
      const gi = d3.maxIndex(d3.pairs(cs), ([a, b]) => b - a);
      callout(z.over, z.px(crop.r0 + 0.82 * (crop.r1 - crop.r0)), z.py((cs[gi] + cs[gi + 1]) / 2), -30,
        -h2 * 0.2, 'gap between two slitlets');
      // lower chart: sigma against row
      const sig = svg.append('g').style('opacity', 0);
      const ys = d3.scaleLinear().domain(d3.extent(d.sigma.flat())).nice().range([top2 + h2, top2]);
      gridY(sig, ys, m.l, m.l + w, 4);
      axisLeft(sig, ys, m.l, 4);
      axisBottom(sig, dx, top2 + h2, small ? 4 : 8);
      const color = d3.scaleSequential(d3.interpolateLab(C.seqLo, C.seqHi)).domain([-30, d.sigma.length]);
      d.sigma.forEach((sg, k) => sig.append('path').attr('d', linePath(dx, ys, d.rows, sg)).attr('fill', 'none')
        .attr('stroke', color(k)).attr('stroke-width', 1).attr('opacity', 0.8));
      text(sig, m.l + 4, top2 - 8, small ? 'width (sigma, pixels) against row' : 'width (sigma, pixels) of every fourth trace against row',
        { cls: 'panel-title' });
      const lg = legend(fig, [{ label: 'one line per fiber; color: position on the slit', color: C.seqHi }],
        { x: m.l, y: top2 - 50 }).style('opacity', 0);
      st = { allT, box, label, detail, clip, bands, seeds, sig, lg, crop };
    }
    function update(i, dur) {
      const s = st;
      const zoom = i === 1 || i === 2;
      fade(s.allT, i === 3, dur);
      fade(s.box, zoom, dur);
      fade(s.detail, zoom, dur);
      fade(s.seeds, zoom, dur);
      s.clip.interrupt().transition().duration(i === 2 ? dur * 1.6 : 0).delay(i === 2 ? dur * 0.5 : 0)
        .attr('x', i === 2 ? s.crop.r0 : d.mid_row).attr('width', i === 2 ? s.crop.r1 - s.crop.r0 : 0);
      fade(s.bands, i === 2, dur);
      fade(s.sig, i === 3, dur);
      fade(s.lg, i === 3, dur);
      s.label.text(i === 3 ? `${d.t.n_traces} traces in ${d.t.n_slitlets} slitlets` : 'combined lamp flat');
    }
    return { render, update };
  }

  // ================================================================== 3. scattered light
  function secBackground(fig, d) {
    let st;
    const n = d.prof.length;
    const cols = d3.range(n);
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 60 : 66, r: 12, t: 12 };
      const w = W - m.l - m.r;
      const ih = Math.min(w * 0.36, H * 0.3);
      const flat = D.s02 ? D.s02.img.flat : null;
      const det = detector(svg, m.l, m.t, w, ih, { r0: 0, r1: d.img.bg.rows[1], c0: 0, c1: n });
      if (flat) det.image(flat, 'inferno');
      const bg = det.image(d.img.bg, 'viridis').style('opacity', flat ? 0 : 1);
      det.inner.append('line').attr('x1', d.row).attr('x2', d.row).attr('y1', 0).attr('y2', n)
        .attr('stroke', C.ov).attr('stroke-width', 2).attr('class', 'nscale');
      const label = text(svg, m.l + 6, m.t + 16, '', { cls: 'img-note halo-text' });
      const scaleNote = text(svg, m.l + w - 6, m.t + 16, '', { cls: 'img-note halo-text', anchor: 'end' });
      const items = [{ label: 'flat', color: C.ink }, { label: 'gap value', color: C.mark, kind: 'dot' },
        { label: 'scattered-light model', color: C.model }];
      const lhL = legendHeight(fig, items, w);
      const top2 = m.t + ih + Math.max(64, lhL + 42);
      const h2 = H - top2 - 44;
      const x = d3.scaleLinear().domain([0, n]).range([m.l, m.l + w]);
      const vals = d.prof.filter((v) => v > 0);
      const y = d3.scaleLog().domain([d3.min(d.gaps, (g) => g.v) * 0.5, d3.max(vals) * 1.4]).range([top2 + h2, top2]).clamp(true);
      const clipId = uid('clip');
      svg.append('clipPath').attr('id', clipId).append('rect').attr('x', m.l).attr('y', top2 - 4).attr('width', w)
        .attr('height', h2 + 8);
      const plot = svg.append('g').attr('clip-path', `url(#${clipId})`);
      const gapRects = plot.append('g').style('opacity', 0);
      const prof = plot.append('path').attr('fill', 'none').attr('stroke', C.ink).attr('stroke-width', 0.7)
        .attr('stroke-opacity', 0.6);
      const model = plot.append('path').attr('fill', 'none').attr('stroke', C.model).attr('stroke-width', 2.5).style('opacity', 0);
      const gapPts = plot.append('g').style('opacity', 0);
      const axX = svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${top2 + h2})`);
      axisLeft(svg, y, m.l, 4, (v) => (Math.log10(v) % 1 === 0 ? d3.format('~s')(v) : ''));
      text(svg, m.l + w, top2 + h2 + 40, 'column →', { anchor: 'end' });
      text(svg, 14, top2 + h2 / 2, 'e⁻ per pixel', { anchor: 'middle', rotate: true });
      text(svg, m.l + 4, top2 - 10, `flat, row ${d.row}: a cut across all fibers`, { cls: 'panel-title' });
      // one legend per state: it names only the marks that the chart shows
      const lg = [1, 2, 3].map((k) => legend(fig, items.slice(0, k),
        { x: m.l, y: top2 - 30 - lhL, w }).style('opacity', 0));
      // a column range with three gaps for the zoom
      const gx = d.gaps.map((g) => g.x);
      const mid = Math.floor(gx.length / 2);
      const zoom = [Math.max(0, gx[mid - 1] - 70), Math.min(n, gx[mid + 1] + 70)];
      st = { svg, x, y, prof, model, gapRects, gapPts, axX, bg, label, scaleNote, zoom, lg, w, top2, h2, flat };
      draw([0, n], 0);
    }
    function draw(dom, dur) {
      const s = st;
      const x = s.x.copy().domain(dom);
      const tr = s.svg.transition().duration(dur).ease(d3.easeCubicInOut);
      const floor = s.y.domain()[0];
      const safe = (a) => a.map((v) => (v > floor ? v : floor));
      s.prof.transition(tr).attr('d', linePath(x, s.y, cols, safe(d.prof)));
      s.model.transition(tr).attr('d', linePath(x, s.y, cols, safe(d.model)));
      s.gapRects.selectAll('rect').data(d.gaps).join('rect').attr('y', s.top2).attr('height', s.h2)
        .attr('fill', C.mark).attr('fill-opacity', 0.16)
        .transition(tr).attr('x', (g) => x(g.a - 0.5)).attr('width', (g) => Math.max(1, x(g.z - 0.5) - x(g.a - 0.5)));
      s.gapPts.selectAll('circle').data(d.gaps).join('circle').attr('r', 4).attr('fill', C.mark)
        .attr('stroke', C.surface).attr('stroke-width', 2)
        .transition(tr).attr('cx', (g) => x(g.x)).attr('cy', (g) => s.y(Math.max(g.v, floor)));
      s.axX.transition(tr).call(d3.axisBottom(x).ticks(s.w < 500 ? 4 : 8).tickSizeOuter(0).tickSize(4));
    }
    function update(i, dur) {
      const s = st;
      draw(i === 1 ? s.zoom : [0, n], dur);
      fade(s.gapRects, i >= 1, dur);
      fade(s.gapPts, i >= 1, dur);
      fade(s.model, i === 2, dur);
      if (s.flat) fade(s.bg, i === 2, dur);
      s.lg.forEach((l, k) => fade(l, k === i, dur));
      s.label.text(i === 2 || !s.flat ? 'scattered-light model' : 'combined lamp flat');
      s.scaleNote.text(i === 2 ? `${d.t.bg_lo}–${d.t.bg_hi} e⁻` : '');
      hover(s.gapPts.selectAll('circle'), (g) => [[`${fmt.int(Math.round(g.v))} e⁻`, `gap, columns ${g.a}–${g.z - 1}`]]);
    }
    return { render, update };
  }

  // ================================================================== 4. extraction
  function secExtraction(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 60 : 66, r: 14, t: 30, b: 50 };
      const w = W - m.l - m.r;
      // profile panels: the binned and the fitted profile (log scale) or their difference, and the data/model
      // ratio of the flat
      const tpl = svg.append('g');
      const hP = (H - m.t - m.b - 72) * 0.6;
      const top2 = m.t + hP + 72;
      const hR = H - m.b - top2;
      const itemsP = [{ label: 'binned profile', color: C.mark }, { label: 'fitted profile', color: C.model },
        { label: 'Gaussian, same sigma', color: C.muted }];
      const pt = m.t + legendHeight(fig, itemsP, w - 16) + 10;  // the curves start below the legend
      const xu = d3.scaleLinear().domain(d3.extent(d.u)).range([m.l, m.l + w]);
      const logG = tpl.append('g');
      const yu = d3.scaleLog().domain([1e-6, 1]).range([m.t + hP, pt]);
      gridY(logG, yu, m.l, m.l + w, 4);
      [-1, 1].forEach((sgn) => {
        const a = sgn * d.edge;
        const b = sgn * d3.max(d.u);
        logG.append('rect').attr('x', Math.min(xu(a), xu(b))).attr('width', Math.abs(xu(b) - xu(a))).attr('y', pt)
          .attr('height', m.t + hP - pt).attr('fill', C.grid).attr('opacity', 0.6);
      });
      text(logG, xu(d3.max(d.u)) - 6, pt + 16, 'Gaussian tail', { anchor: 'end', cls: 'note' });
      axisBottom(logG, xu, m.t + hP, 6);
      axisLeft(logG, yu, m.l, 4, powerOfTen);
      text(logG, m.l + w, m.t + hP + 38, '(column − center) / sigma', { anchor: 'end' });
      text(logG, m.l + 4, m.t - 12, 'fiber profile (log scale)', { cls: 'panel-title' });
      const floor = (a) => a.map((v) => Math.max(v, 1e-6));
      logG.append('path').attr('d', linePath(xu, yu, d.u, floor(d.gauss))).attr('fill', 'none')
        .attr('stroke', C.muted).attr('stroke-width', 1.5).attr('stroke-dasharray', '2 3');
      const pBin = logG.append('path').attr('d', linePath(xu, yu, d.u, floor(d.binned))).attr('fill', 'none')
        .attr('stroke', C.mark).attr('stroke-width', 2.2);
      const pFit = logG.append('path').attr('d', linePath(xu, yu, d.u, floor(d.prof))).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2.2);
      // ratio panel: distance to the nearest fiber, up to the midpoint between two fibers
      const ratioG = tpl.append('g');
      const xr = d3.scaleLinear().domain([0, d3.max(d.ratio.u) + 0.05]).range([m.l, m.l + w]);
      const all = d.ratio.binned.concat(d.ratio.fitted);
      const yr0 = d3.scaleLinear().domain([Math.min(0.95, d3.min(all) - 0.03), Math.max(1.05, d3.max(all) + 0.03)]).nice()
        .range([top2 + hR, top2]);
      gridY(ratioG, yr0, m.l, m.l + w, 3);
      axisLeft(ratioG, yr0, m.l, 3, d3.format('.2f'));
      axisBottom(ratioG, xr, top2 + hR, small ? 4 : 7);
      ratioG.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yr0(1)).attr('y2', yr0(1)).attr('stroke', C.axis);
      text(ratioG, m.l + w, H - m.b + 38, 'distance to the nearest fiber (sigma) →', { anchor: 'end' });
      text(ratioG, m.l + 4, top2 - 10, 'flat: data / model between the fibers', { cls: 'panel-title' });
      text(ratioG, 14, top2 + hR / 2, 'ratio', { anchor: 'middle', rotate: true });
      const rBin = ratioG.append('path').attr('d', linePath(xr, yr0, d.ratio.u, d.ratio.binned)).attr('fill', 'none')
        .attr('stroke', C.mark).attr('stroke-width', 2.2);
      const rFit = ratioG.append('path').attr('d', linePath(xr, yr0, d.ratio.u, d.ratio.fitted)).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2.2);
      const iLow = d3.minIndex(d.ratio.binned);
      const low = callout(ratioG, xr(d.ratio.u[iLow]), yr0(d.ratio.binned[iLow]), small ? -24 : 30, small ? -8 : 4,
        'model too high', [m.l + 4, m.l + w]);
      const lgT = [[0, 2], [0, 1, 2]].map((k) => legend(fig, k.map((j) => itemsP[j]),
        { x: m.l + 8, y: m.t + 4, w: w - 16 }).style('opacity', 0));
      // row panel: data, models of the fibers, residuals
      const row = svg.append('g').style('opacity', 0);
      const hTop = (H - m.t - m.b) * 0.68;
      const yTop = m.t + hTop;
      const rTop = yTop + 30;
      const rH = H - m.b - rTop;
      const x = d3.scaleLinear().domain([d.x[0] - 0.5, d.x[d.x.length - 1] + 0.5]).range([m.l, m.l + w]);
      const vmax = d3.max(d.data.concat(d.model));
      const kinds = ['OBJECT', 'SKY', 'SIMCAL', 'UNUSED'].filter((k) => d.fibers.some((f) => f.type === k));
      const itemsR = [{ label: 'data', color: C.ink, kind: 'dot' },
        ...kinds.map((k) => ({ label: `fiber: ${TYPE_LABEL[k]}`, color: C.type[k] })),
        { label: 'sum of the fibers', color: C.model }];
      // on a phone the legend wraps; the plot starts below it
      const plotTop = small ? m.t + legendHeight(fig, itemsR, w - 16) + 8 : m.t;
      // a scale that is linear near zero and logarithmic above: the bright star and its faint neighbors both show
      const knee = Math.max(20, vmax / 150);
      const y = d3.scaleSymlog().constant(knee).domain([Math.min(0, d3.min(d.data)), vmax * 1.6]).range([yTop, plotTop]);
      const yTicks = [0, 10, 30, 100, 300, 1000, 3000, 10000, 30000].filter((v) => v === 0 || (v >= knee / 2 && v <= vmax * 1.3));
      row.append('g').attr('class', 'grid').selectAll('line').data(yTicks).join('line').attr('x1', m.l).attr('x2', m.l + w)
        .attr('y1', (v) => y(v)).attr('y2', (v) => y(v));
      row.append('g').attr('class', 'axis').attr('transform', `translate(${m.l},0)`)
        .call(d3.axisLeft(y).tickValues(yTicks).tickFormat(d3.format('~s')).tickSizeOuter(0).tickSize(4));
      axisBottom(row, x, yTop, small ? 4 : 7);
      text(row, 14, (m.t + yTop) / 2, 'e⁻ per pixel (compressed scale)', { anchor: 'middle', rotate: true });
      text(row, m.l + 4, m.t - 12, `${small ? '' : 'science exposure, '}row ${d.row}, scattered light subtracted`,
        { cls: 'panel-title' });
      const fibers = row.append('g');
      // each fiber as a filled profile: the joint fit splits the light of the row into these parts
      const area = (f) => d3.area().defined((v) => v !== null).x((v, j) => x(d.xf[j])).y0(y(0)).y1((v) => y(v))(f.curve);
      const curves = fibers.selectAll('path').data(d.fibers).join('path').attr('d', area)
        .attr('fill', (f) => C.type[f.type]).attr('fill-opacity', 0.45).attr('stroke', 'none').style('opacity', 0);
      const model = row.append('path').attr('d', linePath(x, y, d.x, d.model)).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2).style('opacity', 0);
      const pts = row.append('g').selectAll('circle').data(d.x).join('circle').attr('cx', (v) => x(v))
        .attr('cy', (v, i) => y(d.data[i])).attr('r', small ? 2.4 : 3).attr('fill', C.ink);
      hover(pts, (v) => {
        const i = d.x.indexOf(v);
        return [[`${fmt.int(Math.round(d.data[i]))} e⁻`, `column ${v}`], [`${fmt.int(Math.round(d.model[i]))} e⁻`, 'model'],
          [fmt.f2(d.chi[i]), 'residual / sigma']];
      });
      const notes = row.append('g').style('opacity', 0);
      const objs = d.fibers.filter((f) => f.type === 'OBJECT');
      const bright = objs.reduce((a, b) => (b.flux > a.flux ? b : a));
      const peakY = (f) => y(d3.max(f.curve));
      callout(notes, x(bright.c), peakY(bright), 26, 10, small ? 'bright star' : `bright star, slit position ${bright.fps}`,
        [m.l + 4, m.l + w]);
      const faint = objs.filter((f) => f.flux > 0 && f.flux < 0.15 * bright.flux && Math.abs(f.c - bright.c) < 40)
        .sort((a, b) => Math.abs(a.c - bright.c) - Math.abs(b.c - bright.c))[0];
      if (faint) {
        callout(notes, x(faint.c), peakY(faint) - 4, faint.c < bright.c ? -20 : 20, -46, 'faint neighbor', [m.l + 4, m.l + w]);
      }
      const res = row.append('g').style('opacity', 0);
      const yr = d3.scaleLinear().domain([-Math.max(4, d3.max(d.chi, Math.abs)), Math.max(4, d3.max(d.chi, Math.abs))])
        .nice().range([rTop + rH, rTop]);
      gridY(res, yr, m.l, m.l + w, 3);
      axisLeft(res, yr, m.l, 3);
      res.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yr(0)).attr('y2', yr(0)).attr('stroke', C.axis);
      res.selectAll('circle').data(d.chi).join('circle').attr('cx', (v, i) => x(d.x[i])).attr('cy', (v) => yr(v))
        .attr('r', 2.4).attr('fill', C.ink);
      text(res, 14, rTop + rH / 2, 'resid./σ', { anchor: 'middle', rotate: true });
      axisBottom(res, x, rTop + rH, small ? 4 : 7);
      text(row, m.l + w, H - m.b + 40, 'column →', { anchor: 'end' });
      const lgR = legend(fig, itemsR, { x: m.l + 8, y: m.t + 4, w: w - 16 });
      lgR.style('opacity', 0);
      // the extracted spectra
      const specG = svg.append('g').style('opacity', 0);
      const sh = H - m.t - m.b;
      const det = detector(specG, m.l, m.t, w, sh, { r0: 0, r1: d.img.spectra.rows[1], c0: 0, c1: d.img.spectra.cols[1] });
      det.image(d.img.spectra, 'inferno');
      det.inner.append('line').attr('x1', d.row).attr('x2', d.row).attr('y1', 0).attr('y2', d.img.spectra.cols[1])
        .attr('stroke', C.ov).attr('stroke-width', 2).attr('class', 'nscale');
      axisBottom(specG, d3.scaleLinear().domain([0, d.img.spectra.rows[1]]).range([m.l, m.l + w]), m.t + sh, small ? 4 : 8);
      axisLeft(specG, d3.scaleLinear().domain([0, d.img.spectra.cols[1]]).range([m.t, m.t + sh]), m.l, 4);
      text(specG, m.l + w, H - m.b + 40, 'row →', { anchor: 'end' });
      text(specG, 14, m.t + sh / 2, 'fiber (order on the slit)', { anchor: 'middle', rotate: true });
      text(specG, m.l + 4, m.t - 12, 'extracted spectra of all fibers (counts)', { cls: 'panel-title' });
      st = { tpl, logG, ratioG, lgT, pBin, pFit, rBin, rFit, low, row, curves, model, res, specG, lgR, notes,
        y0: y(0) };
    }
    // a line that draws itself from left to right
    function draw(path, on, dur) {
      const L = path.node().getTotalLength();
      path.interrupt().attr('stroke-dasharray', `${L} ${L}`);
      if (!on) path.attr('stroke-dashoffset', L);
      else path.transition().duration(dur).ease(d3.easeCubicInOut).attr('stroke-dashoffset', 0);
    }
    function update(i, dur) {
      const s = st;
      // 0: the binned profile; 1: the fitted profile; 2-4: one row of a science exposure; 5: all spectra
      fade(s.tpl, i <= 1, dur);
      fade(s.logG, i <= 1, dur);
      s.lgT.forEach((lg, k) => fade(lg, i === k, dur));
      fade(s.pBin, i <= 1, dur, i === 1 ? 0.45 : 1);
      fade(s.rBin, i <= 1, dur, i >= 1 ? 0.45 : 1);
      fade(s.low, i === 0, dur);
      draw(s.pFit, i >= 1, dur * 1.5);
      draw(s.rFit, i >= 1, dur * 1.5);
      const j = i;  // the steps of the science row (2-4) and of the spectra (5)
      fade(s.row, j >= 2 && j <= 4, dur);
      fade(s.lgR, j >= 3 && j <= 4, dur);
      const n = d.fibers.length;
      const grow = (k) => `translate(0,${s.y0}) scale(1,${Math.max(k, 1e-3)}) translate(0,${-s.y0})`;
      s.curves.interrupt().attr('transform', grow(j >= 3 && dur ? 0 : 1)).style('opacity', j >= 3 ? 1 : 0)
        .transition().duration(j >= 3 ? dur * 0.7 : 0).delay((f, k) => (j >= 3 ? (dur * 1.2 * k) / n : 0))
        .ease(d3.easeCubicOut).attr('transform', grow(1));
      s.model.interrupt().transition().duration(dur / 2).delay(j >= 3 ? dur * 2 : 0).style('opacity', j >= 3 ? 1 : 0);
      fade(s.res, j === 4, dur);
      fade(s.notes, j >= 3 && j <= 4, dur);
      fade(s.specG, j === 5, dur);
    }
    return { render, update };
  }


  // ================================================================== 5. identification
  const FLAG_ORDER = ['OFF_TARGET', 'NO_SPECTRUM', 'NO_WAVELENGTH', 'FEW_PIXELS', 'SATURATED', 'NOT_CONVERGED'];
  function secIdentify(fig, d) {
    let st;
    const slots = d.slots;
    const nGroup = d3.max(slots, (s) => s.ssn) + 1;  // the slitlets and the two groups of calibration fibers
    const size = d3.max(d3.rollups(slots, (v) => v.length, (s) => s.ssn), (v) => v[1]);
    const index = new Map();  // the place of each slot in its group
    slots.forEach((s) => { index.set(s.fps, slots.filter((q) => q.ssn === s.ssn && q.fps < s.fps).length); });
    // the state of a fiber in the last step: its first flag, or its type
    function flag(s) {
      if (s.trace === null) return 'NONE';
      if (s.type === 'SKY' || s.type === 'SIMCAL') return s.type;
      const f = FLAG_ORDER.find((k) => (s.flags || []).includes(k));
      if (f === 'NOT_CONVERGED') return 'WARN';
      if (f === 'SATURATED') return 'SAT';
      if (f || s.type === 'UNUSED') return 'OFF';
      return 'OBJECT';
    }
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 58 : 64, r: 14, t: 30, b: 20 };
      const w = W - m.l - m.r;
      const h1 = (H - m.t - m.b) * 0.34;
      const x = d3.scaleLinear().domain([0, d.nx]).range([m.l, m.l + w]);
      const yg = d3.scaleLinear().domain([0, d3.max(d.gaps) * 1.18]).range([m.t + h1, m.t]);
      const gap = svg.append('g');
      gridY(gap, yg, m.l, m.l + w, 4);
      axisLeft(gap, yg, m.l, 4);
      axisBottom(gap, x, m.t + h1, small ? 4 : 8);
      text(gap, m.l + 4, m.t - 12, 'gap to the previous trace (pixels)', { cls: 'panel-title' });
      text(gap, m.l + w, m.t + h1 + 40, 'column of the trace →', { anchor: 'end' });
      const refs = [[d.pitch, 'one pitch']];
      if (d.gap) refs.push([d.gap, 'gap between two slitlets']);
      refs.forEach(([v, l], k) => {
        gap.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yg(v)).attr('y2', yg(v)).attr('stroke', C.axis);
        text(gap, m.l + w - 4, yg(v) + (k === 0 ? -5 : 16), l, { anchor: 'end', cls: 'note halo-text' });
      });
      const gapPts = gap.selectAll('circle').data(d.gaps).join('circle').attr('cx', (v, i) => x(d.x[i + 1]))
        .attr('cy', (v) => yg(v)).attr('r', small ? 2 : 2.6).attr('fill', C.ink).attr('stroke', C.surface).attr('stroke-width', 0.6);
      hover(gapPts, (v) => [[`${fmt.f2(v)} px`, 'gap']]);
      // the slit: one column for each slitlet, one cell for each position
      const top2 = m.t + h1 + 54;
      const legends = {
        match: [{ label: 'position with a trace', color: C.ink, kind: 'dot' }, { label: 'no trace', color: C.model, kind: 'dot' }],
        type: ['OBJECT', 'SKY', 'SIMCAL', 'UNUSED'].map((k) => ({
          label: `${TYPE_LABEL[k]} (${slots.filter((s) => s.type === k).length})`, color: C.type[k], kind: 'dot' })),
        flag: [{ label: 'target, valid', color: C.obj, kind: 'dot' }, { label: 'warning: not converged', color: C.hl, kind: 'dot' },
          { label: 'off target', color: C.unused, kind: 'dot' }, { label: 'saturated', color: C.model, kind: 'dot' },
          { label: 'sky', color: C.sky, kind: 'dot' }],
      };
      const lgs = {};
      let lh = 0;
      Object.entries(legends).forEach(([k, items]) => {
        lgs[k] = legend(fig, items, { x: m.l, y: top2, w }).style('opacity', 0);
        lh = Math.max(lh, lgs[k].node().offsetHeight);
      });
      const gridTop = top2 + lh + 12;
      const gridH = H - m.b - gridTop - 22;
      const cw = w / nGroup;
      const chh = Math.max(2, Math.min(gridH / size, cw * 0.9));
      const dia = svg.append('g').style('opacity', 0);
      const cells = dia.selectAll('rect').data(slots).join('rect')
        .attr('x', (s) => m.l + s.ssn * cw + cw * 0.12).attr('width', cw * 0.76)
        .attr('y', (s) => gridTop + index.get(s.fps) * chh).attr('height', Math.max(chh - 1, 1.5)).attr('rx', 1);
      hover(cells, (s) => [[`slit position ${s.fps}`, s.ssn === 0 || s.ssn === nGroup - 1 ? 'calibration fibers' : `slitlet ${s.ssn}`],
        [TYPE_LABEL[s.type] || s.type, s.name || ''], [(s.flags || []).join(', ').toLowerCase().replace(/_/g, ' ') || (s.trace === null ? '' : 'no flag'), '']]);
      if (small) {
        text(dia, m.l + w / 2, gridTop + size * chh + 18, `calibration fibers, slitlets 1 to ${nGroup - 2}, calibration fibers`,
          { cls: 'note', anchor: 'middle' });
      } else {
        text(dia, m.l, gridTop + size * chh + 18, 'calibration fibers', { cls: 'note' });
        text(dia, m.l + w, gridTop + size * chh + 18, `slitlets 1 to ${nGroup - 2}, then calibration fibers →`, { cls: 'note', anchor: 'end' });
      }
      const empty = slots.filter((s) => s.trace === null);
      const marks = dia.append('g');
      empty.forEach((s) => {
        const n = slots.filter((q) => q.ssn === s.ssn).length;  // the label goes below the last cell of its column
        text(marks, m.l + s.ssn * cw + cw / 2, gridTop + n * chh + 16, `${s.fps}`, { anchor: 'middle', cls: 'note' })
          .style('fill', C.model).style('font-weight', 700);
      });
      st = { dia, cells, lgs, marks };
    }
    function update(i, dur) {
      const s = st;
      fade(s.dia, i >= 1, dur);
      const FLAGC = { NONE: C.grid, SKY: C.sky, SIMCAL: C.simcal, WARN: C.hl, SAT: C.model, OFF: C.unused, OBJECT: C.obj };
      const color = (q) => {
        if (i <= 1) return q.trace === null ? C.model : C.ink;
        if (i === 2) return C.type[q.type] || C.grid;
        return FLAGC[flag(q)];
      };
      s.cells.interrupt().transition().duration(dur).attr('fill', color)
        .attr('fill-opacity', (q) => (i === 3 && (q.type === 'SKY' || q.type === 'SIMCAL') ? 0.35 : 1));
      fade(s.lgs.match, i === 1, dur);
      fade(s.lgs.type, i === 2, dur);
      fade(s.lgs.flag, i === 3, dur);
      fade(s.marks, i === 1, dur);
    }
    return { render, update };
  }

  // ================================================================== 6. wavelengths
  function secWave(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 60 : 66, r: 14, t: 12, b: 48 };
      const w = W - m.l - m.r;
      const ih = Math.min(w * 0.42, H * 0.3);
      const full = { r0: 0, r1: d.ny, c0: 0, c1: d.nx };
      const crop = viewOf(d.img.crop);
      const end = viewOf(d.img.arc);
      // upper panel: the comb frame; then one slit end at the native scale, in the arc-lamp frame and in the comb frame
      const top = svg.append('g');
      const det = detector(top, m.l, m.t, w, ih, full);
      det.image(d.img.comb, 'inferno');
      det.inner.append('rect').attr('x', crop.r0).attr('y', crop.c0).attr('width', crop.r1 - crop.r0)
        .attr('height', crop.c1 - crop.c0).attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 2).attr('class', 'nscale');
      const adet = detector(top, m.l, m.t, w, ih, end);
      adet.g.style('opacity', 0);
      adet.image(d.img.arc, 'inferno', true);
      const endComb = adet.image(d.img.arc_comb, 'inferno', true).style('opacity', 0);
      adet.over.append('rect').attr('x', 1).attr('width', w - 2).attr('y', adet.py(d.x - 3.2)).attr('height', adet.py(d.x + 3.2) - adet.py(d.x - 3.2))
        .attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 1.5);
      const label = text(top, m.l + 6, m.t + 16, '', { cls: 'img-note halo-text' });
      const dx = d3.scaleLinear().domain([0, d.ny]).range([m.l, m.l + w]);
      const cyTop = d3.scaleLinear().domain([0, d.nx]).range([m.t, m.t + ih]);
      const axB = axisBottom(top, dx, m.t + ih, small ? 4 : 8);
      const axL = axisLeft(top, cyTop, m.l, 4);
      text(top, 14, m.t + ih / 2, 'column', { anchor: 'middle', rotate: true });
      const top2 = m.t + ih + 56;
      const yW = H - m.b - 6;
      // lower area, first state: the comb at a gap between two slitlets, at the native scale
      const lowA = svg.append('g');
      const zh = H - top2 - 40;
      const z = detector(lowA, m.l, top2, w, zh, crop);
      z.image(d.img.crop, 'inferno', true);
      axisBottom(lowA, d3.scaleLinear().domain([crop.r0, crop.r1]).range([m.l, m.l + w]), top2 + zh, small ? 4 : 8);
      axisLeft(lowA, d3.scaleLinear().domain([crop.c0, crop.c1]).range([top2, top2 + zh]), m.l, 4);
      text(lowA, m.l + 4, top2 - 8, 'detail: native pixels; each dot is one comb line in one fiber', { cls: 'panel-title' });
      text(lowA, m.l + w, top2 + zh + 38, 'row (dispersion) →', { anchor: 'end' });
      // lower area, second state: the arc spectrum of the calibration fiber and its lines
      const lam = d3.scaleLinear().domain([d.wave[0], d.wave[d.wave.length - 1]]).range([m.l, m.l + w]);
      const h2 = (yW - 60) - top2;
      const lowB = svg.append('g').style('opacity', 0);
      const ys = d3.scaleSqrt().domain([0, d3.max(d.arc)]).range([top2 + h2, top2]);
      const rows = d3.range(d.arc.length);
      lowB.append('path').attr('d', linePath(dx, ys, rows, d.arc.map((v) => Math.max(v, 0)))).attr('fill', 'none')
        .attr('stroke', C.ink).attr('stroke-width', 1);
      text(lowB, m.l + 4, top2 - 10, small ? `arc spectrum, calibration fiber ${d.fps}` : `arc spectrum of calibration fiber ${d.fps} (square-root scale)`,
        { cls: 'panel-title' });
      const conn = lowB.append('g');
      conn.selectAll('line').data(d.ident.pix).join('line').attr('x1', (q) => dx(q)).attr('y1', top2 + h2 + 4)
        .attr('x2', (q, i) => lam(d.ident.wave[i])).attr('y2', yW - 8).attr('stroke', C.mark).attr('stroke-width', 1);
      axisBottom(lowB, lam, yW, small ? 4 : 7, d3.format('d'));
      text(lowB, m.l + w, yW + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      hover(conn.selectAll('line'), (q) => {
        const i = d.ident.pix.indexOf(q);
        return [[`${fmt.f3(d.ident.wave[i])} Å`, `row ${fmt.f1(q)}`], [`${fmt.pm(d.ident.res[i], 2)} px`, 'against the final wavelengths']];
      });
      // lower area, third state: the arc and the comb of the same fiber in a part of the detector
      const lowC = svg.append('g').style('opacity', 0);
      const [z0, z1] = d.zoom;
      const xz = d3.scaleLinear().domain([z0, z1]).range([m.l, m.l + w]);
      const hc = (H - m.b - top2 - 34) / 2;
      const zr = d3.range(z0, z1 + 1);
      const part = (a) => zr.map((r) => Math.max(a[r], 0));
      const arcZ = part(d.arc);
      const combZ = part(d.comb);
      const ya = d3.scaleSqrt().domain([0, d3.max(arcZ)]).range([top2 + hc, top2 + 14]);
      const yc = d3.scaleSqrt().domain([0, d3.max(combZ)]).range([top2 + 2 * hc + 34, top2 + hc + 48]);
      lowC.append('path').attr('d', linePath(xz, ya, zr, arcZ)).attr('fill', 'none').attr('stroke', C.ink).attr('stroke-width', 1.2);
      lowC.append('path').attr('d', linePath(xz, yc, zr, combZ)).attr('fill', 'none').attr('stroke', C.simcal).attr('stroke-width', 1.2);
      const inZoom = d.ident.pix.map((q, i) => ({ q, wv: d.ident.wave[i], amp: d.arc[Math.round(q)] }))
        .filter((o) => o.q > z0 + 8 && o.q < z1 - 8);
      inZoom.forEach((o) => lowC.append('line').attr('x1', xz(o.q)).attr('x2', xz(o.q)).attr('y1', top2 + hc + 2)
        .attr('y2', top2 + hc + 10).attr('stroke', C.mark).attr('stroke-width', 1.5));
      // labels of the strongest lines that do not collide
      const placed = [];
      inZoom.slice().sort((a, b) => b.amp - a.amp).forEach((o) => {
        if (placed.length >= (small ? 4 : 8) || placed.some((q) => Math.abs(xz(q) - xz(o.q)) < 62)) return;
        placed.push(o.q);
        text(lowC, xz(o.q), top2 + hc + 26, `${fmt.f1(o.wv)} Å`, { anchor: 'middle', cls: 'note' }).style('fill', C.mark);
      });
      d.comb_lines.pix.filter((q) => q > z0 && q < z1).forEach((q) => lowC.append('line').attr('x1', xz(q)).attr('x2', xz(q))
        .attr('y1', top2 + 2 * hc + 36).attr('y2', top2 + 2 * hc + 42).attr('stroke', C.simcal).attr('stroke-width', 1.2));
      axisBottom(lowC, xz, top2 + 2 * hc + 44, small ? 4 : 8);
      text(lowC, m.l + 4, top2 + 4, `arc lamp, fiber ${d.fps}: lines with known wavelengths`, { cls: 'panel-title' });
      text(lowC, m.l + 4, top2 + hc + 46, 'comb, same fiber: each line gets a wavelength', { cls: 'panel-title' });
      text(lowC, m.l + w, H - 6, 'row →', { anchor: 'end' });
      // the comb lines of the three arms against the fit of their wavenumbers
      const et = svg.append('g').style('opacity', 0);
      let lgE = null;
      if (d.etalon) {
        const ser = d.etalon.series;
        const itemsE = ser.map((s) => ({ label: `${s.arm} arm: ${fmt.int(s.n)} ${small ? 'lines' : 'comb lines with arc wavelengths'}`,
          color: C.arm[s.arm], kind: 'dot' }));
        const lh = legendHeight(fig, itemsE, w - 16);
        const t0 = m.t + lh + 44;
        const xe = d3.scaleLinear().domain([d3.min(ser, (s) => s.range[0]) - 60, d3.max(ser, (s) => s.range[1]) + 60]).range([m.l, m.l + w]);
        const lim = Math.max(5 * d.etalon.rms, d3.quantile(ser.flatMap((s) => s.res.map(Math.abs)).sort(d3.ascending), 0.97));
        const ye = d3.scaleLinear().domain([-lim, lim]).range([H - m.b, t0 + 16 * ser.length + 8]).clamp(true);
        gridY(et, ye, m.l, m.l + w, 5);
        axisLeft(et, ye, m.l, 5);
        axisBottom(et, xe, H - m.b, small ? 4 : 8, d3.format('d'));
        et.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', ye(0)).attr('y2', ye(0)).attr('stroke', C.axis);
        ser.forEach((s, k) => {
          // faint: the single calibration fibers; strong: each line, the median of the fibers, as in the fit
          et.append('path').attr('d', dotsPath(xe, ye, s.wave, s.res)).attr('stroke', C.arm[s.arm]).attr('stroke-width', 2)
            .attr('stroke-linecap', 'round').attr('opacity', s.med_wave ? 0.18 : 0.55);
          if (s.med_wave) {  // filled: the lines that the fit keeps; open: the lines beyond 4 robust sigma
            const kept = (j) => !s.med_kept || s.med_kept[j];
            et.append('path').attr('d', dotsPath(xe, ye, s.med_wave, s.med_res.map((v, j) => (kept(j) ? v : null))))
              .attr('stroke', C.arm[s.arm]).attr('stroke-width', 3.4).attr('stroke-linecap', 'round');
            et.append('g').selectAll('circle').data(d3.range(s.med_wave.length).filter((j) => !kept(j))).join('circle')
              .attr('cx', (j) => xe(s.med_wave[j])).attr('cy', (j) => ye(s.med_res[j])).attr('r', 2.6).attr('fill', 'none')
              .attr('stroke', C.arm[s.arm]).attr('stroke-width', 1.2);
          }
          et.append('rect').attr('x', xe(s.range[0])).attr('width', xe(s.range[1]) - xe(s.range[0])).attr('y', t0 + 16 * k)
            .attr('height', 8).attr('rx', 2).attr('fill', C.arm[s.arm]);
        });
        text(et, m.l + 4, t0 - 10, small ? 'comb lines against the fit (pixels)' : 'comb lines against the fit (pixels): median of the fibers (open: rejected; faint: single fibers); bars: arc lines',
          { cls: 'panel-title' });
        text(et, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
        lgE = legend(fig, itemsE, { x: m.l + 8, y: 8, w: w - 16 }).style('opacity', 0);
      }
      // one comb line in every fiber: its row along the slit
      const sl = svg.append('g').style('opacity', 0);
      const panels = [d.slit.lrs].concat(d.slit.hrs ? [d.slit.hrs] : []);
      const ph = (H - m.t - m.b - 30 - 56 * (panels.length - 1)) / panels.length;
      panels.forEach((q, k) => {
        const t0 = m.t + 30 + k * (ph + 56);
        const xs = d3.scaleLinear().domain([0, d3.max(q.fps) + 1]).range([m.l, m.l + w]);
        const vals = q.row.filter((v) => v !== null);
        const yr = d3.scaleLinear().domain(d3.extent(vals)).nice().range([t0 + ph, t0]);
        gridY(sl, yr, m.l, m.l + w, 4);
        axisLeft(sl, yr, m.l, 4);
        axisBottom(sl, xs, t0 + ph, small ? 4 : 8);
        sl.append('path').attr('d', dotsPath(xs, yr, q.fps, q.row)).attr('stroke', k ? C.spec.HR : C.ink).attr('stroke-width', 2.6)
          .attr('stroke-linecap', 'round');
        text(sl, m.l + 4, t0 - 10, small ? `${q.label}: row of one comb line (pixels)` : `${q.label}: row of the comb line at ${fmt.f1(q.wave)} Å in every fiber (pixels from the median)`,
          { cls: 'panel-title' });
      });
      text(sl, m.l + w, H - m.b + 40, 'slit position →', { anchor: 'end' });
      // residuals of the comb lines of a sample of fibers
      const resG = svg.append('g').style('opacity', 0);
      // the y range holds 99% of the residuals; the few beyond it are not drawn (a note gives their number)
      const absRes = d.res.res.filter((v) => v !== null).map(Math.abs).sort(d3.ascending);
      const lim = Math.max(0.05, d3.quantile(absRes, 0.99));
      const yr = d3.scaleLinear().domain([-lim, lim]).nice().range([H - m.b, m.t + 30]);
      const inR = (v) => v !== null && Math.abs(v) <= yr.domain()[1];
      gridY(resG, yr, m.l, m.l + w, 6);
      axisLeft(resG, yr, m.l, 6);
      axisBottom(resG, dx, H - m.b, small ? 4 : 8);
      resG.append('path').attr('d', dotsPath(dx, yr, d.res.pix, d.res.res.map((v) => (inR(v) ? v : null))))
        .attr('stroke', C.ink).attr('stroke-width', 1.8).attr('stroke-linecap', 'round').attr('opacity', 0.25);
      // the running median and the 16-84% range of the residuals along the rows
      const nbin = 30;
      const bw = (dx.domain()[1] - dx.domain()[0]) / nbin;
      const runs = d3.range(nbin).map((b) => {
        const v = d.res.res.filter((r, i) => r !== null && d.res.pix[i] >= dx.domain()[0] + b * bw
          && d.res.pix[i] < dx.domain()[0] + (b + 1) * bw).sort(d3.ascending);
        return v.length >= 30 ? [dx.domain()[0] + (b + 0.5) * bw, d3.quantile(v, 0.16), d3.quantile(v, 0.5), d3.quantile(v, 0.84)] : null;
      }).filter((q) => q);
      resG.append('path').attr('d', d3.area().x((q) => dx(q[0])).y0((q) => yr(q[1])).y1((q) => yr(q[3]))(runs))
        .attr('fill', C.model).attr('fill-opacity', 0.22);
      resG.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yr(0)).attr('y2', yr(0)).attr('stroke', C.axis);
      resG.append('path').attr('d', d3.line().x((q) => dx(q[0])).y((q) => yr(q[2]))(runs)).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2.2);
      const nOutR = d.res.res.filter((v) => v !== null && !inR(v)).length;
      if (nOutR) text(resG, m.l + w - 4, H - m.b - 8, `${nOutR} of ${absRes.length} beyond the panel`, { anchor: 'end', cls: 'note' });
      text(resG, m.l + 4, m.t + 14, small ? 'residual of each comb line (pixels)' : 'residual of each comb line against the final wavelengths (pixels)',
        { cls: 'panel-title' });
      text(resG, m.l + w, H - m.b + 40, 'row →', { anchor: 'end' });
      st = { top, det, adet, endComb, label, axB, axL, dx, cyTop, lowA, lowB, lowC, et, lgE, sl, resG, full, end, small };
    }
    function update(i, dur) {
      const s = st;
      fade(s.top, i <= 2, dur);
      fade(s.det.g, i === 0, dur);
      fade(s.adet.g, i === 1 || i === 2, dur);
      fade(s.endComb, i === 2, dur);
      fade(s.lowA, i === 0, dur);
      fade(s.lowB, i === 1, dur);
      fade(s.lowC, i === 2, dur);
      fade(s.et, i === 3, dur);
      if (s.lgE) fade(s.lgE, i === 3, dur);
      fade(s.sl, i === 4, dur);
      fade(s.resG, i === 5, dur);
      s.label.text(['comb frame: comb lines in all fibers (small image)', 'arc-lamp frame, one end of the slit',
        'comb frame, the same end of the slit'][i] || '');
      const v = i === 0 ? s.full : s.end;
      s.axB.transition().duration(dur).call(d3.axisBottom(s.dx.copy().domain([v.r0, v.r1])).ticks(s.small ? 4 : 8)
        .tickSizeOuter(0).tickSize(4));
      s.axL.transition().duration(dur).call(d3.axisLeft(s.cyTop.copy().domain([v.c0, v.c1])).ticks(4).tickSizeOuter(0).tickSize(4));
    }
    return { render, update };
  }

  // ================================================================== 7. halo and cosmic rays
  function secHalo(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 62 : 70, r: 14, t: 52, b: 52 };
      const w = W - m.l - m.r;
      // the points of the halo fit: the sky fibers of several exposures of the night (faint), the means in bins
      const more = d.halo.more || [];
      const bins = d.halo.bins || [];
      const nExp = d.halo.n_exp || 1;
      const itemsH = [{ label: nExp > 1 ? `sky fibers of ${nExp} exposures` : 'sky fibers of the example', color: C.sky, kind: 'dot' }]
        .concat(bins.length ? [{ label: 'mean in a bin', color: C.ink, kind: 'dot' }] : [])
        .concat([{ label: `halo: ${d.t.c1_pct}% of the nearest neighbor`, color: C.model }]);
      m.t = Math.max(m.t, legendHeight(fig, itemsH, w - 16) + 32);
      const halo = svg.append('g');
      const pts = d.halo.points.concat(more);
      const h1 = (H - m.t - m.b) * 0.56;
      const x = d3.scaleLinear().domain([0, d3.max(pts, (q) => q.x) * 1.05]).range([m.l, m.l + w]);
      // the y range holds 99% of the points, the means and the line; the few points beyond it are not drawn
      const ysorted = pts.map((q) => q.y).sort(d3.ascending);
      const yEnd = d.halo.offset + d.halo.c1 * x.domain()[1];
      const yLo = Math.min(d3.quantile(ysorted, 0.005), d3.min(bins, (b) => b[1] - b[2]) ?? 0, d.halo.offset);
      const yHi = Math.max(d3.quantile(ysorted, 0.995), d3.max(bins, (b) => b[1] + b[2]) ?? 0, yEnd);
      const y = d3.scaleLinear().domain([yLo, yHi]).nice().range([m.t + h1, m.t]);
      const inside = (q) => q.y >= y.domain()[0] && q.y <= y.domain()[1];
      gridY(halo, y, m.l, m.l + w, 5);
      axisLeft(halo, y, m.l, 5);
      axisBottom(halo, x, m.t + h1, small ? 4 : 8, d3.format('~s'));
      text(halo, m.l + w, m.t + h1 + 40, small ? 'light of the neighbors (e⁻ per row) →' : 'light of the neighbors, with the weights of the halo profile (e⁻ per row) →', { anchor: 'end' });
      text(halo, 14, m.t + h1 / 2, small ? 'counts above the sky' : 'counts above the sky model (e⁻ per row)', { anchor: 'middle', rotate: true });
      const line = halo.append('line').attr('x1', x(0)).attr('x2', x(x.domain()[1])).attr('y1', y(d.halo.offset))
        .attr('y2', y(d.halo.offset + d.halo.c1 * x.domain()[1])).attr('stroke', C.model).attr('stroke-width', 2).style('opacity', 0);
      const shown = pts.filter(inside);
      const dots = halo.append('g').selectAll('circle').data(shown).join('circle').attr('cx', (q) => x(q.x))
        .attr('cy', (q) => y(q.y)).attr('r', more.length ? 2.6 : 4.5).attr('fill', C.sky)
        .attr('fill-opacity', more.length ? 0.45 : 1);
      hover(dots, (q) => [[`${fmt.f1(q.y)} e⁻`, 'above the sky model'], [`${fmt.int(Math.round(q.x))} e⁻`, 'light of the neighbors']]);
      const binG = halo.append('g');
      bins.forEach(([bx, by, be, bn]) => {
        binG.append('line').attr('x1', x(bx)).attr('x2', x(bx)).attr('y1', y(by - be)).attr('y2', y(by + be))
          .attr('stroke', C.ink).attr('stroke-width', 2);
        const c = binG.append('circle').attr('cx', x(bx)).attr('cy', y(by)).attr('r', 5.5).attr('fill', C.ink)
          .attr('stroke', C.surface).attr('stroke-width', 1.5);
        hover(c, () => [[`${fmt.f2(by)} ± ${fmt.f2(be)} e⁻`, 'mean above the sky model'], [`${bn} sky fibers`, '']]);
      });
      const nOut = pts.length - shown.length;
      if (nOut) text(halo, m.l + w - 4, m.t + h1 - 8, `${nOut} of ${pts.length} points beyond the panel`, { anchor: 'end', cls: 'note' });
      const nl = itemsH.length;
      const lgH = [nl - 1, nl].map((k) => legend(fig, itemsH.slice(0, k), { x: m.l + 8, y: 6, w: w - 16 }).style('opacity', 0));
      // the halo profile
      const prof = svg.append('g').style('opacity', 0);
      const t2 = m.t + h1 + 78;
      const h2 = H - m.b - t2;
      const xp = d3.scaleLinear().domain([0.5, d3.max(d.halo.d)]).range([m.l, m.l + w]);
      const floor = 1e-3;
      const yp = d3.scaleLog().domain([floor, 1.3]).range([t2 + h2, t2]).clamp(true);
      gridY(prof, yp, m.l, m.l + w, 3);
      axisLeft(prof, yp, m.l, 3, (v) => (Math.log10(v) % 1 === 0 ? `${d3.format('~g')(v * 100)}%` : ''));
      axisBottom(prof, xp, t2 + h2, small ? 6 : 12);
      prof.append('path').attr('d', linePath(xp, yp, d.halo.d, d.halo.weight.map((v) => Math.max(v, floor)))).attr('fill', 'none')
        .attr('stroke', C.model).attr('stroke-width', 2);
      prof.selectAll('circle').data(d.halo.nodes[0]).join('circle').attr('cx', (v) => xp(v)).attr('cy', (v, i) => yp(Math.max(d.halo.nodes[1][i], floor)))
        .attr('r', 3.5).attr('fill', C.model).attr('stroke', C.surface).attr('stroke-width', 1.2);
      text(prof, m.l + 4, t2 - 10, small ? 'halo profile (relative to one pitch)' : 'halo profile: light from a neighbor, relative to one fiber pitch', { cls: 'panel-title' });
      text(prof, m.l + w, t2 + h2 + 40, 'distance (fiber pitches) →', { anchor: 'end' });
      // cosmic ray: image cut-out and the spectrum around the hit
      const cr = svg.append('g').style('opacity', 0);
      const ih = Math.min((H - m.t - m.b) * 0.34, w * 0.5);
      const im = d.img.cr;
      const det = detector(cr, m.l, m.t, w, ih, viewOf(im));
      det.image(im, 'inferno', true);
      det.over.append('rect').attr('fill', 'none').attr('stroke', C.ov).attr('stroke-width', 1.5)
        .attr('x', det.px(d.cr.row - 0.5)).attr('width', det.px(d.cr.row + 1.5) - det.px(d.cr.row - 0.5)).attr('y', 1).attr('height', ih - 2);
      text(cr, m.l, m.t - 10, small ? `fiber ${d.cr.fps}, native pixels near row ${d.cr.row}`
        : `science exposure, fiber ${d.cr.fps}: native pixels around row ${d.cr.row}`, { cls: 'panel-title' });
      const itemsC = [{ label: 'spectrum', color: C.ink }, { label: `local median, ${d.t.width} rows`, color: C.muted },
        { label: `broad median, ${d.t.wide} rows`, color: C.mark }, { label: 'flagged rows', color: C.model, kind: 'dot' }];
      // a legend that wraps (phones) takes the place of the axis title row; the panel ends higher
      const lhC = legendHeight(fig, itemsC, w - 16);
      const wrapC = lhC > legendHeight(fig, itemsC.slice(0, 1), w - 16);
      const bC = wrapC ? lhC + 46 : m.b;
      const t3 = m.t + ih + 46;
      const h3 = H - bC - t3;
      const xs = d3.scaleLinear().domain(d3.extent(d.cr.rows)).range([m.l, m.l + w]);
      const fl = d.cr.flux.filter((v) => v !== null);
      const ys = d3.scaleLinear().domain([Math.min(0, d3.min(fl)), d3.max(fl) * 1.08]).nice().range([t3 + h3, t3]);
      gridY(cr, ys, m.l, m.l + w, 4);
      axisLeft(cr, ys, m.l, h3 < 120 ? 2 : 4, d3.format('~s'));
      axisBottom(cr, xs, t3 + h3, small ? 4 : 8, d3.format('d'))  // no labels at the ends: they meet the y axis or the edge
        .selectAll('.tick').filter((v) => xs(v) - m.l < 20 || m.l + w - xs(v) < 20).remove();
      cr.append('path').attr('d', linePath(xs, ys, d.cr.rows, d.cr.cont)).attr('fill', 'none').attr('stroke', C.mark).attr('stroke-width', 2);
      cr.append('path').attr('d', linePath(xs, ys, d.cr.rows, d.cr.near)).attr('fill', 'none').attr('stroke', C.muted).attr('stroke-width', 2);
      cr.append('path').attr('d', linePath(xs, ys, d.cr.rows, d.cr.flux)).attr('fill', 'none').attr('stroke', C.ink).attr('stroke-width', 1.2);
      const hits = d.cr.rows.map((r, i) => ({ r, v: d.cr.flux[i], hit: d.cr.hit[i] })).filter((q) => q.v !== null);
      cr.selectAll('circle').data(hits).join('circle').attr('cx', (q) => xs(q.r)).attr('cy', (q) => ys(q.v))
        .attr('r', (q) => (q.hit ? 5 : 2.2)).attr('fill', (q) => (q.hit ? C.model : C.ink))
        .attr('stroke', C.surface).attr('stroke-width', (q) => (q.hit ? 1.5 : 0));
      text(cr, m.l + 4, t3 - 10, `${small ? 'spectrum' : 'extracted spectrum'}, before the test (e⁻ per row)`, { cls: 'panel-title' });
      const peak = hits.filter((q) => q.hit).reduce((a, b) => (b.v > a.v ? b : a));
      callout(cr, xs(peak.r), ys(peak.v), 34, 14, 'cosmic ray');
      text(cr, m.l + w, H - bC + 40, 'row →', { anchor: 'end' });
      const lgC = legend(fig, itemsC, { x: m.l + 8, y: wrapC ? H - lhC - 2 : H - 22, w: w - 16 });
      st = { halo, line, lgH, prof, cr, lgC };
    }
    function update(i, dur) {
      const s = st;
      fade(s.halo, i <= 1, dur);
      s.lgH.forEach((l, k) => fade(l, k === i, dur));
      fade(s.line, i === 1, dur);
      fade(s.prof, i === 1, dur);
      fade(s.cr, i === 2, dur);
      fade(s.lgC, i === 2, dur);
    }
    return { render, update };
  }

  // ================================================================== 8. sky
  function secSky(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 62 : 70, r: 14, t: 52, b: 52 };
      const w = W - m.l - m.r;
      const itemsF = [{ label: 'sky fiber, this exposure', color: C.sky, kind: 'ring' }, { label: 'applied: sky fiber', color: C.sky, kind: 'dot' },
        { label: 'applied: target', color: C.obj, kind: 'dot' }];
      m.t = Math.max(m.t, legendHeight(fig, itemsF, w - 16) + 32);
      // the sky model around one line
      const ms = svg.append('g');
      const allW = d.master.points.flatMap((q) => q.w);
      const allF = d.master.points.flatMap((q) => q.f);
      const x = d3.scaleLinear().domain(d3.extent(d.master.w)).range([m.l, m.l + w]);
      const y = d3.scaleLinear().domain([Math.min(0, d3.min(allF)), d3.max(allF.concat(d.master.f)) * 1.06]).nice()
        .range([H - m.b, m.t]);
      gridY(ms, y, m.l, m.l + w, 5);
      axisLeft(ms, y, m.l, 5, d3.format('~s'));
      axisBottom(ms, x, H - m.b, small ? 4 : 6, d3.format('.1f'));
      text(ms, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      text(ms, 14, (m.t + H - m.b) / 2, 'e⁻ per pixel', { anchor: 'middle', rotate: true });
      ms.append('path').attr('d', dotsPath(x, y, allW, allF)).attr('stroke', C.sky).attr('stroke-width', 4)
        .attr('stroke-linecap', 'round').attr('opacity', 0.8);
      // the model in the color of the text: it must stand out from the pixels of the sky fibers
      const spline = ms.append('path').attr('d', linePath(x, y, d.master.w, d.master.f)).attr('fill', 'none')
        .attr('stroke', C.ink).attr('stroke-width', 2.2).style('opacity', 0);
      const itemsM = [{ label: `pixels of ${d.master.points.length} sky fibers`, color: C.sky, kind: 'dot' },
        { label: 'B-spline sky model', color: C.ink }];
      const lgM = [1, 2].map((k) => legend(fig, itemsM.slice(0, k), { x: m.l + 8, y: 8, w: w - 16 }).style('opacity', 0));
      // shift and throughput of each fiber
      const fc = svg.append('g').style('opacity', 0);
      const gap = 56;
      const h1 = (H - m.t - m.b - gap) / 2;
      const f = d.fibers;
      const xf = d3.scaleLinear().domain([0, d3.max(f.fps) + 1]).range([m.l, m.l + w]);
      const meas = d.measured.filter((q) => q.v !== null && q.ve !== null);
      const skyIdx = d3.range(f.fps.length).filter((i) => f.type[i] === 'SK');
      const objIdx = d3.range(f.fps.length).filter((i) => f.type[i] === 'OB');
      const yv = d3.scaleLinear().domain(d3.extent(meas.flatMap((q) => [q.v - q.ve, q.v + q.ve]).concat(f.shift.filter((v) => v !== null))))
        .nice().range([m.t + h1, m.t]);
      const scales = f.scale.filter((v, i) => v !== null && f.type[i] !== 'SI');
      const ya = d3.scaleLinear().domain([d3.quantile(scales.slice().sort(d3.ascending), 0.005), d3.quantile(scales.slice().sort(d3.ascending), 0.995)])
        .nice().range([H - m.b, H - m.b - h1]).clamp(true);
      [[yv, 'sky-line shift of each fiber (pixels)', m.t], [ya, small ? 'sky throughput / lamp flat' : 'sky throughput of each fiber against its lamp flat', H - m.b - h1]]
        .forEach(([yy, lab, t0]) => {
          gridY(fc, yy, m.l, m.l + w, 4);
          axisLeft(fc, yy, m.l, 4);
          text(fc, m.l + 4, t0 - 10, lab, { cls: 'panel-title' });
        });
      axisBottom(fc, xf, m.t + h1, small ? 5 : 10);
      axisBottom(fc, xf, H - m.b, small ? 5 : 10);
      text(fc, m.l + w, H - m.b + 40, 'slit position →', { anchor: 'end' });
      const pick = (idx, a) => [idx.map((i) => f.fps[i]), idx.map((i) => a[i])];
      [[yv, f.shift, 'v', 've'], [ya, f.scale, 'a', 'ae']].forEach(([yy, applied, key, ekey]) => {
        fc.append('path').attr('d', dotsPath(xf, yy, ...pick(objIdx, applied))).attr('stroke', C.obj).attr('stroke-width', 3)
          .attr('stroke-linecap', 'round').attr('opacity', 0.55);
        const mm = d.measured.filter((q) => q[key] !== null && q[ekey] !== null);
        fc.append('g').selectAll('line').data(mm).join('line').attr('x1', (q) => xf(q.fps)).attr('x2', (q) => xf(q.fps))
          .attr('y1', (q) => yy(q[key] - q[ekey])).attr('y2', (q) => yy(q[key] + q[ekey])).attr('stroke', C.sky).attr('stroke-width', 1).attr('opacity', 0.7);
        const open = fc.append('g').selectAll('circle').data(mm).join('circle').attr('cx', (q) => xf(q.fps)).attr('cy', (q) => yy(q[key]))
          .attr('r', 3.4).attr('fill', C.surface).attr('stroke', C.sky).attr('stroke-width', 1.4);
        hover(open, (q) => [[`${fmt.f3(q[key])} ± ${fmt.f3(q[ekey])}`, 'this exposure'], [`slit position ${q.fps}`, 'sky fiber']]);
        fc.append('path').attr('d', dotsPath(xf, yy, ...pick(skyIdx, applied))).attr('stroke', C.sky).attr('stroke-width', 5)
          .attr('stroke-linecap', 'round');
      });
      const lgF = legend(fig, itemsF, { x: m.l + 8, y: 6, w: w - 16 });
      // the sky throughput against the distance from the field center
      const ed = svg.append('g').style('opacity', 0);
      const rad = f.radius || [];
      const inField = d3.range(f.fps.length).filter((i) => rad[i] != null && f.scale[i] !== null && f.type[i] !== 'SI');
      const prof = d.profile || { r: [], t: [] };
      const xr = d3.scaleLinear().domain([0, (d3.max(inField, (i) => rad[i]) || 1) * 1.03]).range([m.l, m.l + w]);
      const levels = inField.map((i) => f.scale[i]).concat(prof.t).sort(d3.ascending);
      const ye = d3.scaleLinear().domain([d3.quantile(levels, 0.005), d3.quantile(levels, 0.998)]).nice()
        .range([H - m.b, m.t]).clamp(true);
      gridY(ed, ye, m.l, m.l + w, 5);
      axisLeft(ed, ye, m.l, 5);
      axisBottom(ed, xr, H - m.b, small ? 5 : 7, d3.format('.1f'));
      text(ed, m.l + w, H - m.b + 40, 'distance from the field center (degrees) →', { anchor: 'end' });
      text(ed, 14, (m.t + H - m.b) / 2, 'sky throughput / lamp flat', { anchor: 'middle', rotate: true });
      const objR = inField.filter((i) => f.type[i] === 'OB');
      ed.append('path').attr('d', dotsPath(xr, ye, objR.map((i) => rad[i]), objR.map((i) => f.scale[i]))).attr('stroke', C.obj)
        .attr('stroke-width', 3).attr('stroke-linecap', 'round').attr('opacity', 0.55);
      const measR = d.measured.filter((q) => q.a !== null && q.ae !== null && q.r != null);
      ed.append('g').selectAll('line').data(measR).join('line').attr('x1', (q) => xr(q.r)).attr('x2', (q) => xr(q.r))
        .attr('y1', (q) => ye(q.a - q.ae)).attr('y2', (q) => ye(q.a + q.ae)).attr('stroke', C.sky).attr('stroke-width', 1).attr('opacity', 0.7);
      const rings = ed.append('g').selectAll('circle').data(measR).join('circle').attr('cx', (q) => xr(q.r)).attr('cy', (q) => ye(q.a))
        .attr('r', 3.4).attr('fill', C.surface).attr('stroke', C.sky).attr('stroke-width', 1.4);
      hover(rings, (q) => [[`${fmt.f3(q.a)} ± ${fmt.f3(q.ae)}`, 'this exposure'], [`${fmt.f2(q.r)} degrees from the center`, 'sky fiber']]);
      ed.append('path').attr('d', linePath(xr, ye, prof.r, prof.t)).attr('fill', 'none').attr('stroke', C.model).attr('stroke-width', 2.2);
      const lgE = legend(fig, [{ label: 'sky fiber, this exposure', color: C.sky, kind: 'ring' }, { label: 'applied: target', color: C.obj, kind: 'dot' },
        { label: 'profile of the night', color: C.model }], { x: m.l + 8, y: 6, w: w - 16 });
      // the sky continuum across the field
      const fm = svg.append('g').style('opacity', 0);
      const g = d.field;
      const title = text(fm, 0, 16, small ? 'sky continuum against the model' : 'continuum of each sky fiber against the sky model', { cls: 'panel-title' });
      const layout = (t0) => {
        const sz = Math.min(w, H - t0 - m.b - 8);
        return { top: t0, size: sz, ox: m.l + (w - sz) / 2, bw: Math.min(200, sz * 0.5) };
      };
      let L = layout(m.t);
      const stack = title.node().getComputedTextLength() + 16 > L.size - L.bw;
      if (stack) L = layout(m.t + 28);
      title.attr('x', L.ox);
      const ext = d3.max(g.tx.concat(g.ty, g.x, g.y), (v) => Math.abs(v)) * 1.08;
      const mx = d3.scaleLinear().domain([ext, -ext]).range([L.ox, L.ox + L.size]);
      const my = d3.scaleLinear().domain([-ext, ext]).range([L.top + L.size, L.top]);
      // the color range leaves out the few fibers with a source of their own (they are not in the fit)
      const dl = d3.quantile(g.delta.filter((v) => v !== null).map(Math.abs).sort(d3.ascending), 0.95);
      const col = d3.scaleDiverging(d3.piecewise(d3.interpolateLab, [C.divNeg, C.divMid, C.divPos])).domain([-dl, 0, dl]).clamp(true);
      axisBottom(fm, mx, L.top + L.size, 5);
      axisLeft(fm, my, L.ox, 5);
      text(fm, L.ox + L.size, L.top + L.size + 40, 'ΔRA cos Dec (degrees; east to the left)', { anchor: 'end' });
      text(fm, L.ox - 40, L.top + L.size / 2, 'ΔDec (degrees)', { anchor: 'middle', rotate: true });
      fm.append('path').attr('d', dotsPath(mx, my, g.tx, g.ty)).attr('stroke', C.unused).attr('stroke-width', 2.2)
        .attr('stroke-linecap', 'round').attr('opacity', 0.5);
      const sky = d3.range(g.x.length).filter((i) => g.delta[i] !== null);
      const fd = fm.selectAll('circle').data(sky).join('circle').attr('cx', (i) => mx(g.x[i])).attr('cy', (i) => my(g.y[i]))
        .attr('r', small ? 4.5 : 6).attr('fill', (i) => col(g.delta[i])).attr('stroke', C.surface).attr('stroke-width', 1.5);
      hover(fd, (i) => [[`${fmt.pm(g.delta[i], 1)}%`, 'of the sky continuum'], [g.used[i] ? 'in the fit of the plane' : 'not in the fit', '']]);
      // the direction of the gradient: toward the brighter sky
      const gl = Math.hypot(g.g[0], g.g[1]);
      if (gl > 0) {
        const ux = g.g[0] / gl;
        const uy = g.g[1] / gl;
        const len = ext * 0.42;
        const id = uid('arrow');
        fm.append('marker').attr('id', id).attr('viewBox', '0 0 10 10').attr('refX', 9).attr('refY', 5).attr('markerWidth', 7)
          .attr('markerHeight', 7).attr('orient', 'auto').append('path').attr('d', 'M0,0L10,5L0,10z').attr('fill', C.ink);
        fm.append('line').attr('x1', mx(-ux * len)).attr('y1', my(-uy * len)).attr('x2', mx(ux * len)).attr('y2', my(uy * len))
          .attr('stroke', C.ink).attr('stroke-width', 2.2).attr('marker-end', `url(#${id})`);
        text(fm, mx(ux * len), my(uy * len) + (uy > 0 ? -10 : 20), `+${d.t.gradient}% per degree`, { anchor: 'middle', cls: 'note halo-text' })
          .style('fill', C.ink).style('font-weight', 600);
      }
      const gid = uid('grad');
      const grad = fm.append('linearGradient').attr('id', gid);
      [0, 0.5, 1].forEach((q) => grad.append('stop').attr('offset', q).attr('stop-color', col(-dl + 2 * dl * q)));
      const by = stack ? 28 : 12;
      fm.append('rect').attr('x', L.ox + L.size - L.bw).attr('y', by).attr('width', L.bw).attr('height', 8).attr('fill', `url(#${gid})`);
      text(fm, L.ox + L.size - L.bw, by + 22, `${minus(fmt.f1(-dl))}%`, { cls: 'note' });
      text(fm, L.ox + L.size, by + 22, `+${fmt.f1(dl)}%`, { anchor: 'end', cls: 'note' });
      // sky subtraction of one target
      const sub = svg.append('g').style('opacity', 0);
      const xs = d3.scaleLinear().domain(d3.extent(d.star.w)).range([m.l, m.l + w]);
      const after = d.star.after.filter((v) => v !== null).sort(d3.ascending);
      const hi = Math.max(d3.quantile(d.star.sky.filter((v) => v !== null).sort(d3.ascending), 0.9) * 2.2, d3.quantile(after, 0.995) * 1.3);
      const ysb = d3.scaleLinear().domain([Math.min(0, d3.quantile(after, 0.005) * 1.3), hi]).nice().range([H - m.b, m.t]);
      const clipId = uid('clip');
      sub.append('clipPath').attr('id', clipId).append('rect').attr('x', m.l).attr('y', m.t).attr('width', w).attr('height', H - m.t - m.b);
      gridY(sub, ysb, m.l, m.l + w, 5);
      axisLeft(sub, ysb, m.l, 5, d3.format('~s'));
      axisBottom(sub, xs, H - m.b, small ? 4 : 8, d3.format('d'));
      const cl = sub.append('g').attr('clip-path', `url(#${clipId})`);
      cl.append('path').attr('d', linePath(xs, ysb, d.star.w, d.star.before)).attr('fill', 'none').attr('stroke', C.unused).attr('stroke-width', 1.2);
      cl.append('path').attr('d', linePath(xs, ysb, d.star.w, d.star.sky)).attr('fill', 'none').attr('stroke', C.sky).attr('stroke-width', 1.2);
      // the error of the spectrum after the subtraction: larger where the sky is bright
      const band = d.star.w.map((v, i) => [v, d.star.after[i], d.star.err[i]]).filter((q) => q[0] !== null && q[1] !== null && q[2] !== null);
      cl.append('path').attr('d', d3.area().x((q) => xs(q[0])).y0((q) => ysb(q[1] - q[2])).y1((q) => ysb(q[1] + q[2]))(band))
        .attr('fill', C.ink).attr('fill-opacity', 0.16);
      cl.append('path').attr('d', linePath(xs, ysb, d.star.w, d.star.after)).attr('fill', 'none').attr('stroke', C.ink).attr('stroke-width', 1.4);
      text(sub, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      text(sub, 14, (m.t + H - m.b) / 2, 'e⁻ per pixel', { anchor: 'middle', rotate: true });
      const lgS = legend(fig, [{ label: 'before', color: C.unused }, { label: 'sky model', color: C.sky },
        { label: 'after the sky subtraction (band: ±1 error)', color: C.ink }], { x: m.l + 8, y: 8, w: w - 16 });
      st = { ms, spline, lgM, fc, lgF, ed, lgE, fm, sub, lgS };
    }
    function update(i, dur) {
      const s = st;
      fade(s.ms, i <= 1, dur);
      s.lgM.forEach((l, k) => fade(l, k === i, dur));
      fade(s.spline, i === 1, dur);
      fade(s.fc, i === 2, dur);
      fade(s.lgF, i === 2, dur);
      fade(s.ed, i === 3, dur);
      fade(s.lgE, i === 3, dur);
      fade(s.fm, i === 4, dur);
      fade(s.sub, i === 5, dur);
      fade(s.lgS, i === 5, dur);
    }
    return { render, update };
  }

  // ================================================================== 9. zero point and barycentric correction
  function secZero(fig, d) {
    let st;
    const ex = d.exposures;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 60 : 66, r: 24, t: 34, b: 52 };
      const w = W - m.l - m.r;
      const itemsD = [{ label: 'comb in the calibration fibers', color: C.simcal, kind: 'dot' },
        { label: 'sky lines', color: C.sky, kind: 'dot' }, { label: 'applied zero point', color: C.mark, kind: 'dot' }];
      m.t = Math.max(m.t, legendHeight(fig, itemsD, w - 16) + 22);
      // the exposures of the night against time
      const dr = svg.append('g');
      const gapO = 76;  // room for the axis label of the upper panel and the title of the lower panel
      const hT = (H - m.t - m.b - gapO) * 0.64;
      const hO = H - m.t - m.b - gapO - hT;
      const ut = d3.extent(ex, (e) => e.ut);
      const x = d3.scaleLinear().domain([ut[0] - 0.3, ut[1] + 0.3]).range([m.l, m.l + w]);
      const all = ex.flatMap((e) => [['comb', 'comb_err'], ['sky', 'sky_err'], ['applied', 'applied_err']]
        .filter(([k]) => e[k] !== null).flatMap(([k, ek]) => [e[k] - (e[ek] || 0), e[k] + (e[ek] || 0)]));
      const y = d3.scaleLinear().domain(d3.extent(all.concat([0]))).nice().range([m.t + hT, m.t]);
      gridY(dr, y, m.l, m.l + w, 5);
      axisLeft(dr, y, m.l, 5);
      axisBottom(dr, x, m.t + hT, small ? 4 : 8, (v) => `${v}h`);
      dr.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', y(0)).attr('y2', y(0)).attr('stroke', C.axis);
      // the note goes under the line when the line is at the top of the panel, next to the legend
      const top0 = y(0) - m.t < 20;
      text(dr, top0 ? m.l + 6 : m.l + w - 4, y(0) + (top0 ? 15 : -6), 'wavelengths of the calibration',
        { anchor: top0 ? 'start' : 'end', cls: 'note halo-text' });
      text(dr, m.l + w, m.t + hT + 40, 'time (UT) →', { anchor: 'end' });
      text(dr, 14, m.t + hT / 2, 'zero point (km/s)', { anchor: 'middle', rotate: true });
      const series = (key, ekey, color, shift, name) => {
        const g = dr.append('g');
        const rows = ex.filter((e) => e[key] !== null);
        g.selectAll('line').data(rows.filter((e) => e[ekey] !== null)).join('line').attr('x1', (e) => x(e.ut) + shift)
          .attr('x2', (e) => x(e.ut) + shift).attr('y1', (e) => y(e[key] - e[ekey])).attr('y2', (e) => y(e[key] + e[ekey]))
          .attr('stroke', color).attr('stroke-width', 1.3);
        const dots = g.selectAll('circle').data(rows).join('circle').attr('cx', (e) => x(e.ut) + shift).attr('cy', (e) => y(e[key]))
          .attr('r', 4.5).attr('fill', color).attr('stroke', C.surface).attr('stroke-width', 1.5);
        hover(dots, (e) => [[`${fmt.pm(e[key], 2)} ± ${fmt.f2(e[ekey] || 0)} km/s`, name], [`${e.frame.slice(9, 11)}:${e.frame.slice(11, 13)} UT`, `${e.exptime} s`]]);
        return g;
      };
      const gComb = series('comb', 'comb_err', C.simcal, -4, 'comb drift');
      const gSky = series('sky', 'sky_err', C.sky, 0, 'sky lines').style('opacity', 0);
      const gApp = series('applied', 'applied_err', C.mark, 4, 'applied').style('opacity', 0);
      const main = ex.find((e) => e.main);
      if (main && main.comb !== null) {
        dr.append('circle').attr('cx', x(main.ut) - 4).attr('cy', y(main.comb)).attr('r', 10).attr('fill', 'none')
          .attr('stroke', C.ov).attr('stroke-width', 2.2);
      }
      const lgD = [1, 2, 3].map((k) => legend(fig, itemsD.slice(0, k), { x: m.l + 8, y: 8, w: w - 16 }).style('opacity', 0));
      // lower panel: the offset between the sky lines and the comb, and its estimate for each exposure
      const off = dr.append('g').style('opacity', 0);
      const tO = m.t + hT + gapO;
      const rows = ex.filter((e) => e.sky !== null && e.comb !== null).map((e) => ({ ...e, d: e.sky - e.comb, de: Math.hypot(e.sky_err || 0, e.comb_err || 0) }));
      const est = ex.filter((e) => e.offset !== null);
      if (rows.length) {
        const yo = d3.scaleLinear().domain(d3.extent(rows.flatMap((e) => [e.d - e.de, e.d + e.de]).concat(est.map((e) => e.offset)))).nice()
          .range([tO + hO, tO]);
        gridY(off, yo, m.l, m.l + w, 3);
        axisLeft(off, yo, m.l, 3);
        axisBottom(off, x, tO + hO, small ? 4 : 8, (v) => `${v}h`);
        off.selectAll('line.e').data(rows).join('line').attr('class', 'e').attr('x1', (e) => x(e.ut)).attr('x2', (e) => x(e.ut))
          .attr('y1', (e) => yo(e.d - e.de)).attr('y2', (e) => yo(e.d + e.de)).attr('stroke', C.ink2).attr('stroke-width', 1.1);
        off.selectAll('circle').data(rows).join('circle').attr('cx', (e) => x(e.ut)).attr('cy', (e) => yo(e.d)).attr('r', 3.6)
          .attr('fill', C.ink2).attr('stroke', C.surface).attr('stroke-width', 1.2);
        off.append('path').attr('d', linePath(x, yo, est.map((e) => e.ut), est.map((e) => e.offset))).attr('fill', 'none')
          .attr('stroke', C.mark).attr('stroke-width', 2.2);
        text(off, m.l + 4, tO - 10, small ? 'sky lines − comb (km/s); line: estimate' : 'offset: sky lines minus comb (km/s); line: estimate of the Gaussian process',
          { cls: 'panel-title' });
      }
      // the comb drift along the slit in the example
      const sl = svg.append('g').style('opacity', 0);
      if (d.sim.length) {
        // the calibration fibers are at the two ends of the slit: the axis shows the ends and leaves out the middle
        const midX = d3.mean(d3.extent(d.sim, (q) => q.x));
        const lowX = d.sim.filter((q) => q.x < midX).map((q) => q.x);
        const highX = d.sim.filter((q) => q.x >= midX).map((q) => q.x);
        const pad = 14;
        const xLow = d3.scaleLinear().domain([d3.min(lowX) - pad, d3.max(lowX) + pad]).range([m.l + 8, m.l + w * 0.34]);
        const xHigh = d3.scaleLinear().domain([d3.min(highX) - pad, d3.max(highX) + pad]).range([m.l + w * 0.66, m.l + w - 8]);
        const xs = (v) => (v < midX ? xLow(v) : xHigh(v));
        // without the constant of each fiber (the same in every exposure of the night), if the night gives it
        const hasC = d.sim.some((q) => q.c !== null && q.c !== undefined);
        const vc = (q) => (hasC && q.c !== null && q.c !== undefined ? q.v - q.c : q.v);
        const ysl = d3.scaleLinear().domain(d3.extent(d.sim.flatMap((q) => [q.v, vc(q) - q.e, vc(q) + q.e]))).nice()
          .range([H - m.b, m.t + 26]);
        gridY(sl, ysl, m.l, m.l + w, 5);
        axisLeft(sl, ysl, m.l, 5);
        [xLow, xHigh].forEach((sc) => sl.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`)
          .call(d3.axisBottom(sc).ticks(3).tickSizeOuter(0).tickSize(4)));
        text(sl, m.l + w * 0.5, H - m.b + 18, 'science fibers', { anchor: 'middle', cls: 'note' });
        if (d.line && d.line.slope !== null) {
          const at = (v) => d.line.v0 + d.line.slope * (v - d.line.x0);
          const a = d3.max(lowX);
          const b = d3.min(highX);
          [[d3.min(lowX) - pad, a, null], [a, b, '5 4'], [b, d3.max(highX) + pad, null]].forEach(([u, v, dash]) => sl.append('line')
            .attr('x1', xs(u)).attr('x2', xs(v)).attr('y1', ysl(at(u))).attr('y2', ysl(at(v))).attr('stroke', C.model)
            .attr('stroke-width', 2).attr('stroke-dasharray', dash));
        }
        if (hasC) {
          sl.append('g').selectAll('circle').data(d.sim).join('circle').attr('cx', (q) => xs(q.x)).attr('cy', (q) => ysl(q.v))
            .attr('r', 4).attr('fill', 'none').attr('stroke', C.simcal).attr('stroke-width', 1.2).attr('opacity', 0.6);
        }
        sl.selectAll('line.e').data(d.sim).join('line').attr('class', 'e').attr('x1', (q) => xs(q.x)).attr('x2', (q) => xs(q.x))
          .attr('y1', (q) => ysl(vc(q) - q.e)).attr('y2', (q) => ysl(vc(q) + q.e)).attr('stroke', C.simcal).attr('stroke-width', 1.3);
        const sd = sl.append('g').selectAll('circle').data(d.sim).join('circle').attr('cx', (q) => xs(q.x)).attr('cy', (q) => ysl(vc(q)))
          .attr('r', 5).attr('fill', C.simcal).attr('stroke', C.surface).attr('stroke-width', 1.5);
        hover(sd, (q) => [[`${fmt.pm(vc(q), 2)} ± ${fmt.f2(q.e)} km/s`, `${q.n} comb lines`],
          ...(hasC && q.c !== null ? [[`${fmt.pm(q.c, 2)} km/s`, 'constant of the fiber']] : []), [`slit position ${q.fps}`, 'calibration fiber']]);
        text(sl, m.l + 4, m.t + 12, small ? 'comb drift of each calibration fiber (km/s)'
          : (hasC ? 'comb drift of each calibration fiber (open: with the constant of the fiber; km/s)'
            : 'comb drift of each calibration fiber of the example (km/s)'), { cls: 'panel-title' });
        text(sl, m.l + w, H - m.b + 40, 'column of the fiber (position on the slit) →', { anchor: 'end' });
      }
      // the tilt of the wavelength scale along an arm
      const tl = svg.append('g').style('opacity', 0);
      let lgT = null;
      let noTilt = null;
      if (d.tilts.length) {
        const itemsT = [{ label: 'slope of the sky lines', color: C.sky, kind: 'dot' }, { label: 'comb slope (level shifted)', color: C.simcal },
          { label: 'applied tilt, ±1 sigma', color: C.mark }];
        const lh = legendHeight(fig, itemsT, w - 16);
        const curves = d.tilts.filter((q) => q.curve.length);
        const np = d.tilts.length + (curves.length ? 1 : 0);
        const t0 = lh + 34;
        const ph = (H - t0 - m.b - 54 * (np - 1)) / np;
        d.tilts.forEach((q, k) => {
          const top = t0 + k * (ph + 54);
          const e = q.exposures;
          const ap = e.filter((r) => r.applied !== null);
          const shift = d3.mean(ap, (r) => r.applied) - d3.mean(e.filter((r) => r.comb !== null), (r) => r.comb);
          const vals = e.flatMap((r) => (r.sky !== null ? [r.sky - (r.sky_err || 0), r.sky + (r.sky_err || 0)] : []))
            .concat(ap.flatMap((r) => [r.applied - (r.applied_err || 0), r.applied + (r.applied_err || 0)]));
          const yt = d3.scaleLinear().domain(d3.extent(vals)).nice().range([top + ph, top]);
          gridY(tl, yt, m.l, m.l + w, 4);
          axisLeft(tl, yt, m.l, 4);
          axisBottom(tl, x, top + ph, small ? 4 : 8, (v) => `${v}h`);
          tl.append('path').attr('d', d3.area().x((r) => x(r.ut)).y0((r) => yt(r.applied - (r.applied_err || 0)))
            .y1((r) => yt(r.applied + (r.applied_err || 0)))(ap)).attr('fill', C.mark).attr('fill-opacity', 0.18);
          tl.append('path').attr('d', linePath(x, yt, ap.map((r) => r.ut), ap.map((r) => r.applied))).attr('fill', 'none')
            .attr('stroke', C.mark).attr('stroke-width', 2.2);
          const cs = e.filter((r) => r.comb !== null);
          tl.append('path').attr('d', linePath(x, yt, cs.map((r) => r.ut), cs.map((r) => r.comb + shift))).attr('fill', 'none')
            .attr('stroke', C.simcal).attr('stroke-width', 1.6).attr('stroke-dasharray', '4 3');
          const sk = e.filter((r) => r.sky !== null);
          tl.append('g').selectAll('line').data(sk).join('line').attr('x1', (r) => x(r.ut)).attr('x2', (r) => x(r.ut))
            .attr('y1', (r) => yt(r.sky - (r.sky_err || 0))).attr('y2', (r) => yt(r.sky + (r.sky_err || 0))).attr('stroke', C.sky).attr('stroke-width', 1.2);
          const dots = tl.append('g').selectAll('circle').data(sk).join('circle').attr('cx', (r) => x(r.ut)).attr('cy', (r) => yt(r.sky)).attr('r', 4.2)
            .attr('fill', C.sky).attr('stroke', C.surface).attr('stroke-width', 1.4);
          hover(dots, (r) => [[`${fmt.pm(r.sky, 2)} ± ${fmt.f2(r.sky_err || 0)}`, 'slope of the sky lines'],
            [`${fmt.pm(r.applied, 2)} ± ${fmt.f2(r.applied_err || 0)}`, 'applied tilt']]);
          text(tl, m.l + 4, top - 10, `${q.arm} arm: tilt of the wavelength scale (km/s per 1000 Å)`, { cls: 'panel-title' });
        });
        if (curves.length) {
          const top = t0 + d.tilts.length * (ph + 54);
          const xc = d3.scaleLinear().domain(d3.extent(curves.flatMap((q) => q.curve.map((r) => r.w)))).nice().range([m.l, m.l + w]);
          const yc = d3.scaleLinear().domain(d3.extent(curves.flatMap((q) => q.curve.flatMap((r) => [r.v - r.e, r.v + r.e])))).nice().range([top + ph, top]);
          gridY(tl, yc, m.l, m.l + w, 4);
          axisLeft(tl, yc, m.l, 4);
          axisBottom(tl, xc, top + ph, small ? 4 : 8, d3.format('d'));
          tl.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yc(0)).attr('y2', yc(0)).attr('stroke', C.axis);
          curves.forEach((q) => {
            tl.append('path').attr('d', linePath(xc, yc, q.curve.map((r) => r.w), q.curve.map((r) => r.v))).attr('fill', 'none')
              .attr('stroke', C.arm[q.arm]).attr('stroke-width', 2);
            tl.append('g').selectAll('line').data(q.curve).join('line').attr('x1', (r) => xc(r.w)).attr('x2', (r) => xc(r.w))
              .attr('y1', (r) => yc(r.v - r.e)).attr('y2', (r) => yc(r.v + r.e)).attr('stroke', C.arm[q.arm]).attr('stroke-width', 1.2);
            tl.append('g').selectAll('circle').data(q.curve).join('circle').attr('cx', (r) => xc(r.w)).attr('cy', (r) => yc(r.v)).attr('r', 4)
              .attr('fill', C.arm[q.arm]).attr('stroke', C.surface).attr('stroke-width', 1.4);
          });
          text(tl, m.l + 4, top - 10, small ? 'curve of the night (km/s)' : 'curve of the night: sky-line offsets beyond a straight line (km/s)',
            { cls: 'panel-title' });
          text(tl, m.l + w, top + ph + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
        } else text(tl, m.l + w, H - m.b + 40, 'time (UT) →', { anchor: 'end' });
        lgT = legend(fig, itemsT, { x: m.l + 8, y: 8, w: w - 16 }).style('opacity', 0);
      } else {
        noTilt = fig.append('div').attr('class', 'missing').style('opacity', 0).text('The products of this reduction have no tilt correction.');
      }
      // the barycentric correction of each fiber
      const bm = svg.append('g').style('opacity', 0);
      const title = text(bm, 0, 16, 'barycentric correction of each fiber', { cls: 'panel-title' });
      const layout = (t0) => {
        const sz = Math.min(w, H - t0 - m.b - 8);
        return { top: t0, size: sz, ox: m.l + (w - sz) / 2, bw: Math.min(200, sz * 0.5) };
      };
      let L = layout(m.t);
      const stack = title.node().getComputedTextLength() + 16 > L.size - L.bw;
      if (stack) L = layout(m.t + 28);
      title.attr('x', L.ox);
      const f = d.fibers;
      const ext = d3.max(f.x.concat(f.y), (v) => Math.abs(v)) * 1.08;
      const mx = d3.scaleLinear().domain([ext, -ext]).range([L.ox, L.ox + L.size]);
      const my = d3.scaleLinear().domain([-ext, ext]).range([L.top + L.size, L.top]);
      const bc = d3.max(f.bc, (v) => Math.abs(v));
      const col = d3.scaleDiverging(d3.piecewise(d3.interpolateLab, [C.divNeg, C.divMid, C.divPos])).domain([-bc, 0, bc]);
      axisBottom(bm, mx, L.top + L.size, 5);
      axisLeft(bm, my, L.ox, 5);
      text(bm, L.ox + L.size, L.top + L.size + 40, 'ΔRA cos Dec (degrees; east to the left)', { anchor: 'end' });
      text(bm, L.ox - 40, L.top + L.size / 2, 'ΔDec (degrees)', { anchor: 'middle', rotate: true });
      const fd = bm.selectAll('circle.f').data(d3.range(f.x.length)).join('circle').attr('class', 'f').attr('cx', (i) => mx(f.x[i]))
        .attr('cy', (i) => my(f.y[i])).attr('r', small ? 2.6 : 3.6).attr('fill', (i) => col(f.bc[i]));
      hover(fd, (i) => [[`${fmt.pm(f.bc[i], 0)} m/s`, 'from the field center'], [TYPE_LABEL[{ OB: 'OBJECT', SK: 'SKY' }[f.type[i]]] || '', '']]);
      const gid = uid('grad');
      const grad = bm.append('linearGradient').attr('id', gid);
      [0, 0.5, 1].forEach((q) => grad.append('stop').attr('offset', q).attr('stop-color', col(-bc + 2 * bc * q)));
      const by = stack ? 28 : 12;
      bm.append('rect').attr('x', L.ox + L.size - L.bw).attr('y', by).attr('width', L.bw).attr('height', 8).attr('fill', `url(#${gid})`);
      text(bm, L.ox + L.size - L.bw, by + 22, `${minus(fmt.int(Math.round(-bc)))}`, { cls: 'note' });
      text(bm, L.ox + L.size, by + 22, `+${fmt.int(Math.round(bc))} m/s`, { anchor: 'end', cls: 'note' });
      st = { dr, gSky, gApp, lgD, off, sl, tl, lgT, noTilt, bm };
    }
    function update(i, dur) {
      const s = st;
      fade(s.dr, i <= 2, dur);
      fade(s.gSky, i >= 1 && i <= 2, dur);
      fade(s.gApp, i === 2, dur);
      fade(s.off, i === 2, dur);
      s.lgD.forEach((l, k) => fade(l, k === i, dur));
      fade(s.sl, i === 3, dur);
      fade(s.tl, i === 4, dur);
      if (s.lgT) fade(s.lgT, i === 4, dur);
      if (s.noTilt) fade(s.noTilt, i === 4, dur);
      fade(s.bm, i === 5, dur);
    }
    return { render, update };
  }

  // ================================================================== 10. final spectra
  const ARMS = ['blue', 'green', 'red'];
  function secSpectra(fig, d) {
    let st;
    const hasRv = !!d.gaia;
    const SPECS = ['HR', 'LRA', 'LRB'].filter((k) => hasRv && d.gaia[k]);
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 60 : 68, r: 14, t: 34, b: 52 };
      const w = W - m.l - m.r;
      const itemsA = ARMS.filter((a) => d.stars[0].arms.some((q) => q.arm === a)).map((a) => ({ label: `${a} arm`, color: C.arm[a] }));
      m.t = Math.max(m.t, legendHeight(fig, itemsA, w - 16) + 37);
      const wl = d3.extent(d.stars[0].arms.flatMap((a) => a.w.filter((v) => v !== null)));
      const x = d3.scaleLinear().domain(wl).range([m.l, m.l + w]);
      const q99 = (a, q = 0.995) => d3.quantile(a.filter((v) => v !== null).sort(d3.ascending), q);
      // the brightest target in the three arms
      const one = svg.append('g');
      const s0 = d.stars[0];
      const y = d3.scaleLinear().domain([0, d3.max(s0.arms, (a) => q99(a.f)) * 1.12]).nice().range([H - m.b, m.t]);
      gridY(one, y, m.l, m.l + w, 5);
      axisLeft(one, y, m.l, 5);
      axisBottom(one, x, H - m.b, small ? 4 : 8, d3.format('d'));
      // samples per screen pixel of the wavelength axis: the spectra are averaged to that
      const per = (a) => Math.max(1, Math.floor(a.w.length / Math.max(1, x(d3.max(a.w)) - x(d3.min(a.w)))));
      const nBin = d3.max(d.stars.flatMap((q) => q.arms.map(per)));
      s0.arms.forEach((a) => one.append('path').attr('d', linePath(x, y, ...binned(a.w, a.f, nBin))).attr('fill', 'none')
        .attr('stroke', C.arm[a.arm]).attr('stroke-width', 1.1));
      text(one, m.l + 4, m.t - 12, small ? `slit position ${s0.fps}, S/N ${d.t.star_snr}` : `slit position ${s0.fps}: S/N ${d.t.star_snr} per pixel in the green arm`,
        { cls: 'panel-title' });
      text(one, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      const perPoint = nBin * (d.bin || 1);
      if (perPoint > 1) text(one, m.l, H - m.b + 40, `mean of ${perPoint} pixels per point`, { cls: 'note' });
      text(one, 14, (m.t + H - m.b) / 2, small ? 'counts per s and Å' : 'counts per second and Å (median of the green arm: 1)', { anchor: 'middle', rotate: true });
      const lgA = legend(fig, itemsA, { x: m.l + 8, y: 8, w: w - 16 });
      // three targets
      const three = svg.append('g').style('opacity', 0);
      const gap = 26;
      const hh = (H - m.t - m.b - 2 * gap) / 3;
      d.stars.forEach((s, j) => {
        const t0 = m.t + j * (hh + gap);
        const top = d3.max(s.arms, (a) => q99(a.f, 0.99)) * 1.25;
        const yy = d3.scaleLinear().domain([-0.6 * top, top]).range([t0 + hh, t0]);  // noise at sky lines has both signs
        const id = uid('clip');
        three.append('clipPath').attr('id', id).append('rect').attr('x', m.l).attr('y', t0).attr('width', w).attr('height', hh);
        gridY(three, yy, m.l, m.l + w, 3);
        axisLeft(three, yy, m.l, 3);
        const g = three.append('g').attr('clip-path', `url(#${id})`);
        s.arms.forEach((a) => g.append('path').attr('d', linePath(x, yy, ...binned(a.w, a.sky, nBin))).attr('fill', 'none')
          .attr('stroke', C.unused).attr('stroke-width', 0.9).attr('opacity', 0.35));
        // the error of the spectrum (band: ±1 error), larger at the strong sky lines
        if (s.arms.every((a) => a.err)) {
          s.arms.forEach((a) => {
            const [bw, bf] = binned(a.w, a.f, nBin);
            const [, bv] = binned(a.w, a.err.map((v) => (v === null ? null : v * v)), nBin);
            const band = bw.map((v, i) => [v, bf[i], bv[i] === null ? null : Math.sqrt(bv[i] / nBin)])
              .filter((q) => q[0] !== null && q[1] !== null && q[2] !== null);
            g.append('path').attr('d', d3.area().x((q) => x(q[0])).y0((q) => yy(q[1] - q[2])).y1((q) => yy(q[1] + q[2]))(band))
              .attr('fill', C.arm[a.arm]).attr('fill-opacity', 0.25);
          });
        }
        s.arms.forEach((a) => g.append('path').attr('d', linePath(x, yy, ...binned(a.w, a.f, nBin))).attr('fill', 'none')
          .attr('stroke', C.arm[a.arm]).attr('stroke-width', 1.1));
        const sn = s.arms.map((a) => a.snr).join(', ');
        text(three, m.l + 4, t0 - 5, small ? `position ${s.fps}: S/N ${sn}` : `slit position ${s.fps}: S/N ${sn} (${s.arms.map((a) => a.arm).join(', ')})`,
          { cls: 'note' });
      });
      axisBottom(three, x, H - m.b, small ? 4 : 8, d3.format('d'));
      text(three, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      if (perPoint > 1) text(three, m.l, H - m.b + 40, `mean of ${perPoint} pixels per point; band: ±1 error; gray: the subtracted sky`, { cls: 'note' });
      // S/N of all targets in the three arms
      const sn = svg.append('g').style('opacity', 0);
      const lo = 0.1;
      const hi = d3.max(ARMS.flatMap((a) => (d.snr[a] || []).filter((v) => v !== null))) * 1.3;
      const xs = d3.scaleLog().domain([lo, hi]).range([m.l, m.l + w]).clamp(true);
      const nb = small ? 18 : 28;
      const e0 = Math.log10(lo);
      const de = (Math.log10(hi) - e0) / nb;
      const edges = d3.range(nb + 1).map((k) => e0 + k * de);
      const hist = ARMS.filter((a) => d.snr[a]).map((a) => {
        const n = new Array(nb).fill(0);
        d.snr[a].filter((q) => q !== null).forEach((q) => {
          n[Math.max(0, Math.min(nb - 1, Math.floor((Math.log10(Math.max(q, lo)) - e0) / de)))] += 1;
        });
        return { arm: a, n };
      });
      const yn = d3.scaleLinear().domain([0, d3.max(hist, (h) => d3.max(h.n)) * 1.08]).nice().range([H - m.b, m.t]);
      gridY(sn, yn, m.l, m.l + w, 5);
      axisLeft(sn, yn, m.l, 5);
      const ticks = [0.1, 0.3, 1, 3, 10, 30, 100, 300].filter((v) => v >= lo && v <= hi);
      sn.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`).call(d3.axisBottom(xs).tickValues(ticks)
        .tickFormat(d3.format('~g')).tickSizeOuter(0).tickSize(4));
      hist.forEach((h) => {
        let p = `M${xs(10 ** edges[0])},${yn(0)}`;
        h.n.forEach((c, k) => { p += `V${yn(c)}H${xs(10 ** edges[k + 1])}`; });
        sn.append('path').attr('d', `${p}V${yn(0)}`).attr('fill', C.arm[h.arm]).attr('fill-opacity', 0.12).attr('stroke', C.arm[h.arm])
          .attr('stroke-width', 1.8);
      });
      text(sn, m.l + 4, m.t - 12, `${d.t.n_obj} targets of the exposure`, { cls: 'panel-title' });
      text(sn, m.l + w, H - m.b + 40, small ? 'S/N per pixel (log scale) →' : 'median S/N per pixel (log scale; values below 0.1 in the first bin) →', { anchor: 'end' });
      text(sn, 14, (m.t + H - m.b) / 2, 'targets', { anchor: 'middle', rotate: true });
      // velocities against Gaia, and repeat exposures: one panel for each spectrograph
      const limit = (spec) => {
        const row = D.s12 && D.s12.rows.find((r) => r.key === 'rv_zero');
        const mk = row && row.marks.find((q) => q.spec === spec);
        return mk && mk.req ? mk.req.hi : null;
      };
      const panels = (key, yKey, title, clipOf, lines) => {
        const g = svg.append('g').style('opacity', 0);
        if (!hasRv) return g;
        const n = SPECS.length;
        const gp = 34;
        const ph = (H - m.t - m.b - gp * (n - 1)) / n;
        const allS = SPECS.flatMap((k) => d[key][k].flatMap((a) => a.snr));
        const xr = d3.scaleLog().domain([Math.max(3, d3.min(allS) * 0.9), d3.max(allS) * 1.1]).range([m.l, m.l + w]).clamp(true);
        const lt = [5, 10, 20, 50, 100, 200, 500].filter((v) => v >= xr.domain()[0] && v <= xr.domain()[1]);
        SPECS.forEach((k, j) => {
          const t0 = m.t + j * (ph + gp);
          const lim = clipOf(k);
          const yy = d3.scaleLinear().domain([-lim, lim]).range([t0 + ph, t0]);
          gridY(g, yy, m.l, m.l + w, 4);
          axisLeft(g, yy, m.l, 4);
          const tl = limit(k);
          if (key === 'gaia' && tl) {
            g.append('rect').attr('x', m.l).attr('width', w).attr('y', yy(tl)).attr('height', yy(-tl) - yy(tl)).attr('fill', C.good)
              .attr('fill-opacity', 0.1);
          }
          g.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yy(0)).attr('y2', yy(0)).attr('stroke', C.axis);
          // a value beyond the panel is not drawn at its edge; the note gives the number of such values
          let nAll = 0, nOut = 0;
          d[key][k].forEach((a) => {
            const yv = a[yKey].map((v) => (v === null || Math.abs(v) > lim ? null : v));
            nAll += a[yKey].filter((v) => v !== null).length;
            nOut += a[yKey].filter((v) => v !== null && Math.abs(v) > lim).length;
            g.append('path').attr('d', dotsPath(xr, yy, a.snr, yv)).attr('stroke', C.arm[a.arm])
              .attr('stroke-width', small ? 3 : 3.6).attr('stroke-linecap', 'round').attr('opacity', 0.6);
          });
          if (nOut) text(g, m.l + w - 4, t0 + ph - 6, `${fmt.int(nOut)} of ${fmt.int(nAll)} beyond ±${lim} km/s`, { anchor: 'end', cls: 'note' });
          if (lines) lines(g, k, xr, yy);
          text(g, m.l + 4, t0 + 14, `${SPEC_LABEL[k]}: ${title(k)}`, { cls: 'note halo-text' }).style('fill', C.ink).style('font-weight', 600);
          if (j === n - 1) {
            g.append('g').attr('class', 'axis').attr('transform', `translate(0,${t0 + ph})`).call(d3.axisBottom(xr).tickValues(lt)
              .tickFormat(d3.format('~g')).tickSizeOuter(0).tickSize(4));
          }
        });
        text(g, m.l + w, H - m.b + 40, 'S/N per pixel (log scale) →', { anchor: 'end' });
        return g;
      };
      const gaia = panels('gaia', 'dv', (k) => {
        const e = d.lines[`${k}_ALL`];
        return e && e.gaia !== null ? `${fmt.int(e.stars)} stars, median ${fmt.pm(e.gaia, 2)} km/s` : 'this work minus Gaia DR4';
      }, (k) => (k === 'HR' ? 3 : 4));
      text(gaia, 14, (m.t + H - m.b) / 2, 'velocity minus Gaia DR4 (km/s)', { anchor: 'middle', rotate: true });
      const rep = panels('pairs', 'd', () => 'difference of two exposures / √2', (k) => (k === 'HR' ? 1 : 4), (g, k, xr, yy) => {
        const e = d.lines[`${k}_ALL`];
        if (!e) return;
        [-1, 1].forEach((sgn) => e.bins.forEach((b) => g.append('line').attr('x1', xr(b.lo)).attr('x2', xr(b.hi))
          .attr('y1', yy(sgn * b.sigma)).attr('y2', yy(sgn * b.sigma)).attr('stroke', C.ink).attr('stroke-width', 2.2)));
      });
      text(rep, 14, (m.t + H - m.b) / 2, 'velocity difference / √2 (km/s)', { anchor: 'middle', rotate: true });
      st = { one, three, sn, gaia, rep, lgA };
    }
    // The steps of the velocities are optional (data-if): the state of a step follows the steps that the page shows.
    const STATES = ['one', 'three', 'sn'].concat(hasRv ? ['gaia', 'rep'] : []);
    function update(i, dur) {
      const s = st;
      const k = STATES[Math.min(i, STATES.length - 1)];
      ['one', 'three', 'sn', 'gaia', 'rep'].forEach((name) => fade(s[name], name === k, dur));
      fade(s.lgA, true, dur);
    }
    return { render, update };
  }

  // ================================================================== 11. flux calibration
  function secFlux(fig, d) {
    let st;
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: small ? 62 : 70, r: 14, t: 70, b: 52 };
      const w = W - m.l - m.r;
      const stars = d.stars;
      const wl = d3.extent(stars.flatMap((s) => s.arms.flatMap((a) => a.w.filter((v) => v !== null))));
      const x = d3.scaleLinear().domain(wl).range([m.l, m.l + w]);
      const span = d3.extent(stars, (s) => s.bp_rp);
      const col = d3.scaleSequential(d3.piecewise(d3.interpolateLab, [C.divNeg, C.divMid, C.divPos])).domain(span);
      const lgd = legend(fig, stars.map((s) => ({ label: `BP−RP ${fmt.f2(s.bp_rp)}`, color: col(s.bp_rp) })), { x: m.l + 8, y: 6, w: w - 16 });
      m.t = Math.max(m.t, lgd.node().offsetHeight + 32);
      const top = (key) => d3.quantile(stars.flatMap((s) => s.arms.flatMap((a) => a[key].filter((v) => v !== null))).sort(d3.ascending), 0.998) * 1.05;
      const spectra = (g, y, key) => stars.forEach((s) => s.arms.forEach((a) => g.append('path').attr('d', linePath(x, y, a.w, a[key]))
        .attr('fill', 'none').attr('stroke', col(s.bp_rp)).attr('stroke-width', 1.2)));
      // counts of the stars
      const counts = svg.append('g').style('opacity', 0);
      const yc = d3.scaleLinear().domain([0, top('counts')]).nice().range([H - m.b, m.t]);
      gridY(counts, yc, m.l, m.l + w, 5);
      axisLeft(counts, yc, m.l, 5);
      axisBottom(counts, x, H - m.b, small ? 4 : 7, d3.format('d'));
      spectra(counts, yc, 'counts');
      text(counts, m.l + 4, m.t - 10, small ? 'counts per s and Å, three arms' : 'counts per second and Å of each star in the three arms (green arm median: 1)', { cls: 'panel-title' });
      text(counts, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      // the sensitivity of the exposure, and of the other exposures of the night
      const sens = svg.append('g').style('opacity', 0);
      const all = d.sens.concat(d.others.flat()).flat().filter((v) => v !== null);
      const ys = d3.scaleLinear().domain([0, d3.quantile(all.sort(d3.ascending), 0.995) * 1.08]).nice().range([H - m.b, m.t]).clamp(true);
      gridY(sens, ys, m.l, m.l + w, 5);
      axisLeft(sens, ys, m.l, 5);
      axisBottom(sens, x, H - m.b, small ? 4 : 7, d3.format('d'));
      d.others.forEach((o) => o.forEach((a) => sens.append('path').attr('d', linePath(x, ys, d.wave, a)).attr('fill', 'none')
        .attr('stroke', C.unused).attr('stroke-width', 1).attr('opacity', 0.55)));
      d.sens.forEach((a, j) => sens.append('path').attr('d', linePath(x, ys, d.wave, a)).attr('fill', 'none')
        .attr('stroke', C.arm[d.arms[j]]).attr('stroke-width', 2.6));
      text(sens, m.l + 4, m.t - 10, small ? 'sensitivity of each arm' : 'sensitivity of each arm: counts per unit of flux (relative)', { cls: 'panel-title' });
      text(sens, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      // the relative flux of the stars, and observed over Gaia XP
      const cal = svg.append('g').style('opacity', 0);
      const gap = 44;
      const h1 = (H - m.t - m.b - gap) * 0.58;
      const h2 = H - m.t - m.b - gap - h1;
      const yf = d3.scaleLinear().domain([0, top('flux')]).nice().range([m.t + h1, m.t]).clamp(true);
      gridY(cal, yf, m.l, m.l + w, 4);
      axisLeft(cal, yf, m.l, 4);
      spectra(cal, yf, 'flux');
      text(cal, m.l + 4, m.t - 10, small ? 'counts / sensitivity (relative flux)' : 'counts over sensitivity: relative flux of each star (median of the green arm: 1)',
        { cls: 'panel-title' });
      const t2 = m.t + h1 + gap;
      const target = +d.t.target / 100;
      const lim = Math.max(0.12, target * 2.4);
      const yr = d3.scaleLinear().domain([1 - lim, 1 + lim]).range([t2 + h2, t2]).clamp(true);
      axisLeft(cal, yr, m.l, 3, d3.format('.2f'));
      axisBottom(cal, x, t2 + h2, small ? 4 : 7, d3.format('d'));
      if (d.band) {
        d.band.forEach((b) => cal.append('path').attr('d', d3.area().x((_, k) => x(b.w[k])).y0((_, k) => yr(b.lo[k]))
          .y1((_, k) => yr(b.hi[k]))(b.w)).attr('fill', C.unused).attr('fill-opacity', 0.35));
      }
      [1 - target, 1 + target].forEach((v) => cal.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yr(v)).attr('y2', yr(v))
        .attr('stroke', C.good).attr('stroke-width', 1.4).attr('stroke-dasharray', '5 4'));
      cal.append('line').attr('x1', m.l).attr('x2', m.l + w).attr('y1', yr(1)).attr('y2', yr(1)).attr('stroke', C.axis);
      stars.forEach((s) => (s.ratio || []).forEach((a) => {
        cal.append('path').attr('d', linePath(x, yr, a.w, a.r)).attr('fill', 'none').attr('stroke', col(s.bp_rp)).attr('stroke-width', 1.5);
      }));
      text(cal, m.l + 4, t2 - 8, `observed / Gaia XP (dashed: ±${d.t.target}%)`, { cls: 'panel-title' });
      text(cal, m.l + w, H - m.b + 40, 'vacuum wavelength (Å) →', { anchor: 'end' });
      const lgS = legend(fig, d.arms.map((a) => ({ label: `${a} arm`, color: C.arm[a] })).concat([{ label: 'other exposures', color: C.unused }]),
        { x: m.l + 8, y: 6, w: w - 16 }).style('opacity', 0);
      st = { counts, sens, cal, lgd, lgS };
    }
    function update(i, dur) {
      const s = st;
      fade(s.counts, i === 0, dur);
      fade(s.sens, i === 1, dur);
      fade(s.cal, i === 2, dur);
      fade(s.lgd, i !== 1, dur);
      fade(s.lgS, i === 1, dur);
    }
    return { render, update };
  }

  // ================================================================== 12. targets
  /* Each row is one target of the table "Targets" (README.md). The track shows the part of the target range
     that a value uses (the build script computes it): 0 is the ideal value and 1 the limit. The state of a row
     and its conditions come from the build script too. */
  const SHAPE = { LRA: d3.symbolCircle, LRB: d3.symbolSquare, HR: d3.symbolDiamond };
  const LANE = { LRA: -1, LRB: 0, HR: 1 };
  const SHORT = { met: 'met', 'met with a condition': 'condition', 'not met': 'not met', 'not measured': 'no value' };
  const symbolOf = (spec, size) => d3.symbol(SHAPE[spec] || d3.symbolCircle, size)();
  function secScore(fig, d) {
    let st;
    const byKey = new Map(d.rows.map((r) => [r.key, r]));
    const groups = d.groups.map((g) => ({ ...g, keys: g.keys.filter((k) => byKey.has(k)) })).filter((g) => g.keys.length);
    const rows = groups.flatMap((g) => g.keys.map((k) => byKey.get(k)));
    const groupOf = (key) => groups.findIndex((g) => g.keys.includes(key));
    const last = groups.length + 1;
    const inputs = Array.from(new Set(rows.flatMap((r) => r.marks.map((q) => q.input || '')))).filter(Boolean);
    const open = (q) => q.upper || (q.input && inputs.indexOf(q.input) > 0);
    const targetOf = (r, q) => (r.target[q.spec === 'HR' ? 'HRS' : 'LRS'] || 'no target').replace('chi^2', 'χ²');
    const tip = (r, q) => [[q.text, q.label + (q.group ? `, ${q.group}` : '')]].concat(q.input ? [[`with ${q.input}`, '']] : [])
      .concat(q.n ? [[fmt.int(q.n), r.unit === 'km/s' || r.key.startsWith('err') ? 'pairs or stars' : 'values']] : [])
      .concat([[targetOf(r, q), 'target']]);
    function render() {
      const { svg, W, H, small } = svgFor(fig);
      const m = { l: 14, r: 14, t: 66 };
      const items = Object.keys(SHAPE).map((k) => ({ label: SPEC_LABEL[k], color: C.spec[k], kind: 'dot' }))
        .concat([{ label: 'target range', color: C.good }]);
      const lg = legend(fig, items, { x: m.l, y: 8, w: W - 2 * m.l });
      m.t = 8 + lg.node().offsetHeight + 34;  // the legend wraps on phones
      // the label column is as wide as the longest label (measured), within limits
      const probe = svg.append('text').attr('class', 'note').style('font-weight', 600);
      const longest = d3.max(rows, (r) => probe.text(r.label).node().getComputedTextLength());
      probe.remove();
      // a narrow figure gets the short names of the states, so that the labels and the tracks do not overlap
      const tight = !small && longest + 14 > W - 176 - 150;
      const short = small || tight;
      const valW = small ? 0 : (tight ? 96 : 176);
      const labW = small ? 0 : Math.min(longest + 14, W - valW - 110);
      // compact: only the rows of the current group, when all rows leave too little room for the detail figure
      const compact = small || labW < longest + 14 || H - m.t - rows.length * 36 - 34 < 380;
      const rowH = small ? Math.min(42, (H - m.t - 8) / rows.length) : 36;
      const x0 = m.l + labW + (small ? 0 : 10);
      const x1 = W - m.r - valW - (small ? 0 : 14);
      const bx = d3.scaleLinear().domain([0, 1.5]).range([x0, x1]).clamp(true);
      const card = svg.append('g');
      const head = card.append('g');
      text(head, x0, m.t - 8, 'ideal', { anchor: 'start', cls: 'note' });
      text(head, bx(1), m.t - 8, 'limit', { anchor: 'middle', cls: 'note' });
      if (!small) text(head, W - m.r, m.t - 8, 'state', { anchor: 'end', cls: 'note' });
      const rowG = card.selectAll('g.row').data(rows).join('g').attr('class', 'row');
      rowG.each(function (r) {
        const g = d3.select(this);
        const ty = small ? 26 : rowH / 2;
        const lab = text(g, m.l, small ? 12 : ty + 4, r.label, { cls: 'note' }).style('font-weight', 600).style('fill', C.ink);
        // a label that is still longer than its column is compressed to the column
        if (!small && lab.node().getComputedTextLength() > labW - 8) {
          lab.attr('textLength', Math.max(40, labW - 8)).attr('lengthAdjust', 'spacingAndGlyphs');
        }
        g.append('rect').attr('x', bx(0)).attr('width', bx(1) - bx(0)).attr('y', ty - 9).attr('height', 18)
          .attr('rx', 3).attr('fill', C.good).attr('fill-opacity', 0.2);
        g.append('rect').attr('x', bx(1)).attr('width', bx(1.5) - bx(1)).attr('y', ty - 9).attr('height', 18)
          .attr('rx', 3).attr('fill', C.grid).attr('fill-opacity', 0.6);
        g.append('line').attr('x1', bx(1)).attr('x2', bx(1)).attr('y1', ty - 12).attr('y2', ty + 12).attr('stroke', C.good)
          .attr('stroke-width', 2);
        const shown = r.marks.filter((q) => q.budget !== null);
        const marks = g.selectAll('path.m').data(shown).join('path').attr('class', 'm').attr('d', (q) => symbolOf(q.spec, small ? 46 : 62))
          .attr('fill', (q) => (open(q) ? C.surface : C.spec[q.spec])).attr('stroke', (q) => (open(q) ? C.spec[q.spec] : C.surface))
          .attr('stroke-width', (q) => (open(q) ? 2 : 1.2)).attr('transform', (q) => `translate(${bx(0)},${ty + 5 * LANE[q.spec]})`)
          .style('opacity', 0);
        hover(marks, (q) => tip(r, q));
        const state = g.append('text').attr('class', 'note').attr('x', W - m.r).attr('y', small ? 12 : ty + 4).attr('text-anchor', 'end')
          .style('opacity', 0).style('fill', C.state[r.state]).style('font-weight', 700).text(short ? SHORT[r.state] : r.state);
        g.datum({ r, marks, state, ty, group: groupOf(r.key) });
      });
      const detail = svg.append('g');
      const list = fig.append('div').attr('class', 'cond-list').style('opacity', 0);
      st = { svg, W, H, small, compact, m, head, rowG, rowH, bx, detail, list, rowsTop: m.t };
    }
    // one strip for each requirement and input of a row: the values of the arms on an axis in their own unit
    function stripsOf(keys) {
      const out = [];
      keys.map((k) => byKey.get(k)).forEach((r) => {
        const sets = d3.groups(r.marks.filter((q) => q.value !== null && q.req), (q) => `${q.req.kind}|${q.req.lo}|${q.req.hi}|${q.input || ''}`);
        sets.forEach(([, marks], k) => {
          const req = marks[0].req;
          const hrs = marks.every((q) => q.spec === 'HR');
          const sub = r.sub.filter((q) => q.value !== null && ((q.req && q.req.kind === req.kind && q.req.lo === req.lo && q.req.hi === req.hi)
            || (!q.req && k === 0)));
          const who = sets.length > 1 && !marks[0].input ? `${hrs ? 'HRS' : 'LRS'}: ` : '';
          const limit = (r.target[hrs ? 'HRS' : 'LRS'] || '').replace('chi^2', 'χ²');
          // a group of further values that leaves the axis of the main values gets a strip of its own
          const dom = domainOf(req, marks.map((q) => q.value));
          const far = Array.from(new Set(sub.filter((q) => q.group && (q.value < dom[0] || q.value > dom[1])).map((q) => q.group)));
          out.push({ r, req, marks, sub: sub.filter((q) => !far.includes(q.group)),
            title: `${r.label}${marks[0].input ? `, with ${marks[0].input}` : ''} (${who}${limit})` });
          far.forEach((grp) => out.push({ r, req, marks: sub.filter((q) => q.group === grp), sub: [], title: `${r.label}, ${grp} (${who}${limit})` }));
        });
      });
      return out;
    }
    // the axis of a strip: the target range and the values, with room on both sides
    function domainOf(req, vals) {
      if (req.kind === 'max') return [0, Math.max(req.hi * 1.35, d3.max(vals) * 1.05)];
      if (req.kind === 'abs') {
        const e = Math.max(req.hi * 1.3, d3.max(vals, Math.abs) * 1.05);
        return [-e, e];
      }
      if (req.kind === 'min') return [Math.min(req.lo - (1 - req.lo) * 0.6, d3.min(vals)), 1];
      const e = Math.max((req.hi - 1) * 1.9, (1 - req.lo) * 1.9, d3.max(vals, (v) => Math.abs(v - 1)) * 1.1);
      return [1 - e, 1 + e];
    }
    function strips(g, keys, top, h, W) {
      const s = st;
      const items = stripsOf(keys);
      const lh = s.small ? 15 : 18;
      const hd = s.small ? 20 : 24;
      const ft = s.small ? 24 : 30;
      const left = s.m.l + 8;
      const right = W - s.m.r - 8;
      items.forEach((it) => {
        it.t = text(g, s.m.l + 2, 0, it.title, { cls: 'note' }).style('fill', C.ink).style('font-weight', 600);
        it.n = wrap(it.t, W - s.m.l - s.m.r - 8, lh);
      });
      const fixed = d3.sum(items, (it) => hd + (it.n - 1) * lh + ft);
      const band = Math.max(s.small ? 18 : 24, Math.min(46, (h - fixed) / items.length));
      let y0 = top;
      items.forEach((it) => {
        it.t.attr('y', y0 + 14);
        const b0 = y0 + hd + (it.n - 1) * lh;
        const ax = b0 + band;
        const { req } = it;
        const dom = domainOf(req, it.marks.map((q) => q.value));
        const zone = { max: [0, req.hi], abs: [-req.hi, req.hi], min: [req.lo, 1], range: [req.lo, req.hi] }[req.kind];
        const x = d3.scaleLinear().domain(dom).range([left, right]).clamp(true);
        const lane = (spec) => b0 + band / 2 + (band / 3.4) * LANE[spec];
        g.append('rect').attr('x', x(zone[0])).attr('width', x(zone[1]) - x(zone[0])).attr('y', b0).attr('height', band)
          .attr('fill', C.good).attr('fill-opacity', 0.16);
        [zone[0], zone[1]].filter((v) => v > dom[0] && v < dom[1]).forEach((v) => g.append('line').attr('x1', x(v)).attr('x2', x(v))
          .attr('y1', b0 - 2).attr('y2', ax).attr('stroke', C.good).attr('stroke-width', 1.6));
        axisBottom(g, x, ax, s.small ? 4 : 6, it.r.unit === 'fraction' ? d3.format('.0%') : null);
        // the values of the single exposures (small dots), and the spread of the stars (a line)
        it.marks.forEach((q) => {
          if (q.dist && q.dist.length) {
            g.append('path').attr('d', q.dist.map((v, j) => `M${x(v).toFixed(1)},${(lane(q.spec) + ((j * 7) % 5) - 2).toFixed(1)}h0`).join(''))
              .attr('stroke', C.spec[q.spec]).attr('stroke-width', 2.4).attr('stroke-linecap', 'round').attr('opacity', 0.3);
          }
          const bar = q.spread && q.spread.length === 2 ? q.spread : (q.err ? [q.value - q.err, q.value + q.err] : null);
          if (bar) {  // the spread of the stars, or the statistical error of the value
            g.append('line').attr('x1', x(bar[0])).attr('x2', x(bar[1])).attr('y1', lane(q.spec)).attr('y2', lane(q.spec))
              .attr('stroke', C.spec[q.spec]).attr('stroke-width', 1.3).attr('opacity', 0.6);
          }
        });
        const beyond = (v) => v < dom[0] || v > dom[1];
        const sub = g.append('g').selectAll('path').data(it.sub).join('path').attr('d', (q) => symbolOf(q.spec, 26))
          .attr('transform', (q) => `translate(${x(q.value)},${lane(q.spec)})`).attr('fill', C.surface).attr('stroke', (q) => C.spec[q.spec])
          .attr('stroke-width', 1.3);
        hover(sub, (q) => tip(it.r, q));
        it.sub.filter((q) => beyond(q.value)).forEach((q) => text(g, x(q.value) + (q.value > dom[1] ? -8 : 8), lane(q.spec) + 4,
          q.text.split(' ')[0] + (q.value > dom[1] ? ' ›' : ''), { cls: 'note halo-text', anchor: q.value > dom[1] ? 'end' : 'start' })
          .style('font-size', '12px').style('fill', C.spec[q.spec]));
        const mk = g.append('g').selectAll('path').data(it.marks).join('path').attr('d', (q) => symbolOf(q.spec, s.small ? 50 : 66))
          .attr('transform', (q) => `translate(${x(q.value)},${lane(q.spec)})`).attr('fill', (q) => (q.upper ? C.surface : C.spec[q.spec]))
          .attr('stroke', (q) => (q.upper ? C.spec[q.spec] : C.surface)).attr('stroke-width', (q) => (q.upper ? 2 : 1.2));
        hover(mk, (q) => tip(it.r, q));
        y0 = ax + ft;
      });
    }
    function explainer(g, top, h, W) {
      // one track, larger, with its parts named
      const s = st;
      const r = byKey.get('sky') || rows[0];
      const q = r.marks.find((v) => v.budget !== null);
      const y = top + h * 0.5;
      const x = d3.scaleLinear().domain([0, 1.5]).range([s.m.l + 30, W - s.m.r - 30]).clamp(true);
      g.append('rect').attr('x', x(0)).attr('width', x(1) - x(0)).attr('y', y - 14).attr('height', 28).attr('rx', 5)
        .attr('fill', C.good).attr('fill-opacity', 0.16);
      g.append('rect').attr('x', x(1)).attr('width', x(1.5) - x(1)).attr('y', y - 14).attr('height', 28).attr('rx', 5)
        .attr('fill', C.grid).attr('fill-opacity', 0.6);
      g.append('line').attr('x1', x(1)).attr('x2', x(1)).attr('y1', y - 20).attr('y2', y + 20).attr('stroke', C.good).attr('stroke-width', 3);
      g.append('path').attr('d', symbolOf(q.spec, 220)).attr('transform', `translate(${x(q.budget)},${y})`).attr('fill', C.spec[q.spec])
        .attr('stroke', C.surface).attr('stroke-width', 2);
      callout(g, x(0), y - 14, 14, -34, 'ideal value');
      callout(g, x(1), y + 20, 26, 30, `limit: ${targetOf(r, q)}`);
      callout(g, x(q.budget), y + 12, 26, 44, `${q.label}: ${q.text}`);
      callout(g, x(1.25), y - 14, 10, -34, 'beyond the limit');
      text(g, s.m.l + 6, top + 14, `Example: ${r.label.toLowerCase()}`, { cls: 'note' }).style('fill', C.ink).style('font-weight', 600);
    }
    // the states and the conditions of the rows as text (all rows on phones; else the rows with a condition)
    function conditions(all) {
      const s = st;
      s.list.selectAll('*').remove();
      rows.filter((r) => all || r.conditions.length || r.facts.length).forEach((r) => {
        const para = s.list.append('p');
        para.append('b').text(`${r.label}: `);
        para.append('span').attr('class', 'st').style('color', C.state[r.state]).text(`${r.state}. `);
        para.append('span').text(r.conditions.join(' '));
        if (!all && r.facts.length) para.append('span').style('color', C.muted).text(` ${r.facts.join(' ')}`);
      });
      const n = d3.rollup(rows, (v) => v.length, (r) => r.state);
      const total = s.list.insert('p', ':first-child');
      d.states.filter((k) => n.get(k)).forEach((k, j) => {
        if (j) total.append('span').text(' · ');
        total.append('b').style('color', C.state[k]).text(`${n.get(k)} ${k}`);
      });
    }
    function update(i, dur) {
      const s = st;
      const active = (grp) => i === 0 || i === last || grp === i - 1;
      const shown = (grp) => i > 0 && (i === last || grp <= i - 1);
      // compact (short or narrow figures): only the rows of the current group; phones: the detail figure alone,
      // and at the end the list of the states alone
      const bare = s.small && i > 0;
      const visible = (grp) => !bare && (!s.compact || i === 0 || i === last || grp === i - 1);
      fade(s.head, !bare, dur);
      let k = 0;
      s.rowG.each(function (row) {
        const g = d3.select(this);
        const vis = visible(row.group);
        g.interrupt().style('visibility', vis ? 'visible' : 'hidden')
          .transition().duration(dur).attr('transform', `translate(0,${s.rowsTop + k * s.rowH})`)
          .style('opacity', vis ? (active(row.group) ? 1 : 0.35) : 0);
        if (vis) k += 1;
        row.marks.interrupt().transition().duration(dur).delay((q, j) => (shown(row.group) ? 40 * j : 0))
          .attr('transform', (q) => `translate(${s.bx(shown(row.group) ? q.budget : 0)},${row.ty + 5 * LANE[q.spec]})`)
          .style('opacity', shown(row.group) ? 1 : 0);
        fade(row.state, shown(row.group), dur);
      });
      const top = k ? s.rowsTop + k * s.rowH + 22 : s.rowsTop - 14;
      s.detail.selectAll('*').remove();
      const h = s.H - top - 8;
      const end = i === last;
      fade(s.list, end, dur);
      if (end) {
        const place = (t, hh) => s.list.style('left', `${s.m.l}px`).style('top', `${t}px`)
          .style('width', `${s.W - s.m.l - s.m.r}px`).style('height', `${hh}px`);
        conditions(bare);
        place(top, Math.max(h, 0));
        if (!bare && (h < 120 || s.list.node().scrollHeight > h + 2)) {
          // the conditions do not fit under the rows: the list alone, with the states of all rows
          s.rowG.each(function () { d3.select(this).interrupt().style('visibility', 'hidden').style('opacity', 0); });
          fade(s.head, false, dur);
          conditions(true);
          place(s.rowsTop - 14, s.H - s.rowsTop + 6);
        }
        return;
      }
      if (h < 80 || (i === 0 && h < 150)) return;
      if (i === 0) explainer(s.detail, top, Math.min(h, 260), s.W);
      else strips(s.detail, groups[i - 1].keys, top, h, s.W);
      s.detail.style('opacity', 0).transition().duration(dur).style('opacity', 1);
    }
    return { render, update };
  }

  const BUILDERS = { s01: secRaw, s02: secTraces, s03: secBackground, s04: secExtraction, s05: secIdentify, s06: secWave,
    s07: secHalo, s08: secSky, s09: secZero, s10: secSpectra, s11: secFlux, s12: secScore };

  // ------------------------------------------------------------------ scroll controller
  const sections = [];
  const navPills = new Map();
  let activeNav = null;
  const isNarrow = () => window.matchMedia('(max-width: 959px)').matches;
  function buildFigBar(el, steps) {
    const sticky = el.querySelector('.sticky');
    if (!sticky || steps.length < 2) return null;
    const bar = document.createElement('div');
    bar.className = 'fig-bar';
    const title = document.createElement('span');
    title.className = 'fig-bar-title';
    const ctl = document.createElement('span');
    ctl.className = 'fig-bar-ctl';
    const prev = document.createElement('button');
    prev.type = 'button'; prev.className = 'fig-btn'; prev.textContent = '‹'; prev.setAttribute('aria-label', 'Previous step');
    const dotsWrap = document.createElement('span');
    dotsWrap.className = 'fig-dots';
    const jump = (idx) => {
      const target = steps[Math.max(0, Math.min(steps.length - 1, idx))];
      if (target) target.scrollIntoView({ behavior: motion.matches ? 'auto' : 'smooth', block: isNarrow() ? 'end' : 'center' });
    };
    const dots = steps.map((st, idx) => {
      const b = document.createElement('button');
      b.type = 'button'; b.className = 'fig-dot';
      const lbl = st.querySelector('.step-title')?.textContent?.trim() || `Step ${idx + 1}`;
      b.setAttribute('aria-label', lbl); b.title = lbl;
      b.addEventListener('click', () => jump(idx));
      dotsWrap.append(b);
      return b;
    });
    const count = document.createElement('span');
    count.className = 'fig-count';
    const next = document.createElement('button');
    next.type = 'button'; next.className = 'fig-btn'; next.textContent = '›'; next.setAttribute('aria-label', 'Next step');
    let cur = 0;
    prev.addEventListener('click', () => jump(cur - 1));
    next.addEventListener('click', () => jump(cur + 1));
    ctl.append(prev, dotsWrap, count, next);
    bar.append(title, ctl);
    sticky.prepend(bar);
    return {
      set(i) {
        cur = i;
        const lbl = steps[i]?.querySelector('.step-title')?.textContent?.trim() || el.dataset.title || '';
        title.textContent = lbl;
        count.textContent = `${i + 1}/${steps.length}`;
        prev.disabled = i <= 0;
        next.disabled = i >= steps.length - 1;
        dots.forEach((d, j) => d.classList.toggle('is-active', j === i));
      },
    };
  }
  function setup() {
    document.querySelectorAll('.nav-pill[data-target]').forEach((a) => navPills.set(a.dataset.target, a));
    document.querySelectorAll('section.scrolly').forEach((el) => {
      const id = el.id;
      const fig = d3.select(el).select('figure.graphic');
      const steps = Array.from(el.querySelectorAll('.step'));
      if (!D[id]) {
        note(fig, 'The data of this step are not in this build of the page.');
        return;
      }
      sections.push({ id, el, fig, steps, bar: buildFigBar(el, steps), impl: BUILDERS[id](fig, D[id]), rendered: false, current: -1 });
    });
  }
  // very narrow screens (320 px): a title or callout that does not fit gets a smaller font, down to 10.5 px
  function fitText(fig) {
    const fr = fig.node().getBoundingClientRect();
    fig.selectAll('text.panel-title, text.img-note, text.callout').each(function () {
      const r = this.getBoundingClientRect();
      const over = Math.max(r.right - fr.right, fr.left - r.left) + 2;
      if (!r.width || over <= 2) return;
      const fs = parseFloat(getComputedStyle(this).fontSize);
      this.style.fontSize = `${Math.max(10.5, (fs * (r.width - over)) / r.width)}px`;
    });
  }
  function renderSection(s) {
    try {
      s.impl.render();
      s.rendered = true;
      s.impl.update(Math.max(s.current, 0), 0);
      fitText(s.fig);
    } catch (err) {
      console.error(s.id, err);
      s.failed = true;
      note(s.fig, 'This figure did not render.');
    }
  }
  function onScroll() {
    const line = window.innerHeight * (isNarrow() ? 0.78 : 0.55);
    let currentSec = null;
    sections.forEach((s) => {
      if (s.failed) return;
      const r = s.el.getBoundingClientRect();
      if (r.top <= window.innerHeight * 0.48 && r.bottom >= 80) currentSec = s.id;
      if (!s.rendered && r.top < window.innerHeight * 2 && r.bottom > -window.innerHeight) renderSection(s);
      let i = 0;
      s.steps.forEach((el, j) => { if (el.getBoundingClientRect().top < line) i = j; });
      if (i !== s.current) {
        const first = s.current < 0;
        s.current = i;
        s.steps.forEach((el, j) => el.classList.toggle('is-active', j === i));
        if (s.bar) s.bar.set(i);
        if (s.rendered && !s.failed) {
          try {
            s.impl.update(i, first ? 0 : DUR());
            fitText(s.fig);
          } catch (err) {
            console.error(s.id, err);
          }
        }
      }
    });
    if (currentSec !== activeNav) {
      activeNav = currentSec;
      navPills.forEach((pill, id) => {
        const on = id === currentSec;
        pill.classList.toggle('is-active', on);
        if (on && pill.parentElement) {
          const nav = pill.parentElement;
          nav.scrollTo({ left: Math.max(0, pill.offsetLeft - nav.clientWidth / 2 + pill.clientWidth / 2), behavior: 'smooth' });
        }
      });
    }
    const doc = document.documentElement;
    const p = doc.scrollTop / Math.max(1, doc.scrollHeight - window.innerHeight);
    document.querySelector('.progress-bar').style.width = `${(100 * p).toFixed(2)}%`;
  }
  let ticking = false;
  function requestScroll() {
    if (ticking) return;
    ticking = true;
    requestAnimationFrame(() => { ticking = false; onScroll(); });
  }
  // The exposure under the title: all rows, and a band of columns at the aspect ratio of the box.
  function renderHero() {
    const box = d3.select('.hero-image');
    if (box.empty() || !D.s01) return;
    box.selectAll('*').remove();
    const W = box.node().clientWidth;
    const H = box.node().clientHeight;
    const svg = box.append('svg').attr('width', W).attr('height', H);
    const im = D.s01.img.hero;
    const cols = im.cols[1] - im.cols[0];
    const span = Math.min(cols, Math.max(120, cols * (H / 330)));  // fewer columns in a low box: the fibers stay apart
    const mid = (im.cols[0] + im.cols[1]) / 2;
    const det = detector(svg, 0, 0, W, H, { r0: im.rows[0], r1: im.rows[1], c0: mid - span / 2, c1: mid + span / 2 });
    det.image(im, 'inferno');
  }
  function rerender() {
    readColors();
    renderHero();
    sections.forEach((s) => { if (s.rendered && !s.failed) renderSection(s); });
    onScroll();
  }
  let resizeTimer = null;
  let lastWidth = window.innerWidth;
  function onResize() {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      // Phones change the height when the address bar moves: render again only for real size changes.
      if (Math.abs(window.innerWidth - lastWidth) < 2 && isNarrow()) return;
      lastWidth = window.innerWidth;
      rerender();
    }, 180);
  }
  function setupTheme() {
    const btn = document.querySelector('.theme-toggle');
    let stored = null;
    try { stored = localStorage.getItem('specforge-showcase-theme'); } catch (e) { stored = null; }
    document.documentElement.setAttribute('data-theme', stored === 'light' ? 'light' : 'dark');  // dark by default
    btn.addEventListener('click', () => {
      const dark = getComputedStyle(document.documentElement).colorScheme === 'dark';
      const next = dark ? 'light' : 'dark';
      document.documentElement.setAttribute('data-theme', next);
      try { localStorage.setItem('specforge-showcase-theme', next); } catch (e) { /* storage is optional */ }
      rerender();
    });
  }

  // ------------------------------------------------------------------ start
  setupTheme();
  readColors();
  document.querySelectorAll('figure.graphic').forEach((f) => {
    const p = document.createElement('div');
    p.className = 'loading';
    p.textContent = 'Loading the data…';
    f.append(p);
  });
  const load = (f) => d3.json(`data/${f}.json?v=3`).then((v) => { D[f] = v; }, (err) => { D[f] = null; console.warn(f, err.message); });
  Promise.all(FILES.map(load)).then(() => {
    if (FILES.every((f) => D[f] === null)) {
      document.querySelectorAll('.loading').forEach((el) => {
        el.textContent = 'The data did not load. Serve this folder with a web server (python -m http.server).';
      });
      return;
    }
    fillText();
    renderHero();
    setup();
    onScroll();
    if (document.fonts && document.fonts.ready) document.fonts.ready.then(rerender);
    window.addEventListener('scroll', requestScroll, { passive: true });
    window.addEventListener('resize', onResize);
  });
}());
