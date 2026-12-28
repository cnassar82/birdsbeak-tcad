// The layout editor: draws and edits the GDS file of a deck's devices (fab/layout, fab/layout-save).
//
// The document is a list of cells with their shapes, never changed in place: an edit makes new lists,
// so undo keeps the old ones. A shape that came from the file names its object there (src), and the
// server edits that object: what the page cannot draw (properties, path widths, arrays) stays as it is.

import { h, toast, basename, cssVar, niceTicks, tickLabel } from "../util.js";
import * as api from "../api.js";
import { modal, MASK_COLOURS } from "./project.js";
import { bounds, crossesItself, inside, isRect, moveEdge, movePoint, nearest, rect, signedArea, tidy } from "./layoutgeom.js";

const GRIDS = [0.0001, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1];
const TOOLS = [["select", "Select", "V", "Click a shape to select it (again: the one under it). Drag the selection to move it, its edges or corners to stretch it. Drag elsewhere to select everything inside a box."],
  ["rect", "Rectangle", "R", "Drag a rectangle on the active layer."],
  ["poly", "Polygon", "P", "Click the corners; Enter, a double click or the first corner closes it. Hold Shift for slanted edges. Backspace takes the last corner back."],
  ["label", "Label", "T", "Click where the name goes: on a shape of the label's own layer. A label names the device's contact there."],
  ["ruler", "Ruler", "M", "Drag to measure."]];
const NAMES = ["source", "drain", "gate", "body", "emitter", "base", "collector", "anode", "cathode"];
const HISTORY = 500, NEAR = 6;            // steps of undo; px around a handle

let current = null;                       // the open editor
/** There are layout edits that no file has yet. */
export const layoutDirty = () => !!current?.dirty();

/** Edit the layout of the deck at `path`. cell: the cell to show first. onSaved(answer) gets the server's
 *  answer: that of fab/devices, the deck's new tree, and its text if mask cards were added. */
export async function openLayout({ path, design, cell, deckDirty, onSaved }) {
  if (current) return;
  let file;
  try { file = await api.post("fab/layout", { path }); } catch (e) { toast(e.message, "error", 8000); return; }
  if (current) return;

  let ids = 0;
  const st = {
    cells: [], saved: null, cell: null, sel: new Set(), added: [], hidden: new Set(), layer: null, tool: "select",
    grid: 0.1, views: new Map(), drag: null, points: null, cursor: null, ruler: null, busy: false, backup: true, space: false,
  };
  const history = { past: [], future: [], tag: null, at: 0 };
  let fromFile = new Map();               // "cell/index" of a polygon -> its points as loaded
  let clip = [];

  const round = (v) => Number((Math.round(v / file.dbu) * file.dbu).toFixed(7));
  const snap = (v) => round(Math.round(v / st.grid) * st.grid);
  const num = (v) => String(Number(v.toFixed(7)));
  const layerKey = (s) => `${s.l}/${s.d}`;
  const theCell = () => st.cells.find((c) => c.id === st.cell);
  const selected = () => theCell().shapes.filter((s) => st.sel.has(s.u));
  const dirty = () => st.cells !== st.saved || st.added.length > 0;

  // ---- the document

  function adopt(r, show) {
    file = r;
    fromFile = new Map();
    const byName = new Map(r.cells.map((c) => [c.name, ++ids]));
    st.cells = r.cells.map((c) => ({ id: byName.get(c.name), name: c.name, src: c.name, shapes: c.shapes.map((s) => {
      if (s.k === "poly") fromFile.set(s.src.join("/"), s.p);
      return { ...s, u: ++ids, ...(s.k === "path" || s.k === "ref" ? { dx: 0, dy: 0 } : {}), ...(s.k === "ref" ? { cid: byName.get(s.cell) } : {}) };
    }) }));
    st.saved = st.cells;
    st.added = [];
    st.sel = new Set();
    st.cell = (st.cells.find((c) => c.name === show) || st.cells[0]).id;
    st.views.clear();
    Object.assign(history, { past: [], future: [], tag: null });
    clip = [];                            // its shapes named objects of the file before
  }

  /** One undo step. Edits with the same tag that follow each other quickly (arrow keys) are one step. */
  function commit(cells, { sel = st.sel, show = st.cell, tag = null } = {}) {
    if (!(tag && tag === history.tag && Date.now() - history.at < 900)) {
      history.past.push({ cells: st.cells, sel: st.sel, cell: st.cell });
      if (history.past.length > HISTORY) history.past.shift();
    }
    Object.assign(history, { future: [], tag, at: Date.now() });
    Object.assign(st, { cells, sel, cell: show });
    render();
  }
  const setShapes = (f, options) => commit(st.cells.map((c) => (c.id === st.cell ? { ...c, shapes: f(c.shapes) } : c)), options);
  const change = (f, options) => setShapes((shapes) => shapes.map((s) => (st.sel.has(s.u) ? f(s) : s)), options);

  function step(from, to) {
    const state = history[from].pop();
    if (!state) return;
    history[to].push({ cells: st.cells, sel: st.sel, cell: st.cell });
    history.tag = null;
    Object.assign(st, { cells: state.cells, sel: state.sel, cell: state.cell, points: null, drag: null });
    render();
  }
  const undo = () => step("past", "future"), redo = () => step("future", "past");

  function moved(s, dx, dy) {
    if (s.k === "poly") return { ...s, p: s.p.map(([x, y]) => [round(x + dx), round(y + dy)]) };
    if (s.k === "label") return { ...s, x: round(s.x + dx), y: round(s.y + dy) };
    return { ...s, dx: round(s.dx + dx), dy: round(s.dy + dy) };
  }
  // the polygons a shape shows, each {l, d, p}
  const outlines = (s) => (s.k === "poly" ? [s] : s.k === "label" ? [] : (s.o || []).map((o) => ({ ...o, p: o.p.map(([x, y]) => [x + s.dx, y + s.dy]) })));
  const refBox = (s) => s.box && [s.box[0] + s.dx, s.box[1] + s.dy, s.box[2] + s.dx, s.box[3] + s.dy];
  function shapeBox(s) {
    if (s.k === "label") return [s.x, s.y, s.x, s.y];
    if (s.k === "ref") return refBox(s);
    const pts = outlines(s).flatMap((o) => o.p);
    return pts.length ? bounds(pts) : null;
  }
  const boxOf = (shapes) => { const b = shapes.map(shapeBox).filter(Boolean); return b.length ? bounds(b.flatMap(([a, c, d, e]) => [[a, c], [d, e]])) : null; };

  // ---- layers: the deck's masks, layers added here, and what else is drawn in the file

  function layers() {
    const out = [], seen = new Map();
    const add = (l, d, name, extra = {}) => {
      const key = `${l}/${d}`;
      if (seen.has(key)) return;
      const layer = { key, l, d, name, colour: MASK_COLOURS[out.length % MASK_COLOURS.length], ...extra };
      seen.set(key, layer);
      out.push(layer);
    };
    file.masks.forEach((m) => add(m.l, m.d, m.name));
    st.added.forEach((m) => add(m.l, m.d, m.name, { added: true }));
    const rest = new Map();
    for (const c of st.cells) for (const s of c.shapes) for (const o of s.k === "label" ? [s] : outlinesRaw(s)) rest.set(`${o.l}/${o.d}`, [o.l, o.d]);
    [...rest.values()].sort((a, b) => a[0] - b[0] || a[1] - b[1]).forEach(([l, d]) => add(l, d, null));
    return out;
  }
  const outlinesRaw = (s) => (s.k === "poly" ? [s] : s.o || []);
  let layerList = [], layerOf = new Map();
  function refreshLayers() {
    layerList = layers();
    layerOf = new Map(layerList.map((l, i) => [l.key, { ...l, order: i }]));
    if (!layerOf.has(st.layer)) st.layer = layerList[0]?.key ?? null;
  }
  const visible = (s) => (s.k === "poly" || s.k === "label" ? !st.hidden.has(layerKey(s)) : s.k === "ref" || outlinesRaw(s).some((o) => !st.hidden.has(`${o.l}/${o.d}`)));
  const layerTitle = (l) => (l.name ? `${l.name} ${l.key}` : `${l.key} (no mask)`);

  // ---- the canvas

  const canvas = h("canvas", { class: "lay-canvas", tabindex: "0" });
  const ctx = canvas.getContext("2d");
  const wrap = h("div", { class: "lay-view" }, canvas);
  let W = 0, H = 0, frame = null;
  const redraw = () => { if (frame === null) frame = requestAnimationFrame(() => { frame = null; draw(); }); };

  // devices of the cell shown: their cuts, points and windows, by the cell's name in the file
  const devicesHere = () => { const src = theCell().src; return src === null ? [] : Object.entries(file.devices).filter(([, d]) => d.cell === src); };

  function fit() {
    const pts = [];
    const b = boxOf(theCell().shapes);
    if (b) pts.push([b[0], b[1]], [b[2], b[3]]);
    for (const [, d] of devicesHere()) pts.push(...(d.cut || d.window || (d.point ? [d.point] : [])));
    const [x0, y0, x1, y1] = pts.length ? bounds(pts) : [0, 0, 10, 10];
    const w = Math.max(x1 - x0, 50 * file.dbu), t = Math.max(y1 - y0, 50 * file.dbu);
    st.views.set(st.cell, { cx: (x0 + x1) / 2, cy: (y0 + y1) / 2, s: 0.86 * Math.min(W / w, H / t) });
    redraw();
  }
  const view = () => { if (!st.views.has(st.cell)) fit(); return st.views.get(st.cell); };
  const toX = (x) => W / 2 + (x - view().cx) * view().s, toY = (y) => H / 2 - (y - view().cy) * view().s;
  const atPx = (px, py) => [view().cx + (px - W / 2) / view().s, view().cy - (py - H / 2) / view().s];
  const mouse = (e) => { const r = canvas.getBoundingClientRect(); return [e.clientX - r.left, e.clientY - r.top]; };
  function zoom(factor, px = W / 2, py = H / 2) {
    const v = view(), [x, y] = atPx(px, py);
    v.s = Math.min(Math.max(v.s * factor, 1e-3), 20 / file.dbu);
    v.cx = x - (px - W / 2) / v.s; v.cy = y + (py - H / 2) / v.s;
    redraw();
  }

  /** The shapes to draw: the cell's, with the drag under way applied. */
  const shown = () => (st.drag?.apply ? theCell().shapes.map((s) => (st.sel.has(s.u) ? st.drag.apply(s) : s)) : theCell().shapes);

  function trace(p) {
    ctx.beginPath();
    p.forEach(([x, y], i) => (i ? ctx.lineTo(toX(x), toY(y)) : ctx.moveTo(toX(x), toY(y))));
    ctx.closePath();
  }

  function drawGrid() {
    const s = view().s, [x0, y1] = atPx(0, 0), [x1, y0] = atPx(W, H);
    const lines = (g, style) => {
      ctx.strokeStyle = style;
      ctx.beginPath();
      for (let k = Math.ceil(x0 / g); k * g <= x1; k++) { const x = Math.round(toX(k * g)) + 0.5; ctx.moveTo(x, 0); ctx.lineTo(x, H); }
      for (let k = Math.ceil(y0 / g); k * g <= y1; k++) { const y = Math.round(toY(k * g)) + 0.5; ctx.moveTo(0, y); ctx.lineTo(W, y); }
      ctx.stroke();
    };
    ctx.lineWidth = 1;
    const faint = cssVar("--plot-grid");
    if (st.grid * s >= 7) lines(st.grid, faint);
    const xt = niceTicks(x0, x1, W / 110), big = xt.length > 1 ? xt[1] - xt[0] : st.grid;
    if (big * s > 20) lines(big, faint);
    ctx.strokeStyle = cssVar("--plot-frame");         // the axes
    ctx.beginPath();
    ctx.moveTo(toX(0), 0); ctx.lineTo(toX(0), H); ctx.moveTo(0, toY(0)); ctx.lineTo(W, toY(0));
    ctx.stroke();
    ctx.fillStyle = cssVar("--plot-muted");
    ctx.textBaseline = "bottom"; ctx.textAlign = "left";
    for (const x of xt) ctx.fillText(tickLabel(x, big), toX(x) + 3, H - 3);
    for (let k = Math.ceil(y0 / big); k * big <= y1; k++) if (toY(k * big) < H - 18) ctx.fillText(tickLabel(k * big, big), 3, toY(k * big) - 2);
  }

  const tag = (text, x, y, colour) => {        // text on a plate, so it reads over the shapes
    const w = ctx.measureText(text).width;
    ctx.fillStyle = cssVar("--plot-panel");
    ctx.fillRect(x - 3, y - 15, w + 6, 17);
    ctx.fillStyle = colour;
    ctx.textBaseline = "bottom"; ctx.textAlign = "left";
    ctx.fillText(text, x, y);
  };

  function draw() {
    if (!W || !H) return;
    const dpr = window.devicePixelRatio || 1;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    ctx.font = cssVar("--plot-font") || "12px sans-serif";
    drawGrid();
    const fg = cssVar("--fg"), accent = cssVar("--accent"), shapes = shown().filter(visible), flat = [];
    for (const s of shapes) for (const o of outlines(s)) {
      const l = layerOf.get(`${o.l}/${o.d}`);
      if (l && !st.hidden.has(l.key)) flat.push({ p: o.p, l, own: s.k === "poly", on: st.sel.has(s.u) });
    }
    flat.sort((a, b) => a.l.order - b.l.order);
    for (const f of flat) {
      trace(f.p);
      ctx.fillStyle = f.l.colour;
      ctx.globalAlpha = f.on ? 0.45 : f.own ? 0.26 : 0.12;
      ctx.fill();
      ctx.globalAlpha = f.own ? 1 : 0.6;
      ctx.strokeStyle = f.on ? fg : f.l.colour;
      ctx.lineWidth = f.on ? 2 : 1;
      ctx.setLineDash(f.own ? [] : [5, 3]);
      ctx.stroke();
    }
    ctx.globalAlpha = 1;
    ctx.setLineDash([]);
    for (const s of shapes) {
      if (s.k === "ref" && s.box) {
        const [x0, y0, x1, y1] = refBox(s), on = st.sel.has(s.u);
        ctx.strokeStyle = on ? fg : cssVar("--muted"); ctx.lineWidth = on ? 2 : 1; ctx.setLineDash([2, 3]);
        ctx.strokeRect(toX(x0), toY(y1), (x1 - x0) * view().s, (y1 - y0) * view().s);
        ctx.setLineDash([]);
        tag(s.cell, toX(x0) + 3, toY(y1) - 2, on ? fg : cssVar("--fg2"));
      } else if (s.k === "label") {
        const x = toX(s.x), y = toY(s.y), on = st.sel.has(s.u);
        ctx.strokeStyle = on ? accent : fg; ctx.lineWidth = on ? 2 : 1;
        ctx.beginPath(); ctx.moveTo(x - 4, y); ctx.lineTo(x + 4, y); ctx.moveTo(x, y - 4); ctx.lineTo(x, y + 4); ctx.stroke();
        tag(s.t, x + 6, y - 4, on ? accent : fg);
      }
    }
    drawDevices();
    const one = [...st.sel].length === 1 && shapes.find((s) => st.sel.has(s.u));
    if (st.tool === "select" && one && one.k === "poly") {       // handles
      ctx.fillStyle = cssVar("--bg"); ctx.strokeStyle = fg; ctx.lineWidth = 1.5;
      if (one.p.length <= 400) for (const [x, y] of one.p) { ctx.beginPath(); ctx.rect(toX(x) - 3.5, toY(y) - 3.5, 7, 7); ctx.fill(); ctx.stroke(); }
    }
    drawTool(fg, accent);
  }

  function drawDevices() {
    ctx.strokeStyle = "#f43f5e"; ctx.lineWidth = 1.5; ctx.setLineDash([6, 4]);
    const texts = new Map();            // devices that share a cut share its label
    for (const [name, d] of devicesHere()) {
      let at;
      if (d.cut) {
        const [[x0, y0], [x1, y1]] = d.cut;
        ctx.beginPath(); ctx.moveTo(toX(x0), toY(y0)); ctx.lineTo(toX(x1), toY(y1)); ctx.stroke();
        at = [toX(x1) + 5, toY(y1) + 7];
      } else if (d.window) {
        const [x0, y0, x1, y1] = bounds(d.window);
        ctx.strokeRect(toX(x0), toY(y1), (x1 - x0) * view().s, (y1 - y0) * view().s);
        at = [toX(x0) + 3, toY(y0) - 3];
      } else if (d.point) {
        ctx.beginPath(); ctx.arc(toX(d.point[0]), toY(d.point[1]), 5, 0, 2 * Math.PI); ctx.stroke();
        at = [toX(d.point[0]) + 8, toY(d.point[1]) + 7];
      } else continue;
      const k = at.map(Math.round).join();
      texts.set(k, { at, names: [...(texts.get(k)?.names || []), name] });
    }
    ctx.setLineDash([]);
    for (const { at, names } of texts.values()) {
      const text = names.join(", ");
      tag(text, Math.min(at[0], W - ctx.measureText(text).width - 6), at[1], "#f43f5e");
    }
  }

  function drawTool(fg, accent) {
    ctx.strokeStyle = accent; ctx.lineWidth = 1.5;
    const d = st.drag;
    if (d?.kind === "box" && d.to) {
      ctx.setLineDash([4, 3]);
      ctx.strokeRect(Math.min(d.px[0], d.to[0]), Math.min(d.px[1], d.to[1]), Math.abs(d.to[0] - d.px[0]), Math.abs(d.to[1] - d.px[1]));
      ctx.setLineDash([]);
    }
    if (d?.kind === "rect" && d.b) { trace(rect(...d.a, ...d.b)); ctx.stroke(); }
    if (d?.text && st.cursor) tag(d.text, toX(st.cursor[0]) + 14, toY(st.cursor[1]) - 8, fg);
    if (st.points) {
      const next = st.cursor && nextCorner(st.cursor, st.slant);
      ctx.beginPath();
      [...st.points, ...(next ? [next] : [])].forEach(([x, y], i) => (i ? ctx.lineTo(toX(x), toY(y)) : ctx.moveTo(toX(x), toY(y))));
      ctx.stroke();
      const [x, y] = st.points[0];
      ctx.strokeRect(toX(x) - 4, toY(y) - 4, 8, 8);
      const last = st.points[st.points.length - 1];
      if (next) tag(`${num(round(Math.hypot(next[0] - last[0], next[1] - last[1])))} µm`, toX(next[0]) + 14, toY(next[1]) - 8, fg);
    }
    if (st.ruler) {
      const [[x0, y0], [x1, y1]] = st.ruler;
      ctx.beginPath(); ctx.moveTo(toX(x0), toY(y0)); ctx.lineTo(toX(x1), toY(y1)); ctx.stroke();
      tag(`${num(round(Math.hypot(x1 - x0, y1 - y0)))} µm  (ΔX ${num(round(x1 - x0))}, ΔY ${num(round(y1 - y0))})`, toX(x1) + 14, toY(y1) - 8, fg);
    }
  }

  // ---- the mouse

  /** What is under a point, smallest first: a contact before the well around it. */
  function under(x, y) {
    const near = NEAR / view().s, found = [];
    for (const s of theCell().shapes) {
      if (!visible(s)) continue;
      if (s.k === "label") {
        const w = (ctx.measureText(s.t).width + 12) / view().s, t = 20 / view().s;
        if ((Math.abs(x - s.x) <= near && Math.abs(y - s.y) <= near) || (x >= s.x && x <= s.x + w && y >= s.y && y <= s.y + t)) found.push([0, s]);
        continue;
      }
      const list = outlines(s).filter((o) => !st.hidden.has(`${o.l}/${o.d}`));
      const box = s.k === "ref" ? refBox(s) : null;
      if (box ? inside(rect(...box), x, y) : list.some((o) => inside(o.p, x, y))) {
        found.push([box ? (box[2] - box[0]) * (box[3] - box[1]) : list.reduce((a, o) => a + Math.abs(signedArea(o.p)), 0), s]);
      }
    }
    return found.sort((a, b) => a[0] - b[0]).map(([, s]) => s);
  }

  /** The corner or edge of the one selected polygon at a point. */
  function handle(x, y) {
    const [s, more] = selected();
    if (!s || more || s.k !== "poly" || !visible(s)) return null;
    const near = NEAR / view().s;
    const i = s.p.findIndex(([u, v]) => Math.hypot(u - x, v - y) <= near * 1.2);
    if (i >= 0) return { shape: s, point: i };
    let best = null;
    s.p.forEach((a, k) => { const n = nearest(x, y, a, s.p[(k + 1) % s.p.length]); if (n.distance <= near && !(best && best.n.distance <= n.distance)) best = { shape: s, edge: k, n }; });
    return best;
  }

  const size = (p) => { const [x0, y0, x1, y1] = bounds(p); return `${num(round(x1 - x0))} × ${num(round(y1 - y0))} µm`; };
  const usable = (p) => Math.abs(signedArea(p)) > 1e-14 && !crossesItself(p);

  function newPolygon(p) {
    const l = layerOf.get(st.layer);
    if (!l) { toast("Add a layer first.", "error"); return; }
    if (st.hidden.delete(l.key)) toast(`Layer ${l.name || l.key} was hidden: shown again`);
    const s = { k: "poly", u: ++ids, src: null, l: l.l, d: l.d, p };
    setShapes((shapes) => [...shapes, s], { sel: new Set([s.u]) });
  }

  // the next corner of the polygon being drawn: straight across or up from the last one, unless Shift is held
  function nextCorner([x, y], slant) {
    const q = [snap(x), snap(y)], last = st.points[st.points.length - 1];
    if (slant) return q;
    return Math.abs(q[0] - last[0]) >= Math.abs(q[1] - last[1]) ? [q[0], last[1]] : [last[0], q[1]];
  }
  function closePolygon(slant) {
    let p = st.points;
    st.points = null;
    const [a, b] = [p[0], p[p.length - 1]];
    if (!slant && p.length > 2 && a[0] !== b[0] && a[1] !== b[1]) {     // close it with a square corner
      const before = p[p.length - 2];
      p = [...p, before[0] === b[0] ? [a[0], b[1]] : [b[0], a[1]]];
    }
    p = tidy(p);
    if (p.length < 3) toast("A polygon needs at least three corners.", "error");
    else if (!usable(p)) toast("The edges of the polygon cross each other: not drawn.", "error");
    else newPolygon(p);
    redraw();
  }

  canvas.addEventListener("pointerdown", (e) => {
    canvas.focus();
    if (st.busy || st.drag) return;
    const px = mouse(e), [x, y] = atPx(...px);
    if (e.button === 1 || (e.button === 0 && st.space)) {
      e.preventDefault();
      st.drag = { kind: "pan", px, view: { ...view() } };
    } else if (e.button !== 0) return;
    else if (st.tool === "select") {
      const grip = e.shiftKey ? null : handle(x, y), hits = under(x, y);
      if (grip) st.drag = { kind: grip.point !== undefined ? "point" : "edge", grip, px, hits };
      else if (!e.shiftKey && hits.some((s) => st.sel.has(s.u))) st.drag = { kind: "move", at: [x, y], px, hits };
      else st.drag = { kind: "box", px, hits, add: e.shiftKey };
    } else if (st.tool === "rect") st.drag = { kind: "rect", px, a: [snap(x), snap(y)] };
    else if (st.tool === "ruler") { st.drag = { kind: "ruler", px }; st.ruler = [[snap(x), snap(y)], [snap(x), snap(y)]]; }
    else if (st.tool === "poly") {
      if (!st.points) st.points = [[snap(x), snap(y)]];
      else if (st.points.length > 2 && Math.hypot(toX(st.points[0][0]) - px[0], toY(st.points[0][1]) - px[1]) < 9) closePolygon(e.shiftKey);
      else {
        const q = nextCorner([x, y], e.shiftKey), last = st.points[st.points.length - 1];
        if (q[0] !== last[0] || q[1] !== last[1]) st.points.push(q);
      }
    } else if (st.tool === "label") {
      const l = layerOf.get(st.layer);
      if (!l) { toast("Add a layer first.", "error"); return; }
      const used = new Set(theCell().shapes.filter((s) => s.k === "label").map((s) => s.t));
      const s = { k: "label", u: ++ids, src: null, l: l.l, d: l.d, t: NAMES.find((n) => !used.has(n)) || "label", x: snap(x), y: snap(y) };
      setShapes((shapes) => [...shapes, s], { sel: new Set([s.u]) });
      setTool("select");
      const input = props.querySelector("[data-k=text]");
      input?.focus(); input?.select();
      e.preventDefault();                 // the canvas would take the focus back
      return;
    }
    if (st.drag) canvas.setPointerCapture(e.pointerId);
    redraw();
  });

  canvas.addEventListener("pointermove", (e) => {
    const px = mouse(e), [x, y] = atPx(...px), d = st.drag;
    st.cursor = [x, y];
    st.slant = e.shiftKey;
    if (d && !d.on && Math.hypot(px[0] - d.px[0], px[1] - d.px[1]) > 3) d.on = true;
    if (d?.kind === "pan") {
      const v = view();
      v.cx = d.view.cx - (px[0] - d.px[0]) / v.s; v.cy = d.view.cy + (px[1] - d.px[1]) / v.s;
    } else if (d?.kind === "box" && d.on) d.to = px;
    else if (d?.kind === "rect") { d.b = [snap(x), snap(y)]; d.text = size(rect(...d.a, ...d.b)); }
    else if (d?.kind === "ruler") {
      let b = [snap(x), snap(y)];
      if (e.shiftKey) b = Math.abs(b[0] - st.ruler[0][0]) >= Math.abs(b[1] - st.ruler[0][1]) ? [b[0], st.ruler[0][1]] : [st.ruler[0][0], b[1]];
      st.ruler = [st.ruler[0], b];
    } else if (d?.kind === "move" && d.on) {
      let dx = snap(x - d.at[0]), dy = snap(y - d.at[1]);
      if (e.shiftKey) { if (Math.abs(dx) >= Math.abs(dy)) dy = 0; else dx = 0; }
      d.apply = dx || dy ? (s) => moved(s, dx, dy) : null;
      d.text = `ΔX ${num(dx)}, ΔY ${num(dy)} µm`;
    } else if ((d?.kind === "edge" || d?.kind === "point") && d.on) {
      const p = d.kind === "edge" ? moveEdge(d.grip.shape.p, d.grip.edge, x, y, snap, round) : movePoint(d.grip.shape.p, d.grip.point, snap(x), snap(y));
      if (usable(p)) { d.apply = (s) => ({ ...s, p }); d.text = size(p); }        // else it stays as it was before the crossing
    }
    if (!d && st.tool === "select") {
      const g = handle(x, y), a = g?.edge !== undefined && g.shape.p[g.edge], b = a && g.shape.p[(g.edge + 1) % g.shape.p.length];
      canvas.style.cursor = st.space ? "grab" : !g ? (under(x, y).some((s) => st.sel.has(s.u)) ? "move" : "default")
        : !a ? "crosshair" : a[0] === b[0] ? "ew-resize" : a[1] === b[1] ? "ns-resize" : "move";
    } else if (!d) canvas.style.cursor = st.space ? "grab" : "crosshair";
    renderStatus();
    redraw();
  });

  function select(d) {                    // a click, or a box around shapes
    if (d.kind === "box" && d.on) {
      const [ax, ay] = atPx(...d.px), [bx, by] = atPx(...d.to), [x0, y0, x1, y1] = bounds([[ax, ay], [bx, by]]);
      const inBox = theCell().shapes.filter((s) => { const b = visible(s) && shapeBox(s); return b && b[0] >= x0 && b[1] >= y0 && b[2] <= x1 && b[3] <= y1; });
      st.sel = new Set([...(d.add ? st.sel : []), ...inBox.map((s) => s.u)]);
    } else if (d.add) {
      const s = d.hits.find((q) => !st.sel.has(q.u)) || d.hits[0];
      if (s) { st.sel = new Set(st.sel); st.sel.has(s.u) ? st.sel.delete(s.u) : st.sel.add(s.u); }
    } else {
      const i = st.sel.size === 1 ? d.hits.findIndex((s) => st.sel.has(s.u)) : -1;
      const s = d.hits[(i + 1) % Math.max(d.hits.length, 1)];
      st.sel = new Set(s ? [s.u] : []);
    }
    history.tag = null;
    render();
  }

  function release(e, cancelled) {
    const d = st.drag;
    if (!d) return;
    st.drag = null;
    if (!cancelled) {
      if (d.kind === "rect") {
        if (d.b && d.a[0] !== d.b[0] && d.a[1] !== d.b[1]) newPolygon(rect(...d.a, ...d.b));
      } else if (d.apply) change(d.apply);
      else if (d.kind === "box" || (!d.on && d.hits)) select(d);
    }
    redraw();
  }
  canvas.addEventListener("pointerup", (e) => release(e, false));
  canvas.addEventListener("pointercancel", (e) => release(e, true));
  canvas.addEventListener("pointerleave", () => { if (!st.drag) { st.cursor = null; renderStatus(); redraw(); } });
  canvas.addEventListener("wheel", (e) => { e.preventDefault(); zoom(Math.exp(-e.deltaY * (e.deltaMode ? 0.05 : 0.0015)), ...mouse(e)); }, { passive: false });
  canvas.addEventListener("dblclick", (e) => {
    if (st.busy) return;
    const [x, y] = atPx(...mouse(e));
    if (st.points) { closePolygon(e.shiftKey); return; }
    if (st.tool !== "select") return;
    const g = handle(x, y);
    if (g?.edge !== undefined) {          // a new corner on the edge
      const q = [snap(g.n.point[0]), snap(g.n.point[1])], a = g.shape.p[g.edge], b = g.shape.p[(g.edge + 1) % g.shape.p.length];
      if (a[0] === b[0]) q[0] = a[0]; else if (a[1] === b[1]) q[1] = a[1];
      if (![a, b].some((c) => c[0] === q[0] && c[1] === q[1])) change((s) => ({ ...s, p: [...s.p.slice(0, g.edge + 1), q, ...s.p.slice(g.edge + 1)] }));
      return;
    }
    const ref = under(x, y).find((s) => s.k === "ref");
    if (ref?.cid) showCell(ref.cid);
  });

  // ---- edits from the keyboard and the panels

  function remove() {
    if (!st.sel.size) return;
    setShapes((shapes) => shapes.filter((s) => !st.sel.has(s.u)), { sel: new Set() });
  }
  function nudge(dx, dy, times) { if (st.sel.size) change((s) => moved(s, dx * st.grid * times, dy * st.grid * times), { tag: "nudge" }); }
  // cell `id` holds cell `inner`, directly or through its instances
  const holds = (id, inner) => id === inner || !!st.cells.find((c) => c.id === id)?.shapes.some((s) => s.k === "ref" && s.cid && holds(s.cid, inner));
  function paste(shapes, dx = 0, dy = 0) {
    if (!shapes.length) return;
    const loop = shapes.find((s) => s.k === "ref" && s.cid && holds(s.cid, st.cell));
    if (loop) { toast(`An instance of ${loop.cell} cannot go into this cell: the cell would contain itself.`, "error", 6000); return; }
    const copies = shapes.map((s) => ({ ...moved(s, dx, dy), u: ++ids }));
    setShapes((old) => [...old, ...copies], { sel: new Set(copies.map((s) => s.u)) });
  }
  const aside = () => Math.max(1, Math.round(16 / view().s / st.grid)) * st.grid;       // a visible step on the grid
  const copy = () => { clip = selected(); clip.from = st.cell; if (clip.length) toast(`Copied ${clip.length} shape${clip.length === 1 ? "" : "s"}`); };
  const duplicate = () => paste(selected(), aside(), -aside());

  function showCell(id) { Object.assign(st, { cell: id, sel: new Set(), points: null, ruler: null }); render(); }
  function freeName(stem) { let n = 2, name = stem; while (st.cells.some((c) => c.name === name)) name = `${stem}_${n++}`; return name; }
  function addCell(from) {
    const c = { id: ++ids, name: freeName(from ? from.name : "DEVICE"), src: null, shapes: from ? from.shapes.map((s) => ({ ...s, u: ++ids })) : [] };
    const at = from ? st.cells.indexOf(from) + 1 : st.cells.length;
    if (from && st.views.has(from.id)) st.views.set(c.id, { ...st.views.get(from.id) });
    commit([...st.cells.slice(0, at), c, ...st.cells.slice(at)], { sel: new Set(), show: c.id });
    const input = props.querySelector("[data-k=cellname]");
    input?.focus(); input?.select();
  }
  function removeCell(c) {
    const users = c.src === null ? [] : Object.entries(file.devices).filter(([, d]) => d.cell === c.src).map(([n]) => n);
    if (users.length) { toast(`The device${users.length === 1 ? "" : "s"} ${users.join(", ")} use${users.length === 1 ? "s" : ""} ${c.name}. Remove that in Devices first.`, "error", 7000); return; }
    const holder = st.cells.find((o) => o.shapes.some((s) => s.k === "ref" && s.cid === c.id));
    if (holder) { toast(`${holder.name} contains ${c.name}: delete its instance there first.`, "error", 7000); return; }
    if (st.cells.length === 1) { toast("A layout needs at least one cell.", "error"); return; }
    const rest = st.cells.filter((o) => o !== c);
    commit(rest, { sel: new Set(), show: rest[Math.min(st.cells.indexOf(c), rest.length - 1)].id });
  }

  // ---- panels

  const cellsEl = h("div", { class: "lay-list" }), layersEl = h("div", { class: "lay-list" }), props = h("div", { class: "lay-props" });
  const statusEl = h("span", { class: "lay-status muted" });
  const toolBtns = new Map(TOOLS.map(([id, name, key, hint]) => [id, h("button", { title: `${name} (${key})\n${hint}`, onclick: () => { setTool(id); canvas.focus(); } }, name)]));
  const undoBtn = h("button", { class: "icon", title: "Undo (Ctrl+Z), back to the last save", onclick: undo }, "↶ Undo");
  const redoBtn = h("button", { class: "icon", title: "Redo (Ctrl+Y)", onclick: redo }, "↷ Redo");
  const saveBtn = h("button", { class: "primary", title: "Write the GDS file (Ctrl+S)", onclick: () => save() }, "Save layout");
  const gridSel = h("select", { title: "Everything you draw or drag lands on this grid. Numbers typed on the right do not have to." });
  gridSel.addEventListener("change", () => { st.grid = Number(gridSel.value); canvas.focus(); redraw(); });

  function setTool(id) { st.tool = id; st.points = null; if (id !== "ruler") st.ruler = null; toolBtns.forEach((b, k) => b.classList.toggle("on", k === id)); renderStatus(); redraw(); }

  function renderCells() {
    cellsEl.replaceChildren(...st.cells.map((c) => {
      const users = c.src === null ? [] : Object.entries(file.devices).filter(([, d]) => d.cell === c.src).map(([n]) => n);
      return h("div", { class: "dv-row" + (c.id === st.cell ? " on" : ""), onclick: () => showCell(c.id) }, h("b", {}, c.name),
        h("span", { class: "muted small" }, users.length ? `device${users.length === 1 ? "" : "s"}: ${users.join(", ")}` : c.src === null ? "new cell" : "no device"));
    }));
  }

  function renderLayers() {
    layersEl.replaceChildren(...layerList.map((l) => {
      const eye = h("input", { type: "checkbox", title: "Show this layer" });
      eye.checked = !st.hidden.has(l.key);
      eye.addEventListener("click", (e) => e.stopPropagation());
      eye.addEventListener("change", () => { eye.checked ? st.hidden.delete(l.key) : st.hidden.add(l.key); redraw(); });
      return h("div", { class: "lay-layer" + (l.key === st.layer ? " on" : ""), title: l.name ? "Click to draw on this layer" : "No mask card of the deck uses this layer. + Layer with this number gives it one.",
        onclick: () => { st.layer = l.key; renderLayers(); } }, eye, h("span", { class: "lay-swatch", style: { background: l.colour } }),
        h("span", { class: "lay-name" }, l.name || h("i", { class: "muted" }, "no mask")), h("span", { class: "muted small" }, l.key),
        l.added ? h("button", { class: "icon", title: "Do not add this layer", onclick: (e) => { e.stopPropagation(); st.added = st.added.filter((m) => `${m.l}/${m.d}` !== l.key); render(); } }, "✕") : null);
    }), ...(layerList.length ? [] : [h("div", { class: "muted small pad" }, "No layers yet. Add one to draw on.")]));
  }

  function layerForm() {
    if (deckDirty?.()) { toast("The deck has unsaved changes. Save the deck first: a new layer gets a mask card in its file.", "error", 7000); return; }
    const free = Math.max(0, ...layerList.map((l) => l.l)) + 1, active = layerOf.get(st.layer);
    const name = h("input", { type: "text", placeholder: "Name, e.g. POLY", spellcheck: "false" });
    const pair = h("input", { type: "text", value: active && !active.name ? active.key : `${free}/0`, title: "GDS layer/data type", spellcheck: "false" });
    const close = () => { form.remove(); addLayer.hidden = false; };
    const go = () => {
      const m = /^(\d+)(?:\/(\d+))?$/.exec(pair.value.trim()), n = name.value.trim(), named = layerList.filter((l) => l.name);
      const l = m && Number(m[1]), d = m && Number(m[2] || 0);
      const problem = !/^[A-Za-z_][A-Za-z0-9_.-]*$/.test(n) ? "A mask name is letters, digits, '_', '.' or '-'."
        : named.some((q) => q.name.toLowerCase() === n.toLowerCase()) ? `There is a mask ${n} already.`
        : !m || l > 65535 || d > 65535 ? "Give the GDS layer as layer/data type, for example 4/0."
        : named.some((q) => q.key === `${l}/${d}`) ? `${l}/${d} is the mask ${named.find((q) => q.key === `${l}/${d}`).name}.` : null;
      if (problem) { toast(problem, "error", 5000); return; }
      st.added = [...st.added, { name: n, l, d }];
      st.layer = `${l}/${d}`;
      close();
      render();
    };
    const form = h("div", { class: "lay-newlayer" }, name, pair, h("button", { onclick: go }, "Add"), h("button", { class: "icon", title: "Cancel", onclick: close }, "✕"));
    form.addEventListener("keydown", (e) => { if (e.key === "Enter") go(); });
    addLayer.hidden = true;
    addLayer.after(form);
    name.focus();
  }
  const addLayer = h("button", { class: "small", title: "A mask layer: its name and GDS number. Saving the layout adds its mask card to the deck.", onclick: layerForm }, "+ Layer");

  // ---- the panel on the right: the numbers of what is selected

  function field(label, value, set, { key = null, text = false, title = null, list = null } = {}) {
    const input = h("input", { type: "text", value: text ? value : num(value), spellcheck: "false", title, list });
    if (key) input.dataset.k = key;
    input.addEventListener("change", () => {
      const v = text ? input.value.trim() : Number(input.value.replace(",", "."));
      const problem = text ? (v ? null : "Enter a text.") : input.value.trim() === "" || !Number.isFinite(v) ? "Enter a number." : null;
      const answer = problem || set(text ? v : round(v));
      if (typeof answer === "string") { toast(answer, "error", 5000); input.value = text ? value : num(value); }
    });
    input.addEventListener("keydown", (e) => { if (e.key === "Enter") { input.blur(); canvas.focus(); } });
    return [h("label", {}, label), input];
  }
  function layerField(shapes) {
    const keys = new Set(shapes.map(layerKey)), sel = h("select", {}, keys.size > 1 ? h("option", { value: "" }, "(several)") : null,
      layerList.map((l) => h("option", { value: l.key }, layerTitle(l))));
    sel.value = keys.size > 1 ? "" : [...keys][0];
    sel.addEventListener("change", () => { const l = layerOf.get(sel.value); if (l) change((s) => (s.k === "poly" || s.k === "label" ? { ...s, l: l.l, d: l.d } : s)); });
    return [h("label", {}, "Layer"), sel];
  }
  const grid2 = (...fields) => h("div", { class: "lay-fields" }, fields.flat());
  const setPoints = (p) => (usable(p) ? change((s) => ({ ...s, p })) : "The edges would cross each other, or the shape would have no area.");

  function shapeButtons() {
    return h("div", { class: "lay-btns" }, h("button", { title: "Ctrl+D", onclick: duplicate }, "Duplicate"), h("button", { title: "Delete", onclick: remove }, "Delete"));
  }

  function renderProps() {
    const sel = selected(), c = theCell(), s = sel[0];
    if (!sel.length) {
      const b = boxOf(c.shapes);
      props.replaceChildren(h("div", { class: "lay-h" }, "Cell"),
        grid2(field("Name", c.name, (v) => {
          if (v === c.name) return null;
          if (!/^[A-Za-z0-9_$?.-]{1,64}$/.test(v)) return "A cell name is letters, digits, '_', '$', '?', '.' or '-'.";
          if (st.cells.some((o) => o.name === v)) return `There is a cell ${v} already.`;
          commit(st.cells.map((o) => (o === c ? { ...o, name: v } : o)));
          return null;
        }, { key: "cellname", text: true, title: "Devices that use the cell follow its new name" })),
        h("div", { class: "muted small" }, `${c.shapes.length} shape${c.shapes.length === 1 ? "" : "s"}`, b ? `, ${num(round(b[2] - b[0]))} × ${num(round(b[3] - b[1]))} µm` : ""),
        h("div", { class: "lay-h" }, "Keys"),
        h("div", { class: "lay-keys muted small" }, [["Wheel", "zoom"], ["Middle button, Space", "pan"], ["F", "fit the cell"], ["Arrows", "move one grid step (Shift: ten)"], ["Shift+click", "add to the selection"],
          ["Double click an edge", "add a corner"], ["Ctrl+C, X, V, D", "copy, cut, paste, duplicate"], ["Del", "delete"], ["Ctrl+Z, Y", "undo, redo"], ["Esc", "cancel"]].flatMap(([k, v]) => [h("b", {}, k), h("span", {}, v)])));
      return;
    }
    if (sel.length > 1) {
      const by = { x: 0, y: 0 }, b = boxOf(sel), drawn = sel.filter((q) => q.k === "poly" || q.k === "label");
      const inputs = grid2(field("Move X (µm)", 0, (v) => { by.x = v; return null; }), field("Move Y (µm)", 0, (v) => { by.y = v; return null; }));
      props.replaceChildren(h("div", { class: "lay-h" }, `${sel.length} shapes`), drawn.length ? grid2(layerField(drawn)) : "", inputs,
        h("div", { class: "lay-btns" }, h("button", { onclick: () => { if (by.x || by.y) change((q) => moved(q, by.x, by.y)); } }, "Move")),
        b ? h("div", { class: "muted small" }, `X ${num(b[0])} to ${num(b[2])}, Y ${num(b[1])} to ${num(b[3])} µm`) : "", shapeButtons());
      return;
    }
    if (s.k === "label") {
      const on = c.shapes.some((q) => outlines(q).some((o) => o.l === s.l && o.d === s.d && inside(o.p, s.x, s.y)));
      const l = layerOf.get(layerKey(s));
      props.replaceChildren(h("div", { class: "lay-h" }, "Label"),
        grid2(field("Text", s.t, (v) => { if (!/^[ -~]+$/.test(v)) return "Use plain letters (ASCII)."; if (v !== s.t) change((q) => ({ ...q, t: v })); return null; }, { key: "text", text: true, list: "lay-names" }), layerField(sel),
          field("X (µm)", s.x, (v) => change((q) => ({ ...q, x: v }))), field("Y (µm)", s.y, (v) => change((q) => ({ ...q, y: v })))),
        h("datalist", { id: "lay-names" }, NAMES.map((n) => h("option", { value: n }))),
        on ? h("div", { class: "muted small" }, `Names the ${l?.name || l?.key} shape under it: a device whose cut crosses that shape has a contact “${s.t}”.`)
          : h("div", { class: "small status-error" }, `There is no ${l?.name || l?.key} shape under this label, so no device sees it. Move it onto one, or change its layer.`), shapeButtons());
      return;
    }
    if (s.k !== "poly") {
      const path_ = s.k === "path";
      props.replaceChildren(h("div", { class: "lay-h" }, path_ ? "Path" : `Instance of ${s.cell}`),
        h("div", { class: "muted small" }, path_ ? "A line with a width. It can be moved, copied and deleted; to change its shape, make it a polygon."
          : "The shapes of another cell, shown as they were last saved. Moving it moves all of them."),
        h("div", { class: "lay-btns" }, path_ ? h("button", { onclick: () => {
          const polys = outlines(s).map((o) => ({ k: "poly", u: ++ids, src: null, l: o.l, d: o.d, p: o.p.map(([x, y]) => [round(x), round(y)]) }));
          setShapes((shapes) => shapes.flatMap((q) => (q.u === s.u ? polys : [q])), { sel: new Set(polys.map((p) => p.u)) });
        } }, "Make it a polygon") : s.cid ? h("button", { onclick: () => showCell(s.cid) }, "Open the cell") : null), shapeButtons());
      return;
    }
    if (isRect(s.p)) {
      const [x0, y0, x1, y1] = bounds(s.p), put = (a, b, d, e) => setPoints(rect(round(a), round(b), round(d), round(e)));
      const wide = (v, lo, hi) => { const a = round((lo + hi - v) / 2); return [a, round(a + v)]; };       // about the centre, exactly v
      const positive = (v, f) => (v > 0 ? f() : "The size must be positive.");
      props.replaceChildren(h("div", { class: "lay-h" }, "Rectangle"), grid2(layerField(sel),
        field("Width X (µm)", x1 - x0, (v) => positive(v, () => { const [a, b] = wide(v, x0, x1); return put(a, y0, b, y1); }), { key: "w", title: "Changes about the centre: a gate length" }),
        field("Height Y (µm)", y1 - y0, (v) => positive(v, () => { const [a, b] = wide(v, y0, y1); return put(x0, a, x1, b); }), { key: "h", title: "Changes about the centre" }),
        field("Left X", x0, (v) => put(v, y0, x1, y1), { key: "x0" }), field("Right X", x1, (v) => put(x0, y0, v, y1), { key: "x1" }),
        field("Bottom Y", y0, (v) => put(x0, v, x1, y1), { key: "y0" }), field("Top Y", y1, (v) => put(x0, y0, x1, v), { key: "y1" })), shapeButtons());
      return;
    }
    const rows = s.p.slice(0, 200).map(([x, y], i) => [
      h("span", { class: "muted" }, i + 1), field("", x, (v) => setPoints(s.p.map((q, k) => (k === i ? [v, q[1]] : q))))[1],
      field("", y, (v) => setPoints(s.p.map((q, k) => (k === i ? [q[0], v] : q))))[1],
      s.p.length > 3 ? h("button", { class: "icon", title: "Remove this corner", onclick: () => { const a = setPoints(s.p.filter((_, k) => k !== i)); if (a) toast(a, "error"); } }, "✕") : h("span")]);
    props.replaceChildren(h("div", { class: "lay-h" }, "Polygon"), grid2(layerField(sel)), h("div", { class: "lay-points" }, h("span"), h("span", { class: "muted small" }, "X (µm)"), h("span", { class: "muted small" }, "Y (µm)"), h("span"), rows.flat()),
      s.p.length > 200 ? h("div", { class: "muted small" }, `The first 200 of ${s.p.length} corners.`) : "", shapeButtons());
  }

  function renderStatus() {
    const at = st.cursor ? `X ${num(snap(st.cursor[0]))}  Y ${num(snap(st.cursor[1]))} µm   ` : "";
    statusEl.textContent = at + TOOLS.find(([id]) => id === st.tool)[3];
  }

  function render() {
    refreshLayers();
    renderCells(); renderLayers(); renderProps(); renderStatus();
    undoBtn.disabled = !history.past.length; redoBtn.disabled = !history.future.length;
    saveBtn.disabled = !dirty() || st.busy;
    redraw();
  }

  // ---- saving

  async function save() {
    document.activeElement?.blur?.();     // takes over a number still being typed
    if (!dirty() || st.busy) return;
    if (st.points) { toast("Close or cancel (Esc) the polygon you are drawing first.", "error"); return; }
    if (st.added.length && deckDirty?.()) { toast("The deck has unsaved changes. Save the deck first: the new layers get mask cards in its file.", "error", 7000); return; }
    if (file.outside && st.backup && !confirm(`The layout is outside this project, so other projects may use it:\n\n${file.file}\n\nChange it?`)) return;
    st.busy = true;
    box.classList.add("busy");
    const saved = new Map(st.saved.map((c) => [c.id, c.shapes]));
    const send = (s) => {
      const src = s.src;
      if (s.k === "path" || s.k === "ref") return { k: s.k, src, dx: s.dx, dy: s.dy };
      if (s.k === "label") return { k: s.k, src, l: s.l, d: s.d, t: s.t, x: s.x, y: s.y };
      return { k: s.k, src, l: s.l, d: s.d, ...(src && fromFile.get(src.join("/")) === s.p ? {} : { p: s.p }) };
    };
    try {
      const r = await api.post("fab/layout-save", {
        path, design, base: file.base, deck_base: file.deck_base, backup: st.backup,
        cells: st.cells.map((c) => ({ name: c.name, src: c.src, shapes: c.shapes === saved.get(c.id) ? null : c.shapes.map(send) })),
        new_masks: st.added.map((m) => ({ name: m.name, gds: `${m.l}/${m.d}` })),
      });
      const name = theCell().name, look = view();
      const unused = st.cells.filter((c) => c.src === null).map((c) => c.name);
      st.backup = false;                  // <name>.gds.bak stays the file as this editor found it
      adopt(r.layout, name);
      st.views.set(st.cell, look);
      toast(`Saved ${basename(file.file)}` + (unused.length ? `. Give ${unused.join(", ")} a device in Devices… to simulate ${unused.length === 1 ? "it" : "them"}.` : ""), "info", unused.length ? 8000 : 4000);
      onSaved?.(r);
    } catch (e) {
      toast(e.message, "error", 9000);
    } finally {
      st.busy = false;
      box.classList.remove("busy");
      render();
    }
  }

  // ---- the window

  const m = modal("Layout editor", "lay-box");
  const box = m.body.parentElement;
  const front = () => [...document.querySelectorAll(".modal")].pop()?.contains(box);
  box.querySelector(".modal-head button").title = "Close";
  function escape() {                     // one thing at a time; it never closes the window, unlike in the other dialogs
    if (st.drag) st.drag = null;
    else if (st.points) st.points = null;
    else if (st.ruler) st.ruler = null;
    else if (st.tool !== "select") setTool("select");
    else if (st.sel.size) { st.sel = new Set(); render(); }
    redraw();
  }
  function onKey(e) {                     // on window, before the page's own keys
    if (!front()) return;
    const ctrl = e.ctrlKey || e.metaKey, key = e.key.length === 1 ? e.key.toLowerCase() : e.key;
    const typing = /^(INPUT|SELECT|TEXTAREA)$/.test(e.target.tagName) && e.target.type !== "checkbox";
    const take = () => { e.preventDefault(); e.stopPropagation(); };
    if (ctrl && key === "s") { take(); save(); return; }
    if (key === "Escape") { take(); if (typing) canvas.focus(); else escape(); return; }
    if (typing || st.busy) return;
    if (e.type === "keydown" && key === " ") { take(); st.space = true; canvas.style.cursor = "grab"; return; }
    if (ctrl) {
      const act = { z: e.shiftKey ? redo : undo, y: redo, d: duplicate, c: copy, x: () => { copy(); remove(); },
        v: () => paste(clip, clip.from === st.cell ? aside() : 0, clip.from === st.cell ? -aside() : 0),
        a: () => { st.sel = new Set(theCell().shapes.filter(visible).map((s) => s.u)); render(); } }[key];
      if (act) { take(); if (!st.drag) act(); }
      return;
    }
    if (e.altKey) return;
    const tool = TOOLS.find(([, , k]) => k.toLowerCase() === key), n = e.shiftKey ? 10 : 1;
    const act = tool ? () => setTool(tool[0]) : {
      Delete: remove, Backspace: () => { if (st.points) { st.points.pop(); if (!st.points.length) st.points = null; redraw(); } else remove(); },
      Enter: st.points ? () => closePolygon(e.shiftKey) : null, f: fit, "+": () => zoom(1.3), "=": () => zoom(1.3), "-": () => zoom(1 / 1.3),
      ArrowLeft: () => nudge(-1, 0, n), ArrowRight: () => nudge(1, 0, n), ArrowUp: () => nudge(0, 1, n), ArrowDown: () => nudge(0, -1, n),
    }[key];
    if (act && !(key === "Enter" && e.target.tagName === "BUTTON")) { take(); if (!st.drag) act(); }
  }
  const onKeyUp = (e) => { if (e.key === " ") { st.space = false; canvas.style.cursor = ""; } };
  const observer = new ResizeObserver(() => {
    const r = wrap.getBoundingClientRect(), dpr = window.devicePixelRatio || 1, first = !W;
    W = Math.floor(r.width); H = Math.floor(r.height);
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    if (first && W) fit();
    redraw();
  });
  m.setOnClose(() => {
    if (st.busy || (dirty() && !confirm("Close the layout editor without saving your edits?"))) return false;
    window.removeEventListener("keydown", onKey, true);
    window.removeEventListener("keyup", onKeyUp, true);
    observer.disconnect();
    current = null;
    return true;
  });

  m.body.append(
    h("div", { class: "lay-bar" }, h("span", { class: "seg" }, [...toolBtns.values()]), undoBtn, redoBtn,
      h("label", {}, "Grid ", gridSel, " µm"), h("button", { class: "icon", title: "Show the whole cell (F)", onclick: fit }, "⤢ Fit"),
      h("span", { class: "spacer" }), h("code", { class: "lay-file", title: file.file }, basename(file.file)), saveBtn),
    file.problem ? h("div", { class: "wz-notice err pad" }, `The deck's mask cards cannot be read: ${file.problem}`) : "",
    h("div", { class: "lay-cols" },
      h("div", { class: "lay-side" }, h("div", { class: "lay-h" }, "Cells"), cellsEl,
        h("div", { class: "lay-btns" }, h("button", { class: "small", title: "An empty cell", onclick: () => addCell(null) }, "+ Cell"),
          h("button", { class: "small", title: "A copy of this cell: for example the next gate length", onclick: () => addCell(theCell()) }, "Duplicate"),
          h("button", { class: "small", onclick: () => removeCell(theCell()) }, "Delete")),
        h("div", { class: "lay-h" }, "Layers"), layersEl, h("div", { class: "lay-btns" }, addLayer)),
      wrap, props));
  m.foot.append(statusEl, h("button", { onclick: () => m.close() }, "Close"));

  adopt(file, cell);
  // start on the coarsest grid that everything in the file lies on
  const coords = st.cells.flatMap((c) => c.shapes.flatMap((s) => (s.k === "poly" ? s.p.flat() : [])));
  const grids = GRIDS.filter((g) => g >= file.dbu * 0.999);
  const lies = (g) => coords.every((v) => Math.abs(v / g - Math.round(v / g)) < 1e-4);
  st.grid = coords.length ? [...grids].reverse().find((g) => g <= 0.1 && lies(g)) || grids[0] : 0.1;
  gridSel.append(...grids.map((g) => h("option", { value: g }, num(g))));
  gridSel.value = String(st.grid);
  current = { dirty };
  window.addEventListener("keydown", onKey, true);
  window.addEventListener("keyup", onKeyUp, true);
  observer.observe(wrap);
  setTool("select");
  render();
  canvas.focus();
}
