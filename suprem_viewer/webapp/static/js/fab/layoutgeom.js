// Polygon geometry of the layout editor: points are [x, y] in µm, polygons are lists of them (not closed).

export const signedArea = (p) => p.reduce((a, [x, y], i) => { const [u, v] = p[(i + 1) % p.length]; return a + x * v - u * y; }, 0) / 2;

export function bounds(points) {
  let x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
  for (const [x, y] of points) { x0 = Math.min(x0, x); y0 = Math.min(y0, y); x1 = Math.max(x1, x); y1 = Math.max(y1, y); }
  return [x0, y0, x1, y1];
}

export const rect = (x0, y0, x1, y1) => [[Math.min(x0, x1), Math.min(y0, y1)], [Math.max(x0, x1), Math.min(y0, y1)],
  [Math.max(x0, x1), Math.max(y0, y1)], [Math.min(x0, x1), Math.max(y0, y1)]];

/** An upright rectangle, whatever its first corner and direction. */
export function isRect(p) {
  if (p.length !== 4) return false;
  const [x0, y0, x1, y1] = bounds(p);
  if (!(x1 > x0 && y1 > y0) || !p.every(([x, y]) => (x === x0 || x === x1) && (y === y0 || y === y1))) return false;
  return p.every(([x, y], i) => { const [u, v] = p[(i + 1) % 4]; return (x === u) !== (y === v); });
}

export function inside(p, x, y) {
  let odd = false;
  for (let i = 0, j = p.length - 1; i < p.length; j = i++) {
    const [xi, yi] = p[i], [xj, yj] = p[j];
    if ((yi > y) !== (yj > y) && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) odd = !odd;
  }
  return odd;
}

/** The point of the segment a-b next to (x, y), and how far away it is. */
export function nearest(x, y, a, b) {
  const dx = b[0] - a[0], dy = b[1] - a[1], n = dx * dx + dy * dy;
  const t = n ? Math.max(0, Math.min(1, ((x - a[0]) * dx + (y - a[1]) * dy) / n)) : 0;
  const q = [a[0] + t * dx, a[1] + t * dy];
  return { point: q, distance: Math.hypot(x - q[0], y - q[1]) };
}

/** Without repeated points and points on a straight line between their neighbours. */
export function tidy(p) {
  const out = p.filter(([x, y], i) => { const [u, v] = p[(i + 1) % p.length]; return x !== u || y !== v; });
  return out.filter((b, i) => {
    const a = out[(i + out.length - 1) % out.length], c = out[(i + 1) % out.length];
    return Math.abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) > 1e-12;
  });
}

/** Two edges that are not neighbours touch or cross. */
export function crossesItself(p) {
  const side = (a, b, c) => Math.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  const on = (a, b, c) => Math.min(a[0], b[0]) <= c[0] && c[0] <= Math.max(a[0], b[0]) && Math.min(a[1], b[1]) <= c[1] && c[1] <= Math.max(a[1], b[1]);
  const n = p.length;
  for (let i = 0; i < n; i++) {
    for (let j = i + 2; j < n; j++) {
      if (i === 0 && j === n - 1) continue;
      const a = p[i], b = p[i + 1], c = p[j], d = p[(j + 1) % n];
      const s = [side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b)];
      if (s[0] !== s[1] && s[2] !== s[3]) return true;
      if ((s[0] === 0 && on(a, b, c)) || (s[1] === 0 && on(a, b, d)) || (s[2] === 0 && on(c, d, a)) || (s[3] === 0 && on(c, d, b))) return true;
    }
  }
  return false;
}

/** Edge i (from point i to the next) moved sideways, through the point (x, y); to(v) puts a coordinate on the grid.
 *  An upright edge lands on the grid itself. */
export function moveEdge(p, i, x, y, to, round) {
  const j = (i + 1) % p.length, a = p[i], b = p[j];
  let dx, dy;
  if (a[0] === b[0]) { dx = to(x) - a[0]; dy = 0; }
  else if (a[1] === b[1]) { dx = 0; dy = to(y) - a[1]; }
  else {
    const len = Math.hypot(b[0] - a[0], b[1] - a[1]), n = [-(b[1] - a[1]) / len, (b[0] - a[0]) / len];
    const d = to((x - a[0]) * n[0] + (y - a[1]) * n[1]);
    dx = d * n[0]; dy = d * n[1];
  }
  return p.map((q, k) => (k === i || k === j ? [round(q[0] + dx), round(q[1] + dy)] : q));
}

/** Point i moved to (x, y). A rectangle stays one: its opposite corner holds. */
export function movePoint(p, i, x, y) {
  if (!isRect(p)) return p.map((q, k) => (k === i ? [x, y] : q));
  const [ox, oy] = p[i];
  return p.map(([u, v]) => [u === ox ? x : u, v === oy ? y : v]);
}
