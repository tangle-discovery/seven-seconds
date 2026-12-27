// How everything turns. Tooth numbers from design/knee.json; the knee's own angle, torque and speed over a step from page/data/motion.json.
import { rot, mul, move, clamp } from './math.js';
export function makeMotion(knee, data, rows, M) {
  const s1 = knee.gear.stage1, s2 = knee.gear.stage2, r1 = 1 + s1.z_ring / s1.z_sun, r2 = 1 + s2.z_ring / s2.z_sun, base = ['still', 'motor', 'middle', 'knee'];
  const kinds = [], keyOf = new Map(), kind = k => { if (!keyOf.has(k)) { keyOf.set(k, kinds.length); kinds.push(k); } return keyOf.get(k); }; base.forEach(kind); for (const p of ['planet1', 'planet2']) for (let i = 0; i < 3; i++) kind(p + ':' + i);
  let n = 0; for (const r of rows) n += r.count; const group = new Uint8Array(n);
  for (const r of rows) for (let k = 0; k < r.count; k++) { const q = (r.first + k) * 12, m = r.mesh.mid, x = M[q] * m[0] + M[q + 1] * m[1] + M[q + 2] * m[2] + M[q + 3], y = M[q + 4] * m[0] + M[q + 5] * m[1] + M[q + 6] * m[2] + M[q + 7]; group[r.first + k] = /^planet[12]$/.test(r.turns) ? kind(r.turns + ':' + (Math.round(Math.atan2(y, x) / (2 * Math.PI / 3)) + 3) % 3) : r.twist ? 0 : kind(r.turns); }
  const speed = { still: 0, motor: r1 * r2, middle: r2, knee: 1 }, G = new Float32Array(16 * 32), mats = kinds.map(() => rot(0));
  const pose = a => { kinds.forEach((k, i) => { const p = /^planet([12]):(\d)$/.exec(k); let m; if (p) { const s = p[1] === '1' ? s1 : s2, c = (p[1] === '1' ? r2 : 1) * a, f = p[2] * 2 * Math.PI / 3, w = c * (1 - s.z_ring / s.z_planet), x = s.centre_mm * Math.cos(f), y = s.centre_mm * Math.sin(f); m = mul(mul(move(s.centre_mm * Math.cos(f + c), s.centre_mm * Math.sin(f + c), 0), rot(w)), move(-x, -y, 0)); } else { const [b, f] = k.split('*'); m = rot(a * (speed[b] ?? 0) * (f ? +f : 1)); } mats[i] = m; G.set(m, i * 16); }); return G; };
  const C = data.cycles, wrap = x => ((x % 1) + 1) % 1, tab = (a, f) => { const n = a.length, x = wrap(f) * n, i = Math.floor(x) % n, t = x - Math.floor(x); return a[i] * (1 - t) + a[(i + 1) % n] * t; };
  return { kinds, group, mats, G, pose, ratio: r1 * r2, r1, r2, C, tab, bend: 0 };
}
