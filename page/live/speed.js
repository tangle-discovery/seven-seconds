// The governor. A frame is only sent when the one before it is finished, so nothing queues. Fast machines climb to full quality; slow ones never get an ugly picture:
// they lay one full picture tile by tile, show it when it is whole, and only while a hand moves something do they draw a quick plain one.
export const LEVELS = [
  { px: 1, tol: .7, min: .7, aa: 4, lite: 0, every: 1, pre: 1 }, { px: .8, tol: 1, min: .9, aa: 4, lite: 0, every: 1, pre: 1 }, { px: .68, tol: 1.5, min: 1.1, aa: 4, lite: 0, every: 2, pre: 1 }, { px: .56, tol: 2.4, min: 1.5, aa: 0, lite: 0, every: 4, pre: 1 }, { px: .5, tol: 5, min: 2.2, aa: 0, lite: 1, every: 8, pre: 1 }];
const TILED = { tol: 1.4, min: 1.1, aa: 0, lite: 0, every: 4, pre: 1, far: 1 }, QUICK = { tol: 7, min: 3, aa: 0, lite: 1, every: 8, pre: 1, far: 1 };
export function makeSpeed(dr, resize, fixed, small) {
  const gl = dr.gl, base = Math.min(devicePixelRatio || 1, small ? 2 : 1.75); let level = fixed ?? 4, sync = null, sent = 0, rest = 0, n = 0, avg = 0, good = 0, bad = 0, roof = 0, roofAt = 0; const G = { ms: 0, frames: 0, settled: false, slow: false, nx: 8, ny: 5, level: () => level };
  const px = q => Math.max(.6, base * q), set = l => { level = Math.min(LEVELS.length - 1, Math.max(0, l)); G.slow = false; Object.assign(dr.Q, { far: 0 }, LEVELS[level]); if (small) dr.Q.tol *= 1.3; resize(px(LEVELS[level].px)); n = good = bad = avg = 0; };
  const crawl = () => { G.slow = true; G.settled = true; Object.assign(dr.Q, TILED); resize(Math.min(base, .8)); }; G.set = set; G.crawl = crawl; G.quick = on => Object.assign(dr.Q, on ? QUICK : TILED); G.fit = () => G.slow ? crawl() : set(level);
  G.ready = now => { if (now < rest) return false; if (sync) { const s = gl.clientWaitSync(sync, 0, 0); if (s === gl.TIMEOUT_EXPIRED) { if (fixed === undefined && !G.slow && now - sent > 900) G.late = true; return false; } gl.deleteSync(sync); sync = null; const ms = performance.now() - sent; G.ms = ms; n++; G.frames++; if (G.slow) { G.mean = G.mean ? G.mean * .9 + ms * .1 : ms; G.worst = Math.max(G.worst ?? 0, ms); rest = performance.now() + Math.min(900, Math.max(30, ms)); return false; } // as long idle as it drew, so that the browser can breathe
      if (fixed !== undefined) { G.settled = true; return true; } if (n < 2 && !G.late) return true; // the first frame after a change also builds shaders
      if (n < 2) { G.late = false; return true; } if (ms > 260 || G.late) { G.late = false; if (++bad >= 2) crawl(); return true; } avg = avg ? avg * .8 + ms * .2 : ms;
      if (avg > 40) { if (++bad > 5) { roof = level + 1; roofAt = now; level === LEVELS.length - 1 ? crawl() : set(level + 1); G.settled = true; return true; } } else bad = 0; if (avg < 15) good++; else good = 0;
      const top = now - roofAt < 25000 ? roof : 0; if (level > Math.max(top, small ? 1 : 0) && good >= (level > 2 ? 3 : 30)) set(level - 1); else if (n > 8 || level <= 2) G.settled = true; } return true; };
  G.whole = () => { const w = G.mean ?? 60; G.mean = null; if (w > 80 && G.nx < 18) { G.nx = Math.ceil(G.nx * 1.35); G.ny = Math.ceil(G.ny * 1.3); } else if (w < 25 && G.nx > 3) { G.nx = Math.max(3, G.nx - 2); G.ny = Math.max(2, G.ny - 1); } };
  G.sent = () => { sync = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0); gl.flush(); sent = performance.now(); }; set(level); return G;
}
