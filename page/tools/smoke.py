"""python page/tools/smoke.py [FILE]: opens the page from the file, small and coarse, and fails if it throws, asks for anything, or draws no live frame. Run it before every save."""
import sys, time, pathlib; from playwright.sync_api import sync_playwright
f = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parent.parent / "index.html").resolve(); bad = []; t = time.time()
with sync_playwright() as p:
    b = p.chromium.launch(args=["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist", "--no-sandbox"]); pg = b.new_page(viewport=dict(width=300, height=200))
    pg.on("pageerror", lambda e: bad.append("throws: " + (e.stack or str(e))[:700])); pg.on("console", lambda m: m.type == "error" and bad.append("console: " + m.text[:300])); pg.on("request", lambda r: r.url.startswith(("file:", "data:", "blob:")) or bad.append("asks for " + r.url)); pg.goto(f"file://{f}?keep&manual&level=6")
    try:
        while not bad and time.time() - t < 200:
            if pg.evaluate("!!(window.K && K.dr.last)"): break
            pg.wait_for_timeout(300)
        for js in ("K.S.saw.d = 0", "K.S.saw.d = K.S.saw.out; K.S.open = .7", "K.S.open = 0", "K.flow && K.flow.start('current')", "K.flow && K.flow.stop()"): bad or pg.evaluate("(js) => { (0, eval)(js); K.frame(performance.now(), true); K.frame(performance.now() + 40, true); }", js)
        seen = pg.evaluate("(() => { const c = document.createElement('canvas'); c.width = c.height = 40; const x = c.getContext('2d'); x.drawImage(document.querySelector('#c'), 0, 0, 40, 40); const d = x.getImageData(0, 0, 40, 40).data; let lo = 255, hi = 0; for (let i = 0; i < d.length; i += 4) { lo = Math.min(lo, d[i]); hi = Math.max(hi, d[i]); } return [lo, hi, K.dr.stats.tris]; })()") if not bad else [0, 0, 0]
        if not bad and (seen[1] - seen[0] < 30 or seen[2] < 1000): bad.append(f"nothing to see: {seen}")
    except Exception as e: bad.append(str(e)[:500])
    b.close()
print("SMOKE", "FAILS: " + "\n".join(bad) if bad else f"passes, darkest and brightest {seen[:2]}, {seen[2]:,.0f} triangles", f"{time.time() - t:.0f} s"); sys.exit(bool(bad))
