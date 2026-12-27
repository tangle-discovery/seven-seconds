"""python page/tools/shot.py OUT.png [--phone] [--q 'stats&still'] [--js 'code'] [--wait s] [--from file]   one picture of the page in headless Chromium; prints errors, requests and counts"""
import sys, time, pathlib, functools; print = functools.partial(print, flush=True); from playwright.sync_api import sync_playwright
a = sys.argv[1:]; o = lambda k, d=None: a[a.index("--" + k) + 1] if "--" + k in a else d; root = pathlib.Path(__file__).resolve().parent.parent; W, H = (390, 844) if "--phone" in a else (1440, 900)
if "--size" in a: W, H = map(int, o("size").split("x"))
with sync_playwright() as p:
    b = p.chromium.launch(args=["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist", "--no-sandbox"]); pg = b.new_page(viewport=dict(width=W, height=H)); t = time.time(); pg.on("console", lambda m: print("  page:", m.text[:900])); pg.on("pageerror", lambda e: print("  ERROR:", (e.stack or str(e))[:900])); pg.on("request", lambda r: r.url.startswith("file:") or r.url.startswith("data:") or r.url.startswith("blob:") or print("  REQUEST", r.url))
    pg.goto(f"file://{root}/{o('from', 'index.html')}?keep&manual&" + o("q", "stats")); pg.wait_for_function("window.K && K.dr.last && (K.ready || location.search.includes('coarse'))", timeout=400000); print(f"  first live picture after {time.time() - t:.1f} s")
    outs = a[0].split(","); jss = (o("js") or "").split(";;")
    for i, f in enumerate(outs):
        if i < len(jss) and jss[i]: print("  js:", pg.evaluate("async () => { " + jss[i] + " }"))
        t = time.time(); pg.evaluate("([n, ms]) => { let t = performance.now(); for (let i = 0; i < n; i++) K.frame(t += ms, true); K.dr.gl.finish(); }", [int(o("frames", "1")), float(o("ms", "33"))]); pg.wait_for_timeout(1100 if i == 0 else 100); pg.screenshot(path=f, timeout=400000); print(f"  {f} {time.time() - t:.1f} s")
    print("  ", pg.evaluate("JSON.stringify(K.dr.stats)"), "multi", pg.evaluate("K.dr.multi")); b.close()
