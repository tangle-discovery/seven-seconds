"""python page/tools/first.py [wide] [tall]: the loop that plays on the page before the machine is there: one whole step of the walk, drawn by the page itself at full quality from its opening camera, as an animated webp.
Frames are kept in scratch/page/first until the look changes (--again draws them anew). Then run node page/build.mjs. Four times slower than life, as the page's sentence says."""
import base64, io, json, pathlib, shutil, sys, time; from PIL import Image; from playwright.sync_api import sync_playwright
root = pathlib.Path(__file__).resolve().parent.parent; (root / "first").mkdir(exist_ok=True); keep = root.parent / "scratch/page/first"; "--again" in sys.argv and shutil.rmtree(keep, ignore_errors=True); keep.mkdir(parents=True, exist_ok=True); page = keep / "page.html"; page.exists() or shutil.copy(root / "index.html", page)
period = json.loads((root / "data/motion.json").read_text())["cycles"]["walk_robot"]["period_s"] * 4000; want = [a for a in sys.argv[1:] if a[0] != "-"]
with sync_playwright() as p:
    for name, W, H, d, n, room in (("wide", 960, 540, 1, 24, 350e3), ("tall", 390, 844, 1.08, 16, 190e3)):
        if want and name not in want: continue
        files = [keep / f"{name}-{k:02d}.png" for k in range(n)]
        if not all(f.exists() for f in files):
            b = p.chromium.launch(args=["--use-gl=angle", "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--ignore-gpu-blocklist", "--no-sandbox"]); pg = b.new_context(viewport=dict(width=W, height=H), device_scale_factor=d).new_page(); pg.set_default_timeout(900000); pg.on("pageerror", lambda e: print("ERROR", str(e)[:600], flush=True)); pg.goto(f"file://{page}?keep&manual&still&level=0"); pg.wait_for_function("window.K && K.ready")
            for k, f in enumerate(files):
                if f.exists(): continue
                t = time.time(); u = pg.evaluate("(q) => { K.S.phase = q; K.dials.step(3); K.frame(performance.now(), true); return document.querySelector('#c').toDataURL('image/png'); }", k / n); Image.open(io.BytesIO(base64.b64decode(u.split(",")[1]))).convert("RGB").save(f); print(f.name, f"{time.time() - t:.0f} s", flush=True)
            b.close()
        im = [Image.open(f) for f in files]; q = 72
        while True:
            im[0].save(root / "first" / f"{name}.webp", save_all=True, append_images=im[1:], duration=[round(period * (k + 1) / n) - round(period * k / n) for k in range(n)], loop=0, quality=q, method=4, kmin=9, kmax=40); s = (root / "first" / f"{name}.webp").stat().st_size
            if s < room or q < 35: break
            q -= 6
        print(name, im[0].size, n, "frames", s, "bytes, quality", q, flush=True)
