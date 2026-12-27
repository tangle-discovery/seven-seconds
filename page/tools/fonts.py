"""Subset the two open typefaces. usage: python tools/fonts.py DIR_WITH_TTFS
Routed Gothic (c) 2017 Darren Embry, SIL OFL 1.1, reserved font name, so the subset is renamed "Knee Engraved".
Old Standard TT (c) 2006-2011 Alexey Kryukov, SIL OFL 1.1, renamed "Knee Book"."""
import sys, pathlib
from fontTools import subset
from fontTools.ttLib import TTFont
src = pathlib.Path(sys.argv[1]); out = pathlib.Path(__file__).resolve().parent.parent / 'fonts'
chars = ''.join(map(chr, range(32, 127))) + '·°²³×±µΩ–’‘“”…→←↑↓½¼éüöäßèçñ/≈≤≥−αρ'
for f, o, name in (('RG.ttf', 'engraved.woff', 'Knee Engraved'), ('OST-Regular.ttf', 'book.woff', 'Knee Book'), ('OST-Italic.ttf', 'book-italic.woff', 'Knee Book')):
    opt = subset.Options(); opt.layout_features = ['kern', 'liga']; opt.hinting = False; opt.flavor = 'woff'
    font = subset.load_font(src / f, opt); s = subset.Subsetter(opt); s.populate(text=chars); s.subset(font)
    for r in font['name'].names:
        if r.nameID in (1, 3, 4, 6, 16): r.string = name.replace(' ', '') if r.nameID == 6 else name
    font.flavor = 'woff'; font.save(out / o); print(o, (out / o).stat().st_size)
