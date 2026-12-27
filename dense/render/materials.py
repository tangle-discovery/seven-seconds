"""Every material at true scale, 1 Blender unit = 1 mm. Runs inside Blender. get(key) returns the material.

How metal is made real here: the marks are not a picture laid on, they follow how the part was made. Each object carries the
axis it was turned about (prep.lathe); round that axis lie the grooves of the tool as anisotropy and as a slope of the
normal; every face that does not belong to the turned body is taken as milled and gets the arcs of an end mill (flat) or
the up and down lines of its flank (walls). Edges are broken with the Bevel node and rubbed a little brighter."""
import bpy, math

BEVEL_SAMPLES = 4
AO = True


class G:
    """tiny helper to write node trees as formulas"""
    def __init__(s, nt): s.t = nt; s.x = 0
    def n(s, kind, **k):
        n = s.t.nodes.new(kind); s.x += 30; n.location = (s.x, -(s.x * 7) % 900)
        for a, v in k.items(): setattr(n, a, v)
        return n
    def put(s, sock, v):
        if isinstance(v, bpy.types.NodeSocket): s.t.links.new(v, sock)
        elif v is not None:
            if hasattr(sock.default_value, '__len__') and not hasattr(v, '__len__'): v = [v] * len(sock.default_value)
            if hasattr(v, '__len__') and len(sock.default_value) == 4 and len(v) == 3: v = (*v, 1)
            sock.default_value = v
    def m(s, op, a, b=None, c=None, clamp=False):
        n = s.n('ShaderNodeMath', operation=op, use_clamp=clamp)
        for i, v in enumerate((a, b, c)):
            if v is not None: s.put(n.inputs[i], v)
        return n.outputs[0]
    def add(s, a, b): return s.m('ADD', a, b)
    def sub(s, a, b): return s.m('SUBTRACT', a, b)
    def mul(s, a, b): return s.m('MULTIPLY', a, b)
    def div(s, a, b): return s.m('DIVIDE', a, b)
    def v(s, op, a, b=None, scale=None):
        n = s.n('ShaderNodeVectorMath', operation=op); s.put(n.inputs[0], a)
        if b is not None: s.put(n.inputs[1], b)
        if scale is not None: s.put(n.inputs['Scale'], scale)
        return n.outputs['Value'] if op in ('LENGTH', 'DOT_PRODUCT', 'DISTANCE') else n.outputs['Vector']
    def xyz(s, x, y, z=0.0):
        n = s.n('ShaderNodeCombineXYZ'); s.put(n.inputs[0], x); s.put(n.inputs[1], y); s.put(n.inputs[2], z); return n.outputs[0]
    def sep(s, v):
        n = s.n('ShaderNodeSeparateXYZ'); s.put(n.inputs[0], v); return n.outputs
    def noise(s, scale, vec=None, w=None, detail=2.0, rough=0.5, dim=None, color=False):
        dim = dim or ('1D' if vec is None else ('4D' if w is not None else '3D'))
        n = s.n('ShaderNodeTexNoise', noise_dimensions=dim)
        if vec is not None: s.put(n.inputs['Vector'], vec)
        if w is not None: s.put(n.inputs['W'], w)
        s.put(n.inputs['Scale'], scale); s.put(n.inputs['Detail'], detail); s.put(n.inputs['Roughness'], rough)
        return n.outputs['Color' if color else 'Fac']
    def ramp(s, x, a, b, c=0.0, d=1.0, smooth=True):
        n = s.n('ShaderNodeMapRange', interpolation_type='SMOOTHSTEP' if smooth else 'LINEAR')
        for i, v in enumerate((x, a, b, c, d)): s.put(n.inputs[i], v)
        return n.outputs[0]
    def mix(s, f, a, b, kind='RGBA', blend='MIX'):
        n = s.n('ShaderNodeMix', data_type=kind)
        if kind == 'RGBA': n.blend_type = blend; i = (6, 7, 2)
        elif kind == 'VECTOR': i = (4, 5, 1)
        else: i = (2, 3, 0)
        s.put(n.inputs[0], f); s.put(n.inputs[i[0]], a); s.put(n.inputs[i[1]], b); return n.outputs[i[2]]
    def attr(s, name, vec=True):
        n = s.n('ShaderNodeAttribute', attribute_type='OBJECT', attribute_name=name); return n.outputs['Vector' if vec else 'Fac']
    def world(s, v, kind='VECTOR', back=False):
        n = s.n('ShaderNodeVectorTransform', vector_type=kind, convert_from='WORLD' if back else 'OBJECT', convert_to='OBJECT' if back else 'WORLD')
        s.put(n.inputs[0], v); return n.outputs[0]


def frame_group():
    """where am I on the part: lathe frame, distance along the profile, is this face turned, direction of the marks"""
    g = bpy.data.node_groups.get('Frame')
    if g: return g
    g = bpy.data.node_groups.new('Frame', 'ShaderNodeTree'); I = g.interface
    for nm, ty in (('P', 'Vector'), ('Ng', 'Vector'), ('Et', 'Vector'), ('Meridian', 'Vector'), ('S', 'Float'), ('R', 'Float'), ('Turned', 'Float'),
                   ('Flat', 'Float'), ('MillU', 'Float'), ('MillV', 'Float'), ('MillTan', 'Vector'), ('MillDir', 'Vector'), ('Seed', 'Float')):
        I.new_socket(nm, in_out='OUTPUT', socket_type='NodeSocket' + ty)
    q = G(g); out = q.n('NodeGroupOutput')
    P = q.n('ShaderNodeTexCoord').outputs['Object']
    Ng = q.v('NORMALIZE', q.world(q.n('ShaderNodeNewGeometry').outputs['True Normal'], 'NORMAL', back=True))
    a = q.attr('lathe_axis'); o = q.attr('lathe_org'); has = q.attr('lathe', False); seed = q.attr('seed', False)
    d = q.v('SUBTRACT', P, o); z = q.v('DOT_PRODUCT', d, a); rad = q.v('SUBTRACT', d, q.v('SCALE', a, scale=z))
    r = q.v('LENGTH', rad); er = q.v('NORMALIZE', rad); et = q.v('CROSS_PRODUCT', a, er)
    nt = q.m('ABSOLUTE', q.v('DOT_PRODUCT', Ng, et)); turned = q.mul(q.ramp(nt, 0.09, 0.03), has)
    nz = q.v('DOT_PRODUCT', Ng, a); nr = q.v('DOT_PRODUCT', Ng, er)
    mer = q.v('CROSS_PRODUCT', et, Ng); s = q.sub(q.mul(r, nz), q.mul(z, nr))
    flat = q.ramp(q.m('ABSOLUTE', nz), 0.85, 0.95)
    h = q.v('NORMALIZE', q.v('CROSS_PRODUCT', a, Ng))                                # level direction in a wall
    # in-plane directions of a flat face, taken from a helper that never runs along a
    e1 = q.v('NORMALIZE', q.v('CROSS_PRODUCT', a, (0.31, 0.57, 0.76))); e2 = q.v('CROSS_PRODUCT', a, e1)
    fu, fv = q.v('DOT_PRODUCT', P, e1), q.v('DOT_PRODUCT', P, e2)
    # end mill 10 mm, step over 6 mm: arcs
    vv = q.sub(q.m('PINGPONG', q.add(fv, 300.0), 3.2), 0.6); root = q.m('SQRT', q.m('MAXIMUM', q.sub(25.0, q.mul(vv, vv)), 0.5))
    arc = q.add(fu, root); sl = q.div(q.mul(vv, -1.0), root)
    dirf = q.v('NORMALIZE', q.v('ADD', e1, q.v('SCALE', e2, scale=sl))); tanf = q.v('CROSS_PRODUCT', a, dirf)
    wall = q.v('DOT_PRODUCT', P, h)
    vals = dict(P=P, Ng=Ng, Et=q.world(et), Meridian=q.world(mer), S=s, R=r, Turned=turned, Flat=flat, MillU=q.mix(flat, wall, arc, 'FLOAT'), MillV=q.mix(flat, z, fv, 'FLOAT'),
                MillTan=q.world(q.mix(flat, a, tanf, 'VECTOR')), MillDir=q.world(q.mix(flat, h, dirf, 'VECTOR')), Seed=seed)
    for k, v in vals.items(): q.put(out.inputs[k], v)
    return g


# ---------------------------------------------------------------------------------------------------------------- table
# base colour (linear), metal 0..1, rough, aniso, how it was finished, pitch mm and slope of the marks, bevel mm, extras
D = dict(base=(.5, .5, .5), metal=1.0, rough=.3, aniso=0.0, finish='plain', pitch=.12, slope=.05, bevel=.12, edge=.0, var=.06, grain=0.0, grain_mm=.05,
         coat=0.0, coat_rough=.08, coat_tint=(1, 1, 1), ior=1.5, spec=.5, sub=0.0, smudge=.10, dust=0.0, wave=0.0, wave_mm=2.0, vary=.04, sheen=0.0, trans=0.0)
T = {
 'alu_anodised_black': dict(base=(.0165, .0158, .0165), metal=0.0, ior=1.78, rough=.33, aniso=.72, finish='machined', pitch=.16, slope=.035, bevel=.22, edge=.35, edge_col=(.10, .10, .105), grain=.05, grain_mm=.03, var=.10, smudge=.14, dust=.25),
 'alu_machined': dict(base=(.74, .745, .755), rough=.38, aniso=.50, finish='machined', pitch=.20, slope=.050, path=.035, bevel=.18, edge=.30, edge_col=(.93, .93, .94), var=.07),
 'alu_blasted': dict(base=(.50, .505, .515), rough=.52, finish='plain', grain=.11, grain_mm=.07, coat=.25, coat_rough=.45, bevel=.25, edge=.20, edge_col=(.68, .685, .69), var=.05, smudge=.06, dust=.12),
 'alu_turned': dict(base=(.80, .805, .815), rough=.20, aniso=.70, finish='machined', pitch=.12, slope=.045, bevel=.18, edge=.25, edge_col=(.93, .93, .94), var=.07),
 'steel_ground': dict(base=(.53, .525, .515), rough=.095, aniso=.55, finish='ground', pitch=.05, slope=.018, bevel=.12, edge=.2, edge_col=(.75, .75, .74), var=.035, smudge=.05),
 'steel_gear': dict(base=(.40, .39, .375), rough=.22, aniso=.55, finish='gear', pitch=.045, slope=.030, bevel=.10, edge=.45, edge_col=(.66, .65, .63), var=.08, vary=.07),
 'steel_turned': dict(base=(.50, .49, .475), rough=.22, aniso=.65, finish='machined', pitch=.10, slope=.045, bevel=.14, edge=.3, edge_col=(.70, .69, .68), var=.08),
 'steel_bright': dict(base=(.60, .595, .585), rough=.07, aniso=.2, finish='ground', pitch=.03, slope=.006, bevel=.08, var=.03),
 'steel_black_oxide': dict(base=(.030, .029, .031), metal=.55, ior=1.9, rough=.30, finish='plain', bevel=.10, edge=.5, edge_col=(.16, .155, .15), grain=.05, grain_mm=.04, coat=.25, coat_rough=.22, var=.10),
 'steel_stainless': dict(base=(.60, .585, .565), rough=.21, aniso=.4, finish='machined', pitch=.09, slope=.03, bevel=.10, var=.07),
 'steel_spring': dict(base=(.36, .35, .34), rough=.20, finish='plain', aniso=0, bevel=.05, grain=.03, var=.08),
 'lamination': dict(base=(.33, .33, .345), rough=.33, finish='stack', pitch=.20, slope=.30, bevel=.04, var=.10),
 'lamination_sheet': dict(base=(.36, .37, .385), rough=.36, finish='ground', pitch=.10, slope=.02, aniso=.25, bevel=.02, var=.10, vary=.30, tarnish=(.20, .16, .11)),
 'copper_enamel': dict(base=(.70, .185, .050), rough=.26, finish='plain', coat=1.0, coat_rough=.07, coat_tint=(.98, .62, .36), bevel=.0, wave=.05, wave_mm=1.3, var=.05, vary=.12, smudge=.04, varnish=(.20, .034, .012)),
 'copper_bare': dict(base=(.93, .50, .335), rough=.22, finish='plain', grain=.03, bevel=.06, var=.12, tarnish=(.42, .17, .10)),
 'copper_tinned': dict(base=(.70, .69, .66), rough=.24, finish='plain', grain=.03, bevel=.03, wave=.05, wave_mm=.7),
 'solder': dict(base=(.66, .66, .665), rough=.16, finish='plain', bevel=.0, wave=.10, wave_mm=.6, grain=.03),
 'magnet_nickel': dict(base=(.64, .60, .535), rough=.10, finish='plain', bevel=.22, wave=.012, wave_mm=.55, grain=.018, grain_mm=.05, var=.05, smudge=.12),
 'brass': dict(base=(.83, .62, .27), rough=.18, aniso=.5, finish='machined', pitch=.10, slope=.035, bevel=.10, var=.06, tarnish=(.50, .32, .12)),
 'cage_polyamide': dict(base=(.62, .52, .33), metal=0, rough=.42, sub=.6, sub_mm=1.0, bevel=.12, grain=.03, grain_mm=.12, finish='plain'),
 'cage_brass': dict(base=(.83, .62, .27), rough=.22, aniso=.4, finish='machined', pitch=.10, slope=.035, bevel=.08, var=.08),
 'kapton': dict(base=(.80, .36, .050), metal=0, rough=.14, ior=1.7, wave=.05, wave_mm=2.5, bevel=.0, finish='plain', trans=.60, thick=(.80, .32, .04), density=6.0, smudge=.05),
 'nomex': dict(base=(.74, .66, .47), metal=0, rough=.62, finish='plain', grain=.10, grain_mm=.18, fibre=.06, bevel=.03, spec=.35),
 'glass_cord': dict(base=(.80, .78, .70), metal=0, rough=.50, finish='braid', pitch=.45, slope=.45, bevel=0, spec=.4),
 'resin': dict(base=(.52, .22, .060), metal=0, rough=.12, ior=1.54, finish='plain', wave=.06, wave_mm=1.8, bevel=0, trans=.62, thick=(.50, .17, .035), density=1.5, smudge=.03),
 'rubber_black': dict(base=(.021, .023, .026), metal=0, rough=.55, finish='plain', grain=.05, grain_mm=.08, bevel=.10, dust=.35, spec=.4),
 'viton_brown': dict(base=(.085, .034, .018), metal=0, rough=.42, finish='plain', grain=.03, grain_mm=.10, bevel=.08, dust=.2),
 'grease': dict(base=(.86, .60, .22), metal=0, rough=.10, ior=1.47, finish='plain', wave=.16, wave_mm=1.0, bevel=0, trans=.92, thick=(.86, .50, .09), density=.9, smudge=0),
 'pcb_black': dict(base=(.010, .0105, .011), metal=0, rough=.30, finish='weave', pitch=.45, slope=.012, bevel=.05, edge=0, coat=.3, coat_rough=.12, dust=.15),
 'pcb_green': dict(base=(.006, .060, .022), metal=0, rough=.26, finish='weave', pitch=.45, slope=.012, bevel=.05, coat=.4, coat_rough=.10, dust=.15),
 'ic_black': dict(base=(.016, .016, .017), metal=0, rough=.50, finish='plain', grain=.09, grain_mm=.035, bevel=.05, spec=.4),
 'ceramic_tan': dict(base=(.155, .062, .022), metal=0, rough=.42, finish='plain', grain=.04, grain_mm=.03, bevel=.05),
 'ceramic_grey': dict(base=(.25, .245, .235), metal=0, rough=.45, finish='plain', grain=.04, grain_mm=.03, bevel=.05),
 'gold': dict(base=(.95, .68, .30), rough=.20, finish='plain', grain=.03, bevel=.02, wave=.02, wave_mm=.5),
 'plastic_yellow': dict(base=(.78, .37, .006), metal=0, rough=.34, finish='plain', grain=.03, bevel=.15),
 'plastic_black': dict(base=(.014, .014, .015), metal=0, rough=.38, finish='plain', grain=.07, grain_mm=.06, bevel=.12, dust=.2),
 'plastic_white': dict(base=(.72, .71, .67), metal=0, rough=.36, finish='plain', grain=.03, bevel=.12, sub=.35, sub_mm=.8),
 'wire_red': dict(base=(.215, .020, .015), metal=0, rough=.50, finish='plain', wave=.075, wave_mm=1.9, grain=.05, grain_mm=.10, vary=.08, bevel=0, spec=.40, print=True),
 'wire_black': dict(base=(.016, .016, .017), metal=0, rough=.46, finish='plain', wave=.07, wave_mm=1.9, grain=.04, grain_mm=.10, bevel=0, print=True),
 'wire_white': dict(base=(.72, .71, .68), metal=0, rough=.32, finish='plain', wave=.035, wave_mm=1.6, bevel=0),
 'wire_yellow': dict(base=(.72, .46, .02), metal=0, rough=.32, finish='plain', wave=.035, wave_mm=1.6, bevel=0),
 'braid_black': dict(base=(.020, .020, .021), metal=0, rough=.42, finish='braid', pitch=.55, slope=.55, bevel=0),
 'heatshrink': dict(base=(.014, .014, .015), metal=0, rough=.30, finish='plain', wave=.09, wave_mm=2.2, bevel=.06),
 'label_plate': dict(base=(.74, .74, .73), metal=.0, rough=.33, finish='plain', grain=.02, bevel=.03),
 'paint_green': dict(base=(.020, .115, .060), metal=0, rough=.28, finish='plain', wave=.04, wave_mm=.8, bevel=.12, coat=.3),
 'cast_alu': dict(base=(.55, .555, .565), rough=.46, finish='plain', grain=.24, grain_mm=.30, bevel=.35, var=.10),
 'threadlock_blue': dict(base=(.010, .060, .36), metal=0, rough=.30, finish='plain', wave=.15, wave_mm=.5, bevel=0),
 'threadlock_green': dict(base=(.010, .26, .10), metal=0, rough=.25, finish='plain', wave=.15, wave_mm=.5, bevel=0),
 'torque_stripe': dict(base=(.72, .13, .010), metal=0, rough=.30, finish='plain', wave=.12, wave_mm=.6, bevel=0),
 'rubber_grey': dict(base=(.16, .165, .17), metal=0, rough=.58, finish='plain', grain=.05, grain_mm=.09, bevel=.10, dust=.2, spec=.35),
 'foil_gauge': dict(base=(.52, .30, .10), metal=.15, rough=.24, finish='plain', bevel=0, wave=.02, coat=.3),
 'steel_phosphated': dict(base=(.060, .060, .063), metal=.5, ior=1.8, rough=.52, finish='plain', grain=.10, grain_mm=.05, bevel=.10, edge=.35, edge_col=(.20, .20, .20)),
 'lcp': dict(base=(.70, .63, .46), metal=0, rough=.46, sub=.4, sub_mm=.6, bevel=.08, grain=.05, grain_mm=.10, finish='plain'),
 'glue': dict(base=(.10, .22, .085), metal=0, rough=.16, finish='plain', wave=.12, wave_mm=.8, sub=.5, sub_mm=.5, bevel=0),
 'foam_grey': dict(base=(.045, .047, .050), metal=0, rough=.9, finish='plain', grain=.45, grain_mm=.35, bevel=.3, spec=.2),
 'oil_film': dict(base=(.90, .72, .38), metal=0, rough=.04, ior=1.47, finish='plain', wave=.05, wave_mm=1.5, bevel=0, trans=.97, thick=(.80, .45, .10), density=.4, smudge=0),
 'silkscreen': dict(base=(.66, .65, .60), metal=0, rough=.55, finish='plain', grain=.05, bevel=0),
 'plastic_shell': dict(base=(.66, .665, .66), metal=0, rough=.40, finish='plain', grain=.05, grain_mm=.12, bevel=.35, smudge=.08, dust=.15),
 'wire_blue': dict(base=(.010, .070, .30), metal=0, rough=.32, finish='plain', wave=.035, wave_mm=1.6, bevel=0),
 'engraving': dict(base=(.42, .42, .425), metal=0, rough=.62, finish='plain', grain=.10, grain_mm=.05, bevel=0),
 'paint_white': dict(base=(.70, .70, .68), metal=0, rough=.32, finish='plain', wave=.05, wave_mm=.7, bevel=.2, coat=.2, dust=.15),
 'carbon': dict(base=(.014, .014, .015), metal=.25, rough=.32, finish='twill', pitch=2.0, slope=.10, bevel=.05, coat=1.0, coat_rough=.05),
 'flex_kapton': dict(base=(.40, .125, .012), metal=0, rough=.20, wave=.05, wave_mm=2.5, bevel=.0, finish='plain', coat=.4, coat_rough=.08),
 'hot_blue': dict(base=(.11, .15, .30), metal=1, rough=.20, aniso=.4, finish='machined', pitch=.1, slope=.03, bevel=.08, edge=.3, edge_col=(.6, .58, .55)),
 'felt': dict(base=(.155, .145, .122), metal=0, rough=.95, finish='plain', grain=.55, grain_mm=.12, bevel=.10, spec=.15, sheen=.4),
 'peek': dict(base=(.47, .35, .19), metal=0, rough=.40, finish='machined', pitch=.12, slope=.03, bevel=.10, var=.05),
 'titanium': dict(base=(.40, .375, .35), rough=.33, aniso=.4, finish='machined', pitch=.12, slope=.04, bevel=.12, edge=.2, edge_col=(.6, .58, .55)),
 'glass_fibre': dict(base=(.42, .42, .26), metal=0, rough=.40, finish='weave', pitch=.5, slope=.09, bevel=.05),
}


IMAGES = {}                    # drawings laid on a thing: name -> {file, x0, y0, w, h in mm}; filled from the job


def picture(q, name):
    """a drawing in true size, laid on from above"""
    d = IMAGES[name]; x, y, z = q.sep(q.n('ShaderNodeTexCoord').outputs['Object']); t = q.n('ShaderNodeTexImage', extension='CLIP', interpolation='Cubic'); t.image = bpy.data.images.load(d['file'], check_existing=True)
    q.put(t.inputs['Vector'], q.xyz(q.div(q.sub(x, d['x0']), d['w']), q.div(q.sub(y, d['y0']), d['h']))); return t


def print_sheet():
    """plotter paper, 90 g: warm white, a felt you see only in raking light, ink a little glossy"""
    m = bpy.data.materials.new('print_sheet'); m.use_nodes = True; q = G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']; P = q.n('ShaderNodeTexCoord').outputs['Object']; t = picture(q, 'sheet')
    col = q.mix(1.0, t.outputs['Color'], q.mix(q.noise(.02, P, detail=4), (.74, .735, .71), (.80, .795, .775)), blend='MULTIPLY'); hand = q.ramp(q.noise(.018, q.v('ADD', P, (70., 0, 0)), detail=5), .58, .75); col = q.mix(q.mul(hand, .10), col, (.45, .41, .35))
    c = q.v('ADD', q.v('SCALE', q.v('SUBTRACT', q.noise(3.0, P, detail=4, rough=.7, color=True), (.5, .5, .5)), scale=.16), q.v('SCALE', q.v('SUBTRACT', q.noise(.75, P, detail=3, rough=.6, color=True), (.5, .5, .5)), scale=.13)); n = q.v('NORMALIZE', q.v('ADD', q.n('ShaderNodeNewGeometry').outputs['Normal'], c))      # the tooth of the paper: fine felt and slow cockle
    q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], .68); q.put(b.inputs['Specular IOR Level'], .35); q.put(b.inputs['Normal'], n); return m


def steel_rule():
    """satin chrome on spring steel, etched black marks, years in a pocket"""
    m = bpy.data.materials.new('steel_rule'); m.use_nodes = True; q = G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']; P = q.n('ShaderNodeTexCoord').outputs['Object']; x, y, z = q.sep(P)
    flat = q.ramp(q.sep(q.n('ShaderNodeNewGeometry').outputs['True Normal'])[2], .8, .95); ink = q.mul(q.sep(picture(q, 'rule').outputs['Color'])[0], flat); worn = q.ramp(q.noise(.8, P, detail=5, rough=.7), .66, .84); ink = q.mul(ink, q.sub(1.0, q.mul(worn, .45)))
    lines = q.noise(1.0, q.v('MULTIPLY', P, (.05, 14.0, 1.0)), detail=3, rough=.6); stain = q.ramp(q.noise(.05, P, detail=6, rough=.65), .52, .78)
    col = q.mix(q.mul(stain, .30), (.56, .557, .545), (.44, .42, .38)); col = q.mix(ink, col, (.006, .006, .0065)); R = q.add(q.add(.50, q.mul(q.sub(lines, .5), .16)), q.mul(stain, .06))
    bv = q.n('ShaderNodeBevel', samples=4); bv.inputs['Radius'].default_value = .12; n = q.v('NORMALIZE', q.v('ADD', bv.outputs[0], q.v('SCALE', q.world((0, 1, 0)), scale=q.mul(q.sub(lines, .5), .10))))
    q.put(b.inputs['Base Color'], col); q.put(b.inputs['Metallic'], q.sub(1.0, ink)); q.put(b.inputs['Specular IOR Level'], .12); q.put(b.inputs['Roughness'], q.add(R, q.mul(ink, .35))); q.put(b.inputs['Anisotropic'], .5); q.put(b.inputs['Tangent'], q.world((1, 0, 0))); q.put(b.inputs['Anisotropic Rotation'], .25); q.put(b.inputs['Normal'], n); return m


PROPS = dict(graphite=dict(base=(.035, .035, .037), metal=.3, rough=.38, finish='plain', grain=.06), cedar=dict(base=(.45, .23, .10), metal=0, rough=.60, finish='plain', grain=.08, grain_mm=.2, bevel=.05),
             pencil_lacquer=dict(base=(.010, .055, .030), metal=0, rough=.14, finish='plain', wave=.03, wave_mm=.8, bevel=.15, coat=.6, coat_rough=.05, edge=.5, edge_col=(.30, .17, .08)))


HEAT = None                                                                 # job['heat'] while the picture of heat is made


def glow(q, sink, b, N, p):
    """every surface shines by its own temperature on one straight scale (heat.py). A skin sends out less at a flat angle, as every skin does: 1 minus what it mirrors.
    What falls on the neighbours is a quarter, so that a lit tooth is not read as a hot one. Paint and plating lose their colour, so that a red wire is not read as a hot one either"""
    H = HEAT; T = H['T']; own = q.attr('temp', False); x, y, z = q.sep(q.n('ShaderNodeNewGeometry').outputs['Position']); deg15 = math.pi / 12
    a = q.add(q.div(q.m('ARCTAN2', y, x), deg15), 24.5); k = q.m('FLOOR', a); loc = q.mul(q.sub(q.sub(a, k), .5), deg15); r = q.m('SQRT', q.add(q.mul(x, x), q.mul(y, y)))
    hot = q.m('COMPARE', q.m('FLOORED_MODULO', q.m('FLOOR', q.mul(k, .5)), 3.0), float(H['hot']), .4); two = lambda n: q.mix(hot, T[n + 'B'], T[n], 'FLOAT')
    half = H['tw'] / 2; u = q.div(q.sub(q.mul(r, q.m('SINE', q.m('ABSOLUTE', loc))), half), q.sub(q.mul(r, math.sin(deg15 / 2)), half))      # 0 at the tooth, 1 in the middle of the slot
    slot = q.mix(q.ramp(u, .25, .75, smooth=False), two('slot'), two('hot'), 'FLOAT'); out = q.m('MAXIMUM', q.ramp(z, H['z0'] + .5, H['z0'] - .5, smooth=False), q.ramp(z, H['z1'] - .5, H['z1'] + .5, smooth=False)); coil = q.mix(out, slot, two('ends'), 'FLOAT')
    iron = q.mix(q.ramp(r, H['ry'] - .5, H['ry'] + .5, smooth=False), two('teeth'), T['yoke'], 'FLOAT')
    t = q.mix(q.m('GREATER_THAN', own, 0.0), q.mix(q.m('GREATER_THAN', own, -1.5), iron, coil, 'FLOAT'), own, 'FLOAT')
    c = q.n('ShaderNodeValToRGB'); R = H['ramp']; e = c.color_ramp.elements; c.color_ramp.interpolation = 'LINEAR'
    while len(e) < len(R): e.new(.5)
    for i, v in enumerate(R): e[i].position = i / (len(R) - 1)
    for i, v in enumerate(R): e[i].color = (*v, 1)
    q.put(c.inputs[0], q.div(q.sub(t, H['air']), H['limit'] - H['air'])); fr = q.n('ShaderNodeFresnel'); fr.inputs[0].default_value = 1.5; q.put(fr.inputs[1], N)
    lp = q.n('ShaderNodeLightPath').outputs; far = q.m('MAXIMUM', lp['Is Diffuse Ray'], lp['Is Glossy Ray']); em = q.n('ShaderNodeEmission'); q.put(em.inputs['Color'], c.outputs[0])
    q.put(em.inputs['Strength'], q.mul(q.mul(q.sub(1.0, q.mul(far, .75)), q.mul(q.sub(1.0, fr.outputs[0]), 1 / .96)), 1 - p['trans'])); ad = q.n('ShaderNodeAddShader'); old = sink.inputs[0].links[0].from_socket
    q.t.links.new(old, ad.inputs[0]); q.t.links.new(em.outputs[0], ad.inputs[1]); q.t.links.new(ad.outputs[0], sink.inputs[0]); I = b.inputs['Base Color']; bw = q.n('ShaderNodeRGBToBW')
    if I.is_linked: q.t.links.new(I.links[0].from_socket, bw.inputs[0]); q.t.links.new(bw.outputs[0], I)
    else: I.default_value = (sum(I.default_value[:3]) / 3,) * 3 + (1,)
    b.inputs['Coat Tint'].default_value = (1, 1, 1, 1)


def get(key, cutface=False):
    if key in ('print_sheet', 'steel_rule'): return bpy.data.materials.get(key) or globals()[key]()
    if key in PROPS: T[key] = PROPS[key]
    nm = key + ('_cutface' if cutface else '')
    m = bpy.data.materials.get(nm)
    if m: return m
    p = dict(D); p.update(T.get(key, {}))
    if key not in T: print('unknown material', key)
    if cutface: p = cut_look(key, p)
    return make(nm, p)


# cut faces, finished like a cut-away show model: every metal keeps a face of its own. lines: straight, all one way across the face.
# rim: a line along the edge of the cut, as wide as the hardened case or the plating (seen from inside with short rays)
CUT = {
 'alu': dict(base=(.62, .606, .582), rough=.27, aniso=.60, pitch=.34, slope=.12, lines=.16),
 'cast': dict(base=(.61, .615, .625), rough=.33, aniso=.50, pitch=.34, slope=.10, lines=.13),
 'steel_gear': dict(base=(.29, .30, .315), rough=.24, aniso=.40, pitch=.09, slope=.018, rim=.20, rim_col=(.58, .59, .61)),
 'steel_ground': dict(base=(.44, .45, .465), rough=.20, aniso=.40, pitch=.09, slope=.014),
 'steel_phosphated': dict(base=(.33, .318, .30), rough=.26, aniso=.40, pitch=.10, slope=.020, rim=.05, rim_col=(.05, .05, .052)),
 'steel_black_oxide': dict(base=(.36, .35, .335), rough=.26, aniso=.40, pitch=.10, slope=.020, rim=.04, rim_col=(.04, .04, .042)),
 'steel': dict(base=(.37, .38, .395), rough=.26, aniso=.40, pitch=.12, slope=.022),
 'magnet': dict(base=(.135, .130, .126), rough=.46, aniso=.0, pitch=.12, slope=.010, grain=.05, grain_mm=.04, rim=.07, rim_col=(.80, .74, .64)),
 'copper': dict(base=(.88, .30, .105), rough=.24, aniso=.0, pitch=.10, slope=.015, rim=.040, rim_col=(.16, .025, .010)),
 'brass': dict(base=(.88, .68, .30), rough=.24, aniso=.35, pitch=.12, slope=.020),
 'cage_brass': dict(base=(.88, .68, .30), rough=.24, aniso=.35, pitch=.12, slope=.020),
}


def cut_look(key, p):
    if key in ('grease', 'oil_film', 'glue', 'resin') or key.startswith('threadlock'): return p
    q = dict(p); q.update(bevel=.07, edge=0, dust=0, smudge=0, tarnish=None, varnish=None, var=.015, vary=.04, coat=0)
    if key == 'lamination_sheet': q.update(base=(.44, .44, .45), finish='plain', aniso=0, vary=.35, rough=.32); return q
    if key == 'lamination': q.update(finish='stack', pitch=.20, slope=.22, rough=.30); return q
    k = next((k for k in sorted(CUT, key=len, reverse=True) if key.startswith(k)), None)
    if k: q.update(metal=1.0, finish='cutmill', grain=0, wave=0); q.update(CUT[k])
    else: q.update(rough=min(.7, p['rough'] + .12), finish='cutmill', pitch=.30, slope=.02)
    return q


PRINT_AT = 239                                                              # the side of the wires in the middle on which the print lies: toward the lens of the cutaway


def make(nm, p):
    m = bpy.data.materials.new(nm); m.use_nodes = True; nt = m.node_tree; nt.nodes.clear(); q = G(nt)
    out = q.n('ShaderNodeOutputMaterial'); b = q.n('ShaderNodeBsdfPrincipled', subsurface_method='BURLEY'); nt.links.new(b.outputs[0], out.inputs[0])
    f = q.n('ShaderNodeGroup'); f.node_tree = frame_group(); F = f.outputs
    P = q.v('ADD', F['P'], q.v('SCALE', (37.0, 91.0, 53.0), scale=F['Seed']))
    geo = q.n('ShaderNodeNewGeometry')
    N = geo.outputs['Normal']; edge = None
    if p['bevel'] > 0 and BEVEL_SAMPLES > 0:
        bv = q.n('ShaderNodeBevel', samples=BEVEL_SAMPLES); bv.inputs['Radius'].default_value = p['bevel']; Nb = bv.outputs[0]
        if p['edge'] > 0: edge = q.mul(q.ramp(q.v('DOT_PRODUCT', Nb, N), .995, .88), q.ramp(q.noise(1.1, P, detail=3), .30, .62, .35, 1.0))
        N = Nb
    base = q.mix(1.0, p['base'], q.ramp(F['Seed'], 0, 1, 1 - p['vary'], 1 + p['vary'], smooth=False), blend='MULTIPLY')
    rough = p['rough']; dn = []     # dn: list of (direction world, slope)
    fin = p['finish']; tangent = None; aniso = None
    if fin in ('machined', 'ground', 'gear', 'cutmill'):
        sc = 1.0 / p['pitch']
        g1 = q.sub(q.noise(sc, w=q.add(F['S'], q.mul(F['Seed'], 71.0)), detail=2.5, rough=.65), .5)
        if fin in ('machined', 'cutmill'):          # turned where turned, end milled elsewhere
            fine = q.sub(q.noise(sc, w=F['MillU'], detail=1.5, rough=.6), .5)
            tn = F['Turned'] if fin == 'machined' else 0.0
            if fin == 'cutmill':
                fine = q.sub(q.noise(sc, w=F['MillU'], detail=2, rough=.6), .5)
                if p.get('lines'): base = q.mix(1.0, base, q.add(1.0, q.mul(fine, 2 * p['lines'])), blend='MULTIPLY')        # the tool leaves some lines brighter than others, from every side
            dn.append((F['Meridian'], q.mul(q.mul(g1, 4 * p['slope']), tn)))
            dn.append((F['MillDir'], q.mul(q.mul(fine, 4 * p['slope']), q.sub(1.0, tn))))
            if p.get('path'): dn.append((F['MillDir'], q.mul(q.mul(q.sub(q.noise(.9, w=F['MillU'], detail=1), .5), 4 * p['path']), q.sub(1.0, tn))))      # the steps of the cutter's path, a millimetre apart
            tangent = q.mix(tn, F['MillTan'], F['Et'], 'VECTOR')
        elif fin == 'ground':                        # fine even lay, turned bodies round, others straight
            fine = q.sub(q.noise(sc, w=F['MillU'], detail=2, rough=.7), .5)
            dn.append((F['Meridian'], q.mul(q.mul(g1, 4 * p['slope']), F['Turned'])))
            dn.append((F['MillDir'], q.mul(q.mul(fine, 4 * p['slope']), q.sub(1.0, F['Turned']))))
            tangent = q.mix(F['Turned'], F['MillTan'], F['Et'], 'VECTOR')
        else:                                        # gear: flanks ground along the tooth, end faces turned
            fine = q.sub(q.noise(sc, w=F['MillU'], detail=2, rough=.7), .5)
            dn.append((F['Meridian'], q.mul(q.mul(g1, 5 * p['slope']), F['Turned'])))
            dn.append((F['MillDir'], q.mul(q.mul(fine, 4 * p['slope']), q.sub(1.0, F['Turned']))))
            tangent = q.mix(F['Turned'], F['MillTan'], F['Et'], 'VECTOR')
        aniso = p['aniso']
    if fin == 'stack':                               # stacked sheet: a dark line at each joint, each sheet a shade of its own
        z = q.div(q.sep(F['P'])[2], p['pitch']); ph = q.m('FRACT', z); idx = q.m('FLOOR', z)
        wn = q.n('ShaderNodeTexWhiteNoise', noise_dimensions='1D'); q.put(wn.inputs['W'], q.add(idx, q.mul(F['Seed'], 0)))
        side = q.sub(1.0, F['Flat'])
        line = q.mul(q.ramp(q.m('ABSOLUTE', q.sub(ph, .5)), .36, .5), side)
        base = q.mix(q.mul(line, .75), base, (.03, .028, .027)); base = q.mix(q.mul(side, .5), base, q.mix(wn.outputs['Value'], (.24, .24, .25), (.52, .52, .53)))
        up = q.world((0, 0, 1.0)); dn.append((up, q.mul(q.mul(q.sub(wn.outputs['Value'], .5), p['slope']), side)))
        tangent = F['Et']; aniso = .35
    if fin == 'weave':                               # glass cloth just showing through
        x, y, z_ = q.sep(F['P']); k = 2 * math.pi / p['pitch'] / 2
        wx = q.m('SINE', q.mul(x, k)); wy = q.m('SINE', q.mul(y, k))
        dn.append((q.world((1, 0, 0)), q.mul(q.mul(wx, wy), p['slope']))); dn.append((q.world((0, 1, 0)), q.mul(q.m('COSINE', q.mul(q.add(x, y), k)), p['slope'])))
    if fin == 'twill':                               # carbon cloth: bundles that turn the light by 90 degrees
        x, y, z_ = q.sep(F['P']); u = q.div(q.mix(F['Flat'], q.mul(q.m('ARCTAN2', y, x), F['R']), x, 'FLOAT'), p['pitch']); v = q.div(q.mix(F['Flat'], z_, y, 'FLOAT'), p['pitch'])
        ck = q.m('GREATER_THAN', q.m('FRACT', q.mul(q.add(q.m('FLOOR', u), q.m('FLOOR', v)), .25)), .4); base = q.mix(ck, base, (.030, .030, .032)); aniso = .7
        tangent = q.mix(ck, q.world((1, 0, 0)), q.world((0, 1, 0)), 'VECTOR')
    if fin == 'braid':
        vo = q.n('ShaderNodeTexVoronoi', feature='F1'); q.put(vo.inputs['Vector'], P); vo.inputs['Scale'].default_value = 1 / p['pitch']
        bm = q.n('ShaderNodeBump'); bm.inputs['Distance'].default_value = .15; q.put(bm.inputs['Height'], q.sub(1.0, vo.outputs['Distance'])); q.put(bm.inputs['Normal'], N); N = bm.outputs[0]
    if p['grain'] > 0:                               # blasted, moulded, etched skin
        c = q.v('SUBTRACT', q.noise(1 / p['grain_mm'], P, detail=1.5, color=True), (.5, .5, .5)); dn.append((c, 2.5 * p['grain']))
    if p['wave'] > 0:                                # slow swell: enamel, solder, wire skin
        c = q.v('SUBTRACT', q.noise(1 / p['wave_mm'], P, detail=1.0, color=True), (.5, .5, .5)); dn.append((c, 2.2 * p['wave']))
    if dn:
        acc = N
        for d, s in dn: acc = q.v('ADD', acc, q.v('SCALE', d, scale=s))
        N = q.v('NORMALIZE', acc)
    # roughness never flat: patches, wiped smears, finger marks
    patch = q.noise(.35, P, detail=4, rough=.6); R = q.add(rough, q.mul(q.sub(patch, .5), 2 * p['var']))
    if p['smudge'] > 0:
        sm = q.ramp(q.noise(.10, q.v('MULTIPLY', P, (1.0, .55, 1.0)), detail=5, rough=.65), .55, .72); R = q.add(R, q.mul(sm, p['smudge']))
    if edge is not None: base = q.mix(q.mul(edge, p['edge']), base, p.get('edge_col', (.8, .8, .8)))
    if p.get('tarnish'): base = q.mix(q.ramp(q.noise(.30, P, detail=5, rough=.6), .45, .80, 0, .6), base, p['tarnish'])
    if p.get('print') and 'wire_print' in IMAGES:                                # the maker's print, on the wires that run up the middle: it creeps round the wire as the wire turns
        x, y, z = q.sep(geo.outputs['Position']); nx, ny, nz = q.sep(geo.outputs['Normal']); r = q.m('SQRT', q.add(q.mul(x, x), q.mul(y, y))); th = q.sub(q.m('FLOORED_MODULO', q.add(q.sub(q.m('ARCTAN2', ny, nx), math.radians(PRINT_AT)), q.add(math.pi, q.mul(z, -.035))), 2 * math.pi), math.pi)
        d = IMAGES['wire_print']; t = q.n('ShaderNodeTexImage', extension='REPEAT', interpolation='Cubic'); t.image = bpy.data.images.load(d['file'], check_existing=True); L = d['w']; q.put(t.inputs['Vector'], q.xyz(q.div(q.add(z, q.mul(F['Seed'], 9.0)), L), q.add(.5, q.div(q.mul(th, .95), 1.15))))
        on = q.mul(q.mul(q.sep(t.outputs['Color'])[0], q.ramp(q.m('ABSOLUTE', q.mul(th, .95)), .60, .56)), q.mul(q.ramp(r, 3.2, 3.0), q.ramp(q.noise(1.4, P, detail=4, rough=.7), .30, .52, .35, .85))); base = q.mix(on, base, (.60, .57, .52))
    met = p['metal']
    if p.get('varnish'):                             # impregnating varnish lies on the wires in patches: red brown, less metallic, wet looking
        va = q.ramp(q.noise(.55, P, detail=4, rough=.6), .46, .66); base = q.mix(va, base, p['varnish']); met = q.sub(met, q.mul(va, .55)); R = q.sub(R, q.mul(va, .05))
    if p.get('fibre'):                               # paper of aramid fibre: pale flecks
        fl = q.ramp(q.noise(2.2, q.v('MULTIPLY', P, (1, 1, 6.0)), detail=3), .55, .7); base = q.mix(q.mul(fl, .25), base, (.90, .84, .68))
    if p.get('rim'):
        ri = q.n('ShaderNodeAmbientOcclusion', samples=4, inside=True, only_local=True); ri.inputs['Distance'].default_value = p['rim'] * 1.6; q.put(ri.inputs['Normal'], geo.outputs['True Normal'])
        base = q.mix(q.ramp(ri.outputs['AO'], .97, .72), base, p['rim_col'])
    if AO and p['dust'] > 0:
        ao = q.n('ShaderNodeAmbientOcclusion', samples=2); ao.inputs['Distance'].default_value = 1.6
        du = q.mul(q.mul(q.ramp(ao.outputs['AO'], .75, .25), q.ramp(q.noise(2.0, P, detail=4), .35, .7)), p['dust']); base = q.mix(du, base, (.16, .145, .12)); R = q.add(R, q.mul(du, .5))
    I = b.inputs
    q.put(I['Base Color'], base); q.put(I['Metallic'], met); q.put(I['Roughness'], q.m('MINIMUM', q.m('MAXIMUM', R, .03), .95)); q.put(I['IOR'], p['ior']); q.put(I['Specular IOR Level'], p['spec'])
    q.put(I['Normal'], N)
    if aniso: q.put(I['Anisotropic'], aniso); q.put(I['Tangent'], tangent); q.put(I['Anisotropic Rotation'], .25)      # tangent runs along the marks, the highlight is drawn out across them: bow tie on a turned face, a crisp line on a barrel
    if p['coat'] > 0:
        q.put(I['Coat Weight'], p['coat']); q.put(I['Coat Roughness'], p['coat_rough']); q.put(I['Coat Tint'], p['coat_tint']); q.put(I['Coat IOR'], 1.55); q.put(I['Coat Normal'], N)
    if p['trans'] > 0:                               # wet and clear: what is thick is dark, and lamps shine through it instead of throwing a black shadow
        q.put(I['Transmission Weight'], p['trans']); va = q.n('ShaderNodeVolumeAbsorption'); va.inputs['Color'].default_value = (*p['thick'], 1); va.inputs['Density'].default_value = p['density']; nt.links.new(va.outputs[0], out.inputs['Volume'])
        tr = q.n('ShaderNodeBsdfTransparent'); tr.inputs[0].default_value = (*p['base'], 1); mx = q.n('ShaderNodeMixShader'); nt.links.new(q.n('ShaderNodeLightPath').outputs['Is Shadow Ray'], mx.inputs[0]); nt.links.new(b.outputs[0], mx.inputs[1]); nt.links.new(tr.outputs[0], mx.inputs[2]); nt.links.new(mx.outputs[0], out.inputs[0])
    if p['sheen'] > 0: q.put(I['Sheen Weight'], p['sheen'])
    if p['sub'] > 0:
        q.put(I['Subsurface Weight'], p['sub']); q.put(I['Subsurface Radius'], (1.0, .75, .5)); q.put(I['Subsurface Scale'], p.get('sub_mm', .5))
    if HEAT: glow(q, out, b, N, p)
    return m


def granite():
    """a measuring plate of black diabase: crystals of a third of a millimetre, lapped dull, darker where hands have rubbed it, a little lint; the ground sides are paler"""
    m = bpy.data.materials.new('granite'); m.use_nodes = True; q = G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']
    P = q.n('ShaderNodeTexCoord').outputs['Object']
    W = q.v('ADD', P, q.v('SCALE', q.v('SUBTRACT', q.noise(3.0, P, color=True), (.5, .5, .5)), scale=.45))
    def vor(sc, stretch=(1, 1, 1)):
        v = q.n('ShaderNodeTexVoronoi', feature='F1'); q.put(v.inputs['Vector'], q.v('MULTIPLY', W, stretch)); v.inputs['Scale'].default_value = sc; return q.sep(v.outputs['Color'])
    v1, v2, v3 = vor(3.1), vor(2.2, (1, 2.6, 1)), vor(7.0); a, c = v1[0], v2[1]
    col = q.mix(q.ramp(a, .1, 1.0), (.0085, .0088, .0098), (.0200, .0205, .0215))        # pyroxene and feldspar, both nearly black
    col = q.mix(q.mul(q.ramp(c, .80, 1.0), .55), col, (.046, .047, .047)); col = q.mix(q.mul(q.ramp(v3[2], .965, .975), .8), col, (.105, .105, .10))
    wipe = q.noise(.014, q.v('MULTIPLY', P, (1, .35, 1)), detail=6, rough=.62)
    R = q.add(q.ramp(wipe, .35, .70, .27, .44), q.mul(q.sub(a, .5), .12))
    lint = q.ramp(q.noise(1.3, P, detail=6, rough=.72), .72, .78); col = q.mix(q.mul(lint, .3), col, (.15, .145, .13)); R = q.add(R, q.mul(lint, .3))
    side = q.ramp(q.m('ABSOLUTE', q.sep(q.n('ShaderNodeNewGeometry').outputs['True Normal'])[2]), .9, .5); col = q.mix(q.mul(side, .5), col, (.060, .061, .062)); R = q.add(R, q.mul(side, .15))
    q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], R); q.put(b.inputs['IOR'], 1.54)
    c = q.v('SUBTRACT', q.noise(5.0, P, detail=2, color=True), (.5, .5, .5)); n = q.v('NORMALIZE', q.v('ADD', q.n('ShaderNodeNewGeometry').outputs['Normal'], q.v('SCALE', c, scale=.03)))
    q.put(b.inputs['Normal'], n)
    return m


def bench():
    """a steel bench top with years on it: dull olive grey paint, wiped oil, scratches that show pale metal, crumbs"""
    m = bpy.data.materials.new('bench'); m.use_nodes = True; q = G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']
    P = q.n('ShaderNodeTexCoord').outputs['Object']; W = q.v('ADD', P, q.v('SCALE', q.v('SUBTRACT', q.noise(.03, P, color=True, detail=1), (.5, .5, .5)), scale=9.0)); x, y, z = q.sep(W)
    cloud = q.noise(.013, P, detail=7, rough=.62); fine = q.noise(1.1, P, detail=4, rough=.7)
    col = q.mix(q.ramp(cloud, .30, .72), (.030, .029, .026), (.062, .059, .052)); col = q.mix(q.ramp(fine, .3, .75, 0, .5), col, (.044, .042, .038))
    R = q.add(q.ramp(cloud, .3, .7, .58, .38), q.mul(q.sub(fine, .5), .16))
    oil = q.ramp(q.noise(.022, q.v('ADD', P, (410., 77., 0)), detail=5, rough=.55), .60, .66); col = q.mix(q.mul(oil, .55), col, (.016, .015, .013)); R = q.sub(R, q.mul(oil, .16))
    def rnd(a, c=0.0):
        w = q.n('ShaderNodeTexWhiteNoise', noise_dimensions='2D'); q.put(w.inputs['Vector'], q.xyz(a, c)); return q.sep(w.outputs['Color'])
    tot = None
    for k, (ang, sp, ln, wd, keep) in enumerate(((.35, 7.0, 60., .05, .45), (1.25, 9.0, 45., .06, .5), (2.1, 11.0, 90., .05, .5), (2.75, 23.0, 130., .11, .5), (.8, 31.0, 160., .13, .5), (1.75, 5.0, 25., .035, .5))):
        u = q.add(q.mul(x, math.cos(ang)), q.mul(y, math.sin(ang))); v = q.add(q.mul(y, math.cos(ang)), q.mul(x, -math.sin(ang)))
        i = q.m('FLOOR', q.div(v, sp)); r1 = rnd(i, k * 7.3); uu = q.add(q.div(u, ln), q.mul(r1[0], 9.0)); j = q.m('FLOOR', uu); r2 = rnd(q.add(i, q.mul(j, 37.0)), k * 3.1 + .5)
        t = q.m('FRACT', uu); d = q.m('ABSOLUTE', q.mul(q.sub(q.m('FRACT', q.div(v, sp)), q.add(.15, q.mul(r2[0], .7))), sp))
        line = q.mul(q.ramp(d, wd, wd * .3), q.mul(q.m('GREATER_THAN', r2[1], keep), q.mul(q.ramp(t, 0, .25), q.ramp(t, q.add(.4, q.mul(r2[2], .55)), .3))))
        line = q.mul(line, q.ramp(q.noise(.6, P, detail=2), .35, .6, .2, 1.0)); tot = line if tot is None else q.m('MAXIMUM', tot, line)
    col = q.mix(q.mul(tot, .55), col, (.23, .22, .20)); R = q.sub(R, q.mul(tot, .10))
    crumb = q.ramp(q.noise(.75, P, detail=6, rough=.75), .735, .77); col = q.mix(q.mul(crumb, .5), col, (.20, .185, .16))
    n = q.v('SUBTRACT', q.noise(2.2, P, detail=3, color=True), (.5, .5, .5)); n = q.v('NORMALIZE', q.v('ADD', q.n('ShaderNodeNewGeometry').outputs['Normal'], q.v('SCALE', n, scale=.05)))
    q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], R); q.put(b.inputs['Normal'], n); q.put(b.inputs['IOR'], 1.5)
    return m


def paper():
    """charcoal photographer's paper: matt, a felt of fibres, a few specks, the light on it decides the tone"""
    m = bpy.data.materials.new('paper'); m.use_nodes = True; q = G(m.node_tree); b = m.node_tree.nodes['Principled BSDF']
    P = q.n('ShaderNodeTexCoord').outputs['Object']
    f1 = q.noise(3.2, q.v('MULTIPLY', P, (1, .22, 1)), detail=3, rough=.6); f2 = q.noise(3.2, q.v('MULTIPLY', P, (.25, 1, 1)), detail=3, rough=.6); fib = q.mul(q.add(f1, f2), .5)
    col = q.mix(q.ramp(fib, .35, .65), (.021, .021, .0225), (.032, .032, .034)); col = q.mix(q.mul(q.ramp(q.noise(.012, P, detail=4), .35, .7), .3), col, (.040, .040, .041))
    sp = q.ramp(q.noise(.8, P, detail=5, rough=.75), .745, .775); col = q.mix(q.mul(sp, .35), col, (.16, .155, .145))
    c = q.v('SUBTRACT', q.noise(4.0, P, detail=3, color=True), (.5, .5, .5)); n = q.v('NORMALIZE', q.v('ADD', q.n('ShaderNodeNewGeometry').outputs['Normal'], q.v('SCALE', c, scale=.35)))
    q.put(b.inputs['Base Color'], col); q.put(b.inputs['Roughness'], .72); q.put(b.inputs['IOR'], 1.45); q.put(b.inputs['Normal'], n); return m


def plain(name, col, rough=.5, metal=0.0):
    m = bpy.data.materials.get(name)
    if m: return m
    m = bpy.data.materials.new(name); m.use_nodes = True; b = m.node_tree.nodes['Principled BSDF']; b.inputs['Base Color'].default_value = (*col, 1); b.inputs['Roughness'].default_value = rough; b.inputs['Metallic'].default_value = metal
    return m
