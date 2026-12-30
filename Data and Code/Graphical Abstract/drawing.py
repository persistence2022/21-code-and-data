"""Draw the complete illustration through the Microsoft PowerPoint object model."""
import math
from objects import BLUE, VIOLET, ORANGE, GREEN, INK, FONT

WHITE = 'FFFFFF'
GREY = '526B7A'
PALE = 'D5E3EA'
RULE = '89A5B5'


def rgb(color):
    return int.from_bytes(bytes.fromhex(color), 'little')


class Artwork:
    def __init__(self, slide):
        self.shapes = slide.Shapes
        self.names = []
        self.boxes = []
        self.groups = []

    def add(self, sh, name, fill=None, stroke=None, weight=1):
        sh.Name = name
        sh.Shadow.Visible = 0
        sh.Fill.Visible = -1 if fill else 0
        if fill:
            sh.Fill.Solid()
            sh.Fill.ForeColor.RGB = rgb(fill)
        sh.Line.Visible = -1 if stroke else 0
        if stroke:
            sh.Line.ForeColor.RGB = rgb(stroke)
            sh.Line.Weight = weight
        self.names.append(name)
        return sh

    def box(self, name, l, t, w, h, fill, stroke=None, width=1, kind=1):
        return self.add(self.shapes.AddShape(kind, l, t, w, h), name, fill, stroke, width)

    def dot(self, name, cx, cy, r, fill=INK, stroke=None, width=1, kind=9):
        return self.box(name, cx-r, cy-r, 2*r, 2*r, fill, stroke, width, kind)

    def line(self, name, x1, y1, x2, y2, color=INK, width=1, dash=0, arrow=False):
        obj = self.shapes.AddConnector(1, x1, y1, x2, y2)
        self.add(obj, name, None, color, width)
        if dash:
            obj.Line.DashStyle = dash
        if arrow:
            obj.Line.EndArrowheadStyle = 2
            obj.Line.EndArrowheadLength = 2
            obj.Line.EndArrowheadWidth = 2
        return obj

    def polygon(self, name, xy, fill, stroke=None, width=1):
        tool = self.shapes.BuildFreeform(1, *xy[0])
        for x, y in xy[1:] + [xy[0]]:
            tool.AddNodes(0, 1, x, y)
        return self.add(tool.ConvertToShape(), name, fill, stroke, width)

    def text(self, name, value, cx, cy, size, color=INK, bold=False, width=120):
        h = 1.36 * size
        txt = self.add(self.shapes.AddTextbox(1, cx-width/2, cy-h/2, width, h), name)
        tf = txt.TextFrame
        tf.AutoSize = 0
        tf.WordWrap = 0
        tf.MarginTop = tf.MarginBottom = tf.MarginLeft = tf.MarginRight = 0
        tf.VerticalAnchor = 3
        run = tf.TextRange
        run.Text = value
        run.Font.Name = FONT
        run.Font.Size = size
        run.Font.Bold = -1 if bold else 0
        run.Font.Italic = 0
        run.Font.Color.RGB = rgb(color)
        para = run.ParagraphFormat
        para.Alignment = 2
        para.SpaceBefore = para.SpaceAfter = 0
        para.LineRuleWithin = -1
        para.SpaceWithin = 1
        self.boxes.append([name, value, run.BoundLeft, run.BoundTop, run.BoundWidth, run.BoundHeight,
                           txt.Left, txt.Top, txt.Width, txt.Height, size])
        return txt

    def group(self, name, alt, behind=False):
        members = list(self.names)
        self.names.clear()
        import pythoncom
        from win32com.client import VARIANT
        batch = VARIANT(pythoncom.VT_ARRAY | pythoncom.VT_VARIANT, members)
        g = self.shapes.Range(batch).Group()
        g.Name = name
        g.AlternativeText = alt
        if behind:
            g.ZOrder(1)
        self.groups.append([name, g.GroupItems.Count])
        return g


def rotor(draw, pairs):
    """Clockwise rotor viewed in its vertical plane. The radial stations control the taper."""
    cx, cy, scale = 78., 169., 1.75
    bottom = cy + 87.6 * scale
    draw.polygon('Tower shell', [(cx-4, cy), (cx-8, bottom), (cx+8, bottom), (cx+4, cy)],
                 'E0ECF2', INK, 1.5)
    draw.polygon('Tower shade', [(cx+1, cy+8), (cx+1.5, bottom-1), (cx+7, bottom-1), (cx+3, cy+8)],
                 '9BB7C7')
    draw.line('Base', cx-24, bottom, cx+24, bottom, INK, 2.3)
    for i in range(7):
        x = cx - 18 + 6*i
        draw.line('Support ' + str(i+1), x, bottom+1, x-4, bottom+6, GREY, 1.1)
    blade = [(1.5, pairs[0][1])] + pairs + [(63, .35)]
    for i, angle in enumerate((0, 120, 240)):
        rad = math.radians(angle)
        s, c = math.sin(rad), math.cos(rad)

        def rotate(r, y):
            return (cx + scale*(c*r - s*y), cy + scale*(s*r + c*y))

        prefix = 'Blade ' + str(i+1)
        back = [rotate(d, -w*.73) for d, w in blade]
        front = [rotate(d, w*.73) for d, w in blade]
        seam = [rotate(d, -.115*w) for d, w in blade]
        draw.polygon(prefix + ' surface', back + front[::-1], 'A7D8EA' if i==0 else 'C2D8E2')
        draw.polygon(prefix + ' face', seam + front[::-1], BLUE if i==0 else '487792')
        draw.polygon(prefix + ' edge', back + front[::-1], None, INK, 1.35)
        a, b = rotate(7, -2.6), rotate(7, 2.6)
        draw.line(prefix + ' root', *a, *b, INK, 1.35)
    draw.dot('Hub ring', cx, cy, 10, WHITE, INK, 2.1)
    draw.dot('Hub', cx, cy, 5.4, INK)
    draw.dot('Shaft', cx, cy, 2.1, WHITE)
    draw.group('Wind turbine', 'Three blades separated by 120 degrees on the 5 MW reference rotor. '
               'Blade widths are exaggerated to show the taper.')


def cable_paths(draw, routes):
    x0, x1, base = 159., 468., 149.
    draw.polygon('Expanded blade', [(cx, cy) for cx, cy in [(94, 164), (x0, base+2),
                 (x1, base+2), (187, 167)]], 'E6F2F8')
    draw.line('View from root', 94, 164, x0, base+2, RULE, 1)
    draw.line('View from tip', 187, 167, x1, base+2, RULE, 1)
    draw.line('Blade axis', x0, base+1, x1, base+1, GREY, 1.3)
    draw.line('Blade section', x0, base-5, x0, base+5, INK, 2)
    pts = [[(x0+x*(x1-x0)/61.5, base-e*50) for x, e in q] for q in routes]
    for i, (l, r) in enumerate(zip(*pts)):
        xx = l[0]
        draw.line('Offset ' + str(i), xx, base, xx, min(l[1], r[1]), RULE, 1.05, 3)
    draw.group('Blade enlargement', 'Root at the left. Guide offsets enlarged across the span.', True)
    for branch, color, label in [(1, VIOLET, 'Q'), (0, BLUE, 'P')]:
        q = pts[branch]
        for i in range(1, 6):
            draw.line(label+' segment '+str(i+1), *q[i], *q[i+1], color, 3.1, 4 if branch else 0)
        for i in range(2, 6):
            draw.dot(label+' guide '+str(i), *q[i], 6 if branch else 4.65,
                     color if branch else WHITE, color, 1.05 if branch else 2.55, 4 if branch else 9)
        draw.group('Cable path '+label, 'Internal offsets of path '+label+' at four reflected guides.')
    for i in (0, 6):
        draw.line('Matched segment '+str(i+1), *pts[0][i], *pts[0][i+1], INK, 2.9)
    for i in (0, 1, 6, 7):
        draw.dot('Common station '+str(i), *pts[0][i], 2.75 if i < 2 else 3.2, INK)
    draw.group('Matched end geometry', 'Both cables have the same root and tip segments.')
    for name, x, col in (('P', 230, BLUE), ('Q', 362, VIOLET)):
        draw.line('Key '+name, x-13, 177, x+21, 177, col, 3, 4 if name=='Q' else 0)
        draw.dot('Symbol '+name, x+4, 177, 5.9 if name=='Q' else 4.3,
                 col if name=='Q' else WHITE, col, 1 if name=='Q' else 2.4, 4 if name=='Q' else 9)
        draw.text('Path '+name, 'Path '+name, x+65, 177, 22, col, True, 78)
    draw.group('Cable key', 'Solid blue with circles for P. Dashed purple with diamonds for Q.')

