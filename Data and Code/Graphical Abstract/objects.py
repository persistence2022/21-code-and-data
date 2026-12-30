"""Editable PowerPoint charts and a native Office equation."""
from lxml import etree as ET
from pptx import Presentation
from pptx.chart.data import CategoryChartData, XyChartData
from pptx.enum.chart import XL_CHART_TYPE
from pptx.util import Pt
from pptx.dml.color import RGBColor

INK = '163247'
BLUE = '006BA6'
VIOLET = '7D509B'
ORANGE = 'C3520E'
GREEN = '007D70'
FONT = 'Times New Roman'
NS = {'a': 'http://schemas.openxmlformats.org/drawingml/2006/main',
      'a14': 'http://schemas.microsoft.com/office/drawing/2010/main',
      'm': 'http://schemas.openxmlformats.org/officeDocument/2006/math',
      'c': 'http://schemas.openxmlformats.org/drawingml/2006/chart'}


def xml_tag(key):
    prefix, name = key.split(':')
    return '{' + NS[prefix] + '}' + name


def elem(key, parent=None, **attrs):
    return (ET.SubElement(parent, xml_tag(key), **attrs) if parent is not None
            else ET.Element(xml_tag(key), nsmap=NS, **attrs))


def chart(slide, kind, data, name, rect, bounds):
    obj = slide.shapes.add_chart(kind, *(Pt(v) for v in rect), data)
    obj.name = name
    model = obj.chart
    model.has_legend = False
    model.has_title = False
    model.font.name = FONT
    model.font.size = Pt(21)
    model.font.color.rgb = RGBColor.from_string(INK)
    axis = model.value_axis
    axis.has_major_gridlines = False
    axis.has_minor_gridlines = False
    axis.minimum_scale, axis.maximum_scale = bounds
    axis.visible = False
    ex = model.category_axis
    ex.visible = False
    root = model._chartSpace
    item = root.find('c:externalData/c:autoUpdate', NS)
    if item is not None:
        item.set('val', '0')
    area = root.find('.//c:plotArea', NS)
    for item in area.findall('c:layout', NS):
        area.remove(item)
    frame = elem('c:layout')
    area.insert(0, frame)
    layout = elem('c:manualLayout', frame)
    for child, value in [('layoutTarget', 'inner'), ('xMode', 'edge'), ('yMode', 'edge'),
                         ('wMode', 'factor'), ('hMode', 'factor'),
                         ('x', '0'), ('y', '0'), ('w', '1'), ('h', '1')]:
        elem('c:' + child, layout, val=value)
    for parent in (area, root):
        prop = parent.find('c:spPr', NS)
        if prop is None:
            prop = elem('c:spPr')
            if parent is root:
                root.insert(root.index(root.find('c:chart', NS)) + 1, prop)
            else:
                parent.append(prop)
        prop.clear()
        elem('a:noFill', prop)
        elem('a:noFill', elem('a:ln', prop))
    return model


def equation(slide):
    shape = slide.shapes.add_textbox(Pt(345), Pt(310), Pt(123), Pt(40))
    shape.name = 'Inertial cross moment'
    frame = shape.text_frame
    frame.word_wrap = False
    frame.margin_left = frame.margin_right = frame.margin_bottom = frame.margin_top = Pt(0)
    para = frame.paragraphs[0]._p
    para.clear()
    elem('a:pPr', para, algn='ctr')
    formula = elem('a14:m')
    para.append(formula)
    math = elem('m:oMath', formula)

    def run(parent, text, style='p'):
        token = elem('m:r', parent)
        elem('m:sty', elem('m:rPr', token), **{xml_tag('m:val'): style})
        form = elem('a:rPr', token, sz='2420', lang='en-US')
        elem('a:srgbClr', elem('a:solidFill', form), val=INK)
        elem('a:latin', form, typeface='Cambria Math')
        elem('m:t', token).text = text

    run(math, 'Δ')
    sub = elem('m:sSub', math)
    run(elem('m:e', sub), 'M', 'i')
    run(elem('m:sub', sub), '1')
    run(math, '>0')
    elem('a:endParaRPr', para, sz='2420', lang='en-US')


def build_objects(inputs, source):
    pres = Presentation()
    pres.slide_width, pres.slide_height = Pt(1005), Pt(402)
    slide = pres.slides.add_slide(pres.slide_layouts[6])
    xy = XyChartData()
    line = xy.add_series('Deflection difference per unit cable tension in nm/N')
    for x, diff in inputs['curve']:
        line.add_data_point(x, diff)
    curve = chart(slide, XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS, xy,
                  'Deflection along the blade', (160, 214, 285, 76), (-30, 30))
    curve.category_axis.minimum_scale = 0
    curve.category_axis.maximum_scale = 61.5
    series = curve.series[0]
    series.format.line.width = Pt(2)
    series.format.line.color.rgb = RGBColor.from_string(INK)
    by_target = CategoryChartData()
    by_target.categories = ['Individual optima', 'Larger optimum']
    by_target.add_series('Minimum worst peak excess (%)',
                         [b['value'] for b in inputs['comparison']], number_format='0.000')
    bars = chart(slide, XL_CHART_TYPE.COLUMN_CLUSTERED, by_target,
                 'Tuning loss by reference', (511, 80, 469, 171), (0, .19))
    bars.plots[0].gap_width = 115
    bars.plots[0].vary_by_categories = False
    for point, color in zip(bars.series[0].points, [ORANGE, GREEN]):
        point.format.fill.solid()
        point.format.fill.fore_color.rgb = RGBColor.from_string(color)
        point.format.line.fill.background()
    equation(slide)
    pres.core_properties.author = ''
    pres.core_properties.comments = ''
    pres.core_properties.title = ('Cable path identifiability and the transfer of inerter tuning '
                                  'in rotating wind turbine blades')
    pres.core_properties.subject = 'Graphical Abstract'
    pres.save(str(source))

