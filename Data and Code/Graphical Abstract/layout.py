"""Align data charts, annotations and physical interpretation on one slide."""
from drawing import Artwork, rgb, rotor, cable_paths, INK, ORANGE, GREEN, BLUE, GREY, PALE, WHITE, RULE


def draw_scene(slide, inputs):
    draw = Artwork(slide)
    pp = draw.shapes
    trace = pp.Item('Deflection along the blade')
    bars = pp.Item('Tuning loss by reference')
    eq = pp.Item('Inertial cross moment')
    trace.Chart.SeriesCollection(1).Format.Line.Weight = 3.25
    trace.Chart.SeriesCollection(1).Format.Line.ForeColor.RGB = rgb(INK)
    trace.AlternativeText = ('Stationary deflection per unit tension on P minus Q in nm/N. '
                             'The plotted difference vanishes at the root and tip and reaches 26.9724 nm/N in the interior.')
    bars.Chart.ChartGroups(1).GapWidth = 119
    comparison = inputs['comparison']
    for j, col in enumerate((GREEN, ORANGE), 1):
        b = bars.Chart.SeriesCollection(1).Points(j)
        b.Format.Fill.ForeColor.RGB = rgb(col)
    bars.AlternativeText = ('Minimum worst peak excess by reference at exact settings. '
        'Bars show numerical interval midpoints. Both bounds round to the value shown. '
        'Individual optima give '
        + comparison[0]['text'] + ' and the larger optimum gives ' + comparison[1]['text'] + '.')
    eq.AlternativeText = 'The mass-weighted integral of the unit tip-load field times the unit cable-load field is larger on P than on Q.'
    eq.TextFrame2.TextRange.Font.Size = 22
    eq.Left, eq.Top = 395, 304
    trace.Left, trace.Top, trace.Width, trace.Height = 155, 222, 313, 74
    bars.Left, bars.Top, bars.Width, bars.Height = 501, 83, 500, 166
    rotor(draw, inputs['chord'])
    cable_paths(draw, inputs['paths'])
    draw.text('Stationary readings', 'Two cable paths at rest', 244, 21, 29.5, INK, True, 470)
    draw.text('Observables', 'First-mode coupling and two compliances match', 244, 51, 21.4, GREY, False, 480)
    draw.text('Target', 'Shared inerter tuning in rotation', 751, 21, 29.5, INK, True, 500)
    draw.text('Objective', 'Minimax excess in peak edgewise tip gain', 751, 51, 22, GREY, False, 485)
    draw.line('Analysis sequence', 454, 23, 521, 23, BLUE, 2.6, 0, True)
    draw.line('Comparison', 491, 66, 491, 334, PALE, 1.5)
    draw.group('Stationary and rotating models', 'Three matching readings lead to a test of one shared setting.')
    draw.text('Deflection label', 'Deflection per unit tension', 310, 205, 22.5, INK, True, 340)
    y = trace.Top + trace.Height/2
    draw.line('Zero difference', trace.Left, y, trace.Left+trace.Width, y, RULE, 1.15, 4)
    draw.text('Deflection units', 'P minus Q (nm/N)', 233, 236, 20, GREY, False, 192)
    for role, sign in [('Peak', 1), ('Trough', -1)]:
        station, gap = max(inputs['curve'], key=lambda value: sign*value[1])
        dx = trace.Left + trace.Width*station/61.5
        dy = y - gap*trace.Height/60
        draw.dot(role+' point', dx, dy, 4.2, INK)
    draw.text('Positive extremum', format(max(y for x, y in inputs['curve']), '+.1f'),
              347, 227, 19.5, INK, True, 58)
    draw.text('Negative extremum', format(min(y for x, y in inputs['curve']), '.1f').replace('-', '−'),
              360, 286, 19.5, INK, True, 58)
    draw.text('Root', 'Root', 163, 278, 20, GREY, False, 55)
    draw.text('Tip', 'Tip', 457, 278, 20, GREY, False, 40)
    draw.text('Field overlap', 'Mass-weighted overlap differs', 246, 317, 21, INK, True, 284)
    draw.group('Different static fields', 'Interior differences in static deflection change the inertial cross moment.')
    eq.ZOrder(0)
    trace.ZOrder(0)
    x0, y0, w, h = bars.Left, bars.Top, bars.Width, bars.Height
    y1 = y0+h
    threshold = y1-h*comparison[0]['target']/.19
    middle = x0+w/2
    draw.line('Zero excess', x0+14, y1, x0+w-14, y1, GREY, 1.45)
    bar_width = (w/2) / (1 + bars.Chart.ChartGroups(1).GapWidth/100)
    edge1 = x0+w/4 - bar_width/2
    edge2 = edge1 + bar_width
    draw.line('Threshold start', x0+14, threshold, edge1, threshold, INK, 2.2, 4)
    draw.line('Threshold across the first bar', edge1+1, threshold, edge2-1, threshold, WHITE, 2.2, 4)
    draw.line('Threshold left of label', edge2, threshold, middle-60, threshold, INK, 2.2, 4)
    draw.line('Threshold across common loss', middle+60, threshold, x0+w-14, threshold, INK, 2.2, 4)
    draw.text('Relative allowance', '0.1% limit', middle, threshold, 23, INK, True, 116)
    draw.group('Sharing threshold', 'The allowed excess is 0.1 percent under either reference.')
    captions = [('Individual optima', 'Two settings required', GREEN), ('Larger optimum', 'One setting suffices', ORANGE)]
    for j, (name, result, color) in enumerate(captions):
        mid = x0+(j+.5)*w/2
        top = y1-comparison[j]['value']*h/.19
        draw.text(name+' excess', comparison[j]['text'], mid, top-20, 30, color, True, 172)
        draw.text(name+' reference', name, mid, y1+21, 23, GREY, False, 240)
        draw.text(name+' decision', result, mid, 315, 24.5, INK, True, 249)
        draw.group(name, name + '. ' + result + '.')
    draw.box('Operating range', 0, 340, 1005, 62, INK)
    draw.text('Path and settings', '5 MW rotor model    ·    1.20 m reflection amplitude    ·    Zero pretension    ·    Exact settings',
              502.5, 356, 22, WHITE, True, 980)
    draw.text('Rotor and carrier', 'Rotor speeds 0.75, 1.00 and 1.27 rad/s     ·     Carrier frequencies 5 to 9 rad/s',
              502.5, 384, 21, WHITE, False, 987)
    draw.group('Model conditions', 'Three rotor speeds and a continuous carrier band for the 5 MW model.')
    return draw

