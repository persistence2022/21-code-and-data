from pathlib import Path
import csv
import json
import math
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PPT = HERE.parents[1] / 'Figures' / 'Figure_1' / 'Figure_1.pptx'
UNIT = 25400.0
TOL = 0.001
EPS = 1e-12

def require(condition, message):
    if not condition:
        raise ValueError(message)

def rows(file):
    with (HERE/file).open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))

def shapes():
    with ZipFile(PPT) as z:
        slide = ET.fromstring(z.read('ppt/slides/slide1.xml'))
    data = {}
    for g in slide.find('.//{*}spTree').findall('{*}grpSp'):
        if g[0][0].get('name') not in ('Rotor method', 'Route input', 'Device method'):
            continue
        transform = g.find('./{*}grpSpPr/{*}xfrm')
        require(not transform.attrib and transform[0].attrib == transform[2].attrib
                and transform[1].attrib == transform[3].attrib, 'Group transform changed')
        for shape in list(g)[2:]:
            name = shape[0][0].get('name')
            tr = shape.find('./{*}spPr/{*}xfrm')
            require(name not in data and not tr.attrib, 'Check shape transform ' + name)
            x, y, w, h = [int(tr[i//2].get(c))/UNIT for i, c in
                          enumerate(('x', 'y', 'cx', 'cy'))]
            pts = []
            path = shape.find('.//{*}pathLst/{*}path')
            if path is not None:
                for p in path.iterfind('.//{*}pt'):
                    pts.append((x + int(p.get('x'))*w/int(path.get('w')),
                                y + int(p.get('y'))*h/int(path.get('h'))))
            tail = shape.find('.//{*}ln/{*}tailEnd')
            data[name] = ((x + w/2, y + h/2), pts,
                          tail.get('type') if tail is not None else None)
    return data

def check():
    geo = rows('geometry.csv')
    opt = rows('optimum.csv')
    require(len(geo) == 16 and len(opt) == 3, 'Data size changed')
    geo = {(int(r['profile']), int(r['node'])): r for r in geo}
    opt = {int(r['owner']): r for r in opt}
    art = shapes()
    errors = []
    def compare(actual, expected, name):
        error = math.dist(actual, expected)
        require(error <= TOL, f'{name} differs by {error} figure units')
        errors.append(error)


    for row, phase in enumerate((0, 120, -120)):
        for col, phi in enumerate((0, phase, -phase)):
            n = 29 + row*10 + col*3
            key = f'line_{n}'
            start, end = art[key][1]
            require(art[key][2] == 'triangle', 'Missing arrowhead on ' + key)
            base = (121 + 25.48*(col-1), 149 + 23*row)
            compare(start, base, key)
            compare(start, art[f'dot_{n-1}'][0], key)
            angle = math.radians(phi)
            compare(end, (base[0] + 7.826*math.cos(angle),
                          base[1] - 7.826*math.sin(angle)), key)

    length = []
    paths = []
    force_error = []
    arm_error = []
    for route in (0, 1):
        pts = [(float(geo[route,i]['x_m']), float(geo[route,i]['e_m'])) for i in range(8)]
        paths.append(pts)
        draw = [(197 + 147*x/61.5, 74 - 30.5*y) for x, y in pts]
        lengths = [math.dist(a,b) for a,b in zip(pts,pts[1:])]
        length.append(lengths)
        unit = [((b[0]-a[0])/s, (b[1]-a[1])/s) for a,b,s in zip(pts,pts[1:],lengths)]
        unit = [(0,0)] + unit + [(0,0)]
        for i, xy in enumerate(draw):
            force = [unit[i+1][j]-unit[i][j] for j in (0,1)]
            expected = (force[0], force[1], -pts[i][1]*force[0])
            supplied = tuple(float(geo[route,i][key]) for key in ('fx','fy','M_m'))
            force_error.append(math.dist(expected[:2], supplied[:2]))
            arm_error.append(abs(expected[2] - supplied[2]))
            if i in (0,1,6,7):
                name = f'dot_{92 + (0,1,6,7).index(i)}'
            else:
                name = f'dot_{82+i}' if route == 0 else f'poly_{86+i}'
            compare(art[name][0], xy, name)
        if route == 0:
            require(len(art['poly_78'][1]) == 8, 'Solid path changed')
            for actual, expected in zip(art['poly_78'][1], draw):
                compare(actual, expected, 'solid path')
        else:
            for i in range(1,6):
                name = f'line_{78+i}'
                a,b = art[name][1]
                compare(a, draw[i], name)
                compare(b, draw[i+1], name)
    maxdiff = max(abs(a-b) for a,b in zip(*length))
    amp = math.sqrt(sum((a[1]-b[1])**2 for a,b in zip(*paths)))/2
    require(max(force_error) < EPS and max(arm_error) < EPS, 'Force or moment per unit tension changed')
    require(maxdiff < EPS and abs(amp-1.20) < EPS, 'Path match or amplitude changed')
    for i in (0,7):
        for key in ('fx','fy','M_m'):
            require(abs(float(geo[0,i][key])-float(geo[1,i][key])) < EPS, 'Terminal actions differ')
    for i,name in enumerate(('dot_164','poly_165','box_166')):
        k = float(opt[i]['k_kNm'])
        d = float(opt[i]['d_kNsm'])
        compare(art[name][0], (395 + (k-567.3)*19.7, 183 - (d-114.76)*87.5), name)
    return dict(phase_arrows=9, node_records=16, path_segments=7,
                amplitude_m=amp, max_segment_difference_m=maxdiff,
                max_normalized_force_error=max(force_error), max_moment_arm_error_m=max(arm_error),
                tuning_markers=3, point_checks=len(errors),
                max_distance_pt=2*max(errors), tolerance_pt=2*TOL)

if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
