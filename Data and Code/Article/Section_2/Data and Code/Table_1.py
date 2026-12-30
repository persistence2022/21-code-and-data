from pathlib import Path
import csv,json
src=Path(__file__).resolve().parent.parent/'Figures and Table'/'Table_1'
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as s:return list(csv.DictReader(s))
z=read(src/'rotors.csv')
assert [int(r['MW']) for r in z]==[5,10]
speeds=json.loads((src/'Operating_conditions.json').read_text(encoding='utf8'))
records=[
    ('Blade span','m','span',1,1),
    ('Integrated blade mass','kg','total',1,4),
    ('Generalized blade mass','kg','M',1,4),
    ('Generalized blade stiffness','kN/m','K',1000,4),
    ('Reference bending frequency','Hz','blade_Hz',1,4),
    ('Effective tower mass','kg','MT',1,4),
    ('Tower stiffness','MN/m','KT',1e6,5),
    ('Tower damping','kN s/m','CT',1000,4),
    ('Inertance scale','t','mi',1000,4),
    ('Cable mass coefficient','kg','mc',1,4),
    ('Cable stiffness','kN/m','kc',1000,4)]
tbl=[['Quantity','Unit','5 MW','10 MW']]
for title,unit,col,scale,dp in records:
    v=[float(r[col])/scale for r in z]
    values=[format(y,'.'+str(dp)+'f')for y in v]
    if col=='MT':values[0]=str(int(v[0]))
    tbl.append([title,unit,*values])
tbl.append(['Carrier frequency band','rad/s',*[(' to '.join(format(float(r[c]),'.4f'if j else'.0f')for c in ('band_low','band_high')))for j,r in enumerate(z)]])
rates=[', '.join(format(float(v),'.2f') for v in speeds['5 MW rotor speeds in rad/s'])+' rad/s',
       ', '.join(format(float(v),'g')for v in speeds['10 MW rotor speeds in rpm'])+' rpm']
tbl.append(['Rotor speeds','rad/s or rpm',*rates])
out=Path(__file__).resolve().parent/'Rendered'/'Table_1'
out.mkdir(parents=True,exist_ok=True)
with (out/'Table_1.csv').open('w',encoding='utf-8-sig',newline='')as f:csv.writer(f).writerows(tbl)
assert read(out/'Table_1.csv')==read(src/'Table_1.csv')
print('All 13 rows match the companion table.')
