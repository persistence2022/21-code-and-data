from pathlib import Path
import struct
import argparse
import json

def require(test,why):
    if not test:
        raise ValueError(why)

def decode(blob):
    require(len(blob)>=108 and blob[40:44]==b' EMF','Missing metafile header')
    pair=lambda i:struct.unpack_from('<2i',blob,i)
    x0,y0=pair(24)
    x1,y1=pair(32)
    frame=x1-x0,y1-y0
    device=pair(72);metric=pair(80)
    require(min(*device,*metric,*frame)>0,'Nonpositive mapping scale')
    require(struct.unpack_from('<I',blob,48)[0]==len(blob),'File size')
    count=0;location=0;map_mode=[];logical=[];extent=[];text=0
    while location<len(blob):
        op,n=struct.unpack_from('<II',blob,location)
        require(n>=8 and not n%4 and location+n<=len(blob),'Bad record length')
        if op==17:
            map_mode.append(struct.unpack_from('<I',blob,location+8)[0])
        if op==9:logical.append(pair(location+8))
        if op==11:extent.append(pair(location+8))
        if op==84:text+=1
        require(op not in (76,77,78,79,80,81,114,116),'Unexpected raster record')
        count+=1
        location+=n
    require(count==struct.unpack_from('<I',blob,52)[0] and op==14 and text>0,'Incomplete drawing')
    require(map_mode==[8] and len(extent)==1 and len(logical)==1,'Non-unique page mapping')
    pixels=extent[0]
    delta=[]
    for side,mm,px,actual,points in zip(frame,metric,device,pixels,logical[0],strict=True):


        require(actual>0 and points>0,'Empty viewport or logical window')
        require(2*abs(side*7200-points*2540)<=7200+2540,'Point and metric size differ')
        diff=actual*mm*100-side*px
        require(2*abs(diff)<=mm*100,'Viewport differs from recorded physical size')
        delta.append(diff/(mm*100))
    return (*frame,*device,*metric,*logical[0],*pixels,*delta,count,text)

def validate(folder):
    vector=sorted(folder.glob('Figure_*/*.svg'))
    records=json.loads((Path(__file__).resolve().parent/'placements.json').read_text('utf-8'))
    figures={'Figure_'+r['id']for r in records}
    office={'Figure_'+r['id'] for r in records if r['plot'] in ('1','2','3','15','19')}
    require(len(figures)==len(records) and len(office)==5,'Inconsistent drawing registry')
    need=figures-office
    require({f.relative_to(folder).as_posix()for f in vector}=={s+'/'+s+'.svg'for s in need},
            'Expected one matching source for every quantitative plot')
    require({f.relative_to(folder).as_posix() for f in folder.glob('Figure_*/*.pptx')}==
            {s+'/'+s+'.pptx' for s in office},'Expected a presentation for every schematic')
    rows=[]
    for f in vector:
        p=f.with_suffix('.emf')
        require(p.name==p.parent.name+'.emf','Drawing and folder disagree')
        try:
            rows.append((f.stem,*decode(p.read_bytes())))
        except (ValueError,struct.error)as error:
            raise ValueError(f'{f.stem}    {error}') from error
    print('Metafile page mappings',len(rows),'max pixel rounding',max(abs(v)for x in rows for v in x[-4:-2]))
    return rows

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Test page geometry independent of the native drawing program.')
    parser.add_argument('artwork',type=Path)
    validate(parser.parse_args().artwork)

