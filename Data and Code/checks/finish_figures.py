from pathlib import Path
import csv, os, re, zipfile, sys, io, json, hashlib, argparse
from xml.etree import ElementTree as ET

def require(test,name):
    if not test:raise ValueError(str(name))
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def stamp_office(path,title):

    buf=io.BytesIO()
    untouched={}
    with zipfile.ZipFile(path)as src, zipfile.ZipFile(buf,'w')as dest:
        for item in src.infolist():
            raw=src.read(item)
            if item.filename in ('docProps/app.xml','docProps/core.xml'):
                raw=re.sub(rb'<(?:\w+:)?(?:AppVersion|revision|lastModifiedBy|version|created|modified|description)\b[^>]*>[^<]*</(?:\w+:)?(?:AppVersion|revision|lastModifiedBy|version|created|modified|description)>',b'',raw)
                raw=re.sub(rb'<dc:title>[^<]*</dc:title>',b'<dc:title>'+title.encode('ascii')+b'</dc:title>',raw)
                ET.fromstring(raw)
            else:untouched[item.filename]=hashlib.sha256(raw).digest()
            dest.writestr(item,raw)
    with zipfile.ZipFile(buf)as check:
        require(check.testzip() is None and all(hashlib.sha256(check.read(k)).digest()==v
            for k,v in untouched.items()),path)
    if buf.getvalue()!=path.read_bytes():path.write_bytes(buf.getvalue())

def office_pdf(path,title):
    import pymupdf as pdf
    with pdf.open(path)as f:
        if f.metadata.get('title')==title:return
        require(len(f)==1 and not f[0].get_images(full=True),path)
        before=f[0].get_pixmap(matrix=pdf.Matrix(2,2)).digest
        f.set_metadata({'title':title})
        blob=f.tobytes(garbage=3,deflate=True)
    with pdf.open(stream=blob,filetype='pdf')as test:
        require(before==test[0].get_pixmap(matrix=pdf.Matrix(2,2)).digest,path)
    path.write_bytes(blob)

def ordered(work):
    root=work/'figures'
    mapfile=Path(__file__).resolve().parent/'placements.json'
    items=json.loads(mapfile.read_text('utf8'))


    ledger=mapfile.with_name('plot_links.csv')
    with ledger.open(encoding='utf-8-sig',newline='')as fp:
        tabulated={row['figure']for row in csv.DictReader(fp)}
    ids=tabulated | {'2','S38'}
    n_main=sum(not x.startswith('S') for x in ids)
    n_supp=len(ids)-n_main
    order=[str(i+1)for i in range(n_main)]+['S'+str(i+1)for i in range(n_supp)]
    require(set(order)==ids and [q['id']for q in items]==order,'Order or input inventory')
    require({p.name for p in root.iterdir() if p.is_dir()}=={'Figure_'+q['id'] for q in items},'Number of figures')
    links=[];count=0
    for q in items:
        n=q['id']
        tag='Figure_'+n
        folder=root/tag
        label='Figure '+n
        require(folder.resolve()==folder and folder.is_dir(),folder)
        ext='.pptx'if q['plot']in ['1','2','3','15','19']else'.svg'
        native=folder/(tag+ext)
        pdf=folder/(tag+'.pdf')
        emf=folder/(tag+'.emf')
        if ext=='.pptx':
            stamp_office(native,label)
            office_pdf(pdf,label)
            count+=1
        else:
            tree=ET.parse(native)
            require(not any(t.tag.rsplit('}',1)[-1]=='image'for t in tree.iter()),tag)
        caption=folder/'caption.txt'
        expected=q['plain']
        require(expected.startswith(label+'. ') and not re.search('[;:"“”‘’–—、]',expected),tag)
        require(all('('+t+')' in expected for t in q['panels']),tag)
        if caption.read_text('utf-8-sig').strip()!=expected:
            caption.write_text(expected+'\n',encoding='utf8',newline='\n')
        links.append((n,q['plot'],q['section'],native.relative_to(root).as_posix(),
                      sha(native),sha(pdf),sha(emf),sha(caption)))
    require(count==5,'Office originals')
    with (work/'figure_manifest.csv').open('w',encoding='utf-8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('figure source_plot section native native_sha pdf_sha emf_sha caption_sha'.split())
        w.writerows(links)
    print('Checked',len(links),'figure folders including',count,'editable presentations')

if __name__=='__main__':
    p=argparse.ArgumentParser(description='Update only optional Office metadata and validate the final figure order.')
    p.add_argument('work',type=Path)
    base=Path(__file__).resolve().parents[1]
    path=p.parse_args().work.resolve(strict=True)
    require(not path.is_relative_to(base) and not base.is_relative_to(path),'Isolated output path')
    ordered(path)
