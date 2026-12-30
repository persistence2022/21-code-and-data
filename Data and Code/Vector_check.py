import math
import hashlib
from pathlib import Path
import struct

def rawhash(f):
    with Path(f).open('rb') as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()

def records(f):
    b=Path(f).read_bytes()
    device_ranges={1: [(8,24),(72,88),(100,108)],11:[(8,16)],62:[(8,24)],63:[(8,24)],64:[(8,24)],84:[(8,24)]}
    pos=0
    while pos<len(b):
        tag,n=struct.unpack_from('<II',b,pos)
        if n<8 or n%4 or pos+n>len(b):
            raise ValueError('Invalid EMF record')
        data=bytearray(b[pos:pos+n])
        for a,c in device_ranges.get(tag,[]):
            data[a:c]=bytes(c-a)
        yield tag,bytes(data),b[pos:pos+n]
        pos+=n
    if pos!=len(b):
        raise ValueError('Record boundary')

def compare(a,b):
    if rawhash(a)==rawhash(b):
        return 'exact',0
    if a.suffix.lower()!='.emf':
        raise ValueError('Mismatch '+str(a))
    different=0
    for i,(r,s) in enumerate(zip(records(a),records(b),strict=True)):
        if r[:2]!=s[:2]:
            raise ValueError('EMF drawing record changed '+str(a)+' '+str(i)+' '+str(r[0]))
        different+=int(r[2]!=s[2])
    return 'device fields only',different


def preserve_spacing(path):
    import re
    path = Path(path)
    if path.suffix.lower() != '.svg':
        return
    def spacing(match):
        attrs, text = match.groups()
        if '  ' not in text.strip() or 'xml:space=' in attrs:
            return match.group(0)
        if 'style="' not in attrs:
            raise ValueError('Expected an inline type specification')
        attrs = attrs.replace('style="', 'style="white-space: pre; ', 1)
        return '<text xml:space="preserve"' + attrs + '>' + text + '</text>'
    original = path.read_bytes().decode('utf-8')
    revised = re.sub(r'<text(\s+[^>]+)>([^<>]+)</text>', spacing, original)
    if original != revised:
        path.write_bytes(revised.encode('utf-8'))

