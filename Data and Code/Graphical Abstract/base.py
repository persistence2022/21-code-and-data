from pathlib import Path
from lxml import etree as ET
import pymupdf as ft
import os,sys,math,csv,re,io,hashlib,json,zipfile as z
if not __debug__:
    raise RuntimeError('Keep assertions enabled')
A=Path(__file__).resolve().parent
C=A.parent
N=C/'numerical'
S=C.parent
F=S/'Figures'
if (F/'Main_Manuscript').is_dir():
    F=F/'Main_Manuscript'
def original():
    return F/'Figure_1/Figure_1.pptx'
def rows(f):
    with f.open('r',encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream,strict=True))
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
