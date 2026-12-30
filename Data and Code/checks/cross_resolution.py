from __future__ import annotations
import re, math, unicodedata, collections
import argparse, csv, hashlib, json, posixpath, sys, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

HOME=Path(__file__).resolve().parents[1]
from locations import NUMERICAL as CODE

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as fp:
        return list(csv.DictReader(fp))

def digest(f):
    with f.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def resolve(base,entry):
    p=(base/entry).resolve()
    require(p.is_relative_to(base.resolve()),f"Path outside folder {entry}")
    return p

def expanded_rows():
    from decimal import Decimal as D
    transfer=[];batches=[]
    def sid(obj):
        return hashlib.sha256(json.dumps(obj,sort_keys=True).encode("utf8")).hexdigest()
    def asnum(s):
        v=D(s)
        require(v.is_finite(),s)
        return float(v).hex()
    total_scans=0
    homes={11:'balance',12:'tangent',13:'peak',14:'scale',15:'setpoint',16:'implementation',
           19:'radius',20:'mesh',21:'reserve',22:'border'}
    for index,prefix in homes.items():
        path=CODE/(prefix+"_results")
        for folder in sorted(path.glob("n*")):
            if not folder.is_dir():continue
            label=folder.name
            nid,side=label.split("_")[:2]
            if index>=20:

                meta=[r for r in rows(CODE/'mesh_results'/'cases.csv')if r['case']==label]
                require(len(meta)==2 and {(r['n_el'],r['H'])for r in meta}=={('768','10')},'Receivers')
                nid,side='n'+meta[0]['n_el'],'H'+meta[0]['H']
                ref=CODE/'mesh_results'/label
                for r in ('geometry','device','reassembled','spectrum'):
                    require(rows(ref/(r+'.csv'))==rows(folder/(r+'.csv')),label+' grid identity '+r)
            settings=rows(folder/"transfer.csv")
            period=[r for r in rows(folder/"periodic.csv")if r["accepted"]=="1"]
            geo=rows(folder/"geometry.csv")
            device=rows(folder/"device.csv")
            force=rows(folder/"reassembled.csv")
            scans=len({x["run"]for x in rows(folder/"bands.csv")})
            total_scans+=scans
            require(len(period)==len(settings)*3 and len(geo)==16 and len(device)==len(force)==2,label)
            batches.append(["R"+str(index),prefix,label,nid[1:],side[1:],len(settings),len(period),scans])
            for number,rec in enumerate(settings,1):
                route=rec["receiver"]
                dev=next(x for x in device if x["role"]==route)
                tx=next(x for x in force if x["role"]==route)
                points=sorted([x for x in geo if x["profile"]==route],key=lambda r:int(r["node"]))
                require(len(points)==8,label+" geometry")
                geom=tuple((asnum(g["x_m"]),asnum(g["e_m"]))for g in points)
                oper=(nid,side,asnum(tx["tension_N"]),geom,tuple(asnum(dev[k])for k in ("kc_Nm","mc_kg","mi_kg")))
                coefficients=tuple(asnum(rec[k])for k in ("k_kNm","d_kNsm"))
                scenario=sid(oper)
                key=sid([oper,coefficients])
                use=[v for v in period if all(asnum(v[g])==asnum(rec[g]) for g in ("method","receiver","owner","k_kNm","d_kNsm"))]
                check=[v for v in use if v["frequency_checked"]=="1"]
                require(len(use)==3 and {D(v["Omega"])for v in use}=={D(".75"),D("1"),D("1.27")}and len(check)==1,label+" periodic cases")
                cv=check[0]
                require(all(asnum(cv[v])==asnum(rec[v])for v in ("Omega","omega","sector")),label+" point matching")
                rho=max(D(v["rho"])for v in use)
                diff=D(cv["relative_difference"])
                require(D(0)<rho<D("0.901") and D(0)<=diff<D("0.000017"),label+" stability or point")
                require(D(rec["gain_low"])<=D(rec["gain_high"]) and D(rec.get("best_lo",rec.get("common_low")))<=D(rec.get("best_hi",rec.get("common_high"))),label+" response")
                transfer.append(["R"+str(index),label,str(number),rec["method"],rec["owner"],route,nid[1:],side[1:],tx["tension_N"],rec["k_kNm"],rec["d_kNsm"],scenario,key,rec["gain_low"],rec["gain_high"],rec["omega"],rec["Omega"],rec["sector"],str(rho),str(diff)])
    groups=collections.defaultdict(list)
    for k,r in enumerate(transfer,1):
        groups[r[12]].append(k)
    for idx in groups.values():
        for i in idx:transfer[i-1].extend([str(idx[0]),str(len(idx))])
        require(max(D(transfer[i-1][13])for i in idx)<=min(D(transfer[i-1][14])for i in idx),"Duplicate response disagreement")
    require((len(transfer),len(batches),total_scans)==(401,36,1088),"Transfer or spectrum counts")
    return batches,transfer
