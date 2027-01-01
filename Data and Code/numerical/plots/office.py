from pathlib import Path
import math,os,sys,hashlib,json,tempfile,shutil,csv,struct,time,html
from typing import Final
from math import pi,cos,sin,radians
import pymupdf as fitz
from pptx import Presentation
from pptx.util import Pt
from PIL import ImageFont
BASE=Path(__file__).resolve().parents[1]
NAVY='183449';INK='163247';GREY='536A77';PALE='EEF3F6';EDGE='CDD9E1'
WHITE='FFFFFF';BLUE='006BA6';GREEN='007D70';ORANGE='C3520E';VIOLET='7D509B'
BGL='E6F2F9';BGG='E4F3EF';BGO='FDF0E5';BGP='F2EBF7';MID='7790A0'
FONT='Times New Roman'
W=540.; S=2
def norm(q):return os.path.normcase(os.path.realpath(str(q)))
def sha(q):return hashlib.sha256(Path(q).read_bytes()).hexdigest()
def rgb(h):return int.from_bytes(bytes.fromhex(h),'little')
def location(home):return home/'figures'
def outdir(home,n):
    f=location(home)/('Figure_'+str(n))
    f.mkdir(exist_ok=True,parents=True)
    return f

class Drawing:
    def __init__(self,h):
        self.h=h;self.items=[];self.layer='base'
    def group(self,label):self.layer=label
    def add(self,kind,**data):
        self.items.append(dict(kind=kind,layer=self.layer,**data))
    def box(self,x,y,w,h,fill=WHITE,line='',lw=.7):
        self.add('box',x=x,y=y,w=w,h=h,fill=fill,line=line,lw=lw)
    def dot(self,x,y,r,fill=WHITE,line='',lw=.7):
        self.add('dot',x=x-r,y=y-r,w=2*r,h=2*r,fill=fill,line=line,lw=lw)
    def text(self,x,y,w,h,txt,size=10,color=INK,bold=False,align='center',ital=False):
        self.add('text',x=x,y=y,w=w,h=h,text=txt,size=size,color=color,bold=bold,align=align,ital=ital)
    def line(self,x1,y1,x2,y2,color=INK,lw=.9,end=0,dash=False,conn=False):
        self.add('connector' if conn else 'line',a=[x1,y1],b=[x2,y2],color=color,lw=lw,end=end,dash=dash)
    def poly(self,xy,fill='',line=INK,lw=.9):
        self.add('poly',xy=xy,fill=fill,line=line,lw=lw)
    def down(self,x,y,y2):
        self.line(x,y,x,y2,NAVY,1.35,1,conn=True)
    def panel(self,x,y,letter):
        self.text(x,y,20,15,'('+letter+')',11.6,INK,True,'left')
    def rotor(self,x,y,r,angle=0,base=True,loads=False):
        def pt(a,d,u=0):
            w=radians(a-90)
            return (x+cos(w)*d-sin(w)*u,y+sin(w)*d+cos(w)*u)
        if base:
            self.poly([(x-.030*r,y),(x+.03*r,y),(x+.067*r,y+1.5*r),(x-.067*r,y+1.5*r)],'E1E9ED',GREY,.75)
            self.line(x-.26*r,y+1.5*r,x+.26*r,y+1.5*r,INK,1.0)
            for j in range(-2,3):
                self.line(x+.1*r*j,y+1.5*r,x+.1*r*j-.05*r,y+1.58*r,GREY,.5)
        for a,col in zip([angle,angle+120,angle+240],[BLUE,GREEN,ORANGE]):
            data=[(.03,-.036),(.24,-.074),(.41,-.063),(.83,-.026),(1,-.009),(1,.01),(.47,.041),(.25,.067),(.03,.037)]
            self.poly([pt(a,l*r,d*r)for l,d in data],col,col,.45)
            if loads:
                u=pt(a,r,.025*r);v=pt(a,r,.34*r)
                self.line(*u,*v,col,1.25,1)
        self.dot(x,y,.111*r,WHITE,NAVY,.95)
        self.dot(x,y,.047*r,NAVY)
    def spring(self,x,y,w,col=INK,amp=3,level=.95):
        a=w*.14;b=w*.72
        pts=[(x,y),(x+a,y)]+[(x+a+b*(j+.5)/10,y+(1-2*(j%2))*amp)for j in range(10)]+[(x+w-a,y),(x+w,y)]
        self.poly(pts,'',col,level)
    def dashpot(self,x,y,w,col=INK,amp=4):
        self.line(x,y,x+w*.35,y,col,1)
        self.poly([(x+w*.65,y-amp),(x+w*.35,y-amp),(x+w*.35,y+amp),(x+w*.65,y+amp)],'',col,1)
        self.line(x+w*.54,y-.74*amp,x+w*.54,y+.74*amp,col,1.3)
        self.line(x+w*.54,y,x+w,y,col,1)
    def inerter(self,x,y,w,col=INK,amp=4):
        for i in [.43,.57]:self.line(x+w*i,y-amp,x+w*i,y+amp,col,1.7)
        self.line(x,y,x+.43*w,y,col,1)
        self.line(x+.57*w,y,x+w,y,col,1)
    def phases(self,x,y,rad,angles):
        for j,(off,color) in enumerate(zip(angles,[BLUE,GREEN,ORANGE])):
            u=x+(j-1)*rad*2.8
            self.dot(u,y,rad,WHITE,EDGE,.8)
            self.line(u,y,u+rad*.86*cos(radians(off)),y-rad*.86*sin(radians(off)),color,1.15,1)
            self.dot(u,y,.95,color)
    def svg(self,out):
        contents=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{self.h}" viewBox="0 0 {W} {self.h}"><rect width="100%" height="100%" fill="#fff"/>']
        for a in self.items:
            t=a['kind'];fill='#'+a['fill'] if a.get('fill') else 'none';stroke='#'+a['line'] if a.get('line') else 'none'
            lw=a.get('lw',1)
            if t=='box':
                contents.append(f'<rect x="{a["x"]}" y="{a["y"]}" width="{a["w"]}" height="{a["h"]}" fill="{fill}" stroke="{stroke}" stroke-width="{lw}"/>')
            elif t=='dot':
                contents.append(f'<circle cx="{a["x"]+a["w"]/2}" cy="{a["y"]+a["h"]/2}" r="{a["w"]/2}" fill="{fill}" stroke="{stroke}" stroke-width="{lw}"/>')
            elif t=='poly':
                pts=' '.join(f'{x},{y}' for x,y in a['xy']);typ='polygon' if fill!='none' else 'polyline'
                contents.append(f'<{typ} points="{pts}" fill="{fill}" stroke="{stroke}" stroke-width="{lw}"/>')
            elif t=='text':
                alg={'left':('start',0),'center':('middle',.5),'right':('end',1)}[a['align']]
                for j,s in enumerate(a['text'].split('\n')):
                    size=a['size']
                    contents.append(f'<text x="{a["x"]+alg[1]*a["w"]}" y="{a["y"]+a["h"]/2+size*(.34+1.12*(j-.5*a["text"].count(chr(10))))}" font-family="Times New Roman" font-weight="{700 if a["bold"] else 400}" font-size="{size}" fill="#{a["color"]}" text-anchor="{alg[0]}">{html.escape(s)}</text>')
            else:
                x,y=a['a'];u,v=a['b'];color=a['color']
                contents.append(f'<path d="M{x} {y}L{u} {v}" stroke="#{color}" stroke-width="{lw}"/>')
                if a.get('end'):
                    angle=math.atan2(v-y,u-x)
                    tri=' '.join(f'{u-3*lw*cos(angle+j)},{v-3*lw*sin(angle+j)}'for j in [-.44,.44])
                    contents.append(f'<polygon points="{u},{v} {tri}" fill="#{color}"/>')
        out.write_text(''.join(contents)+'</svg>',encoding='utf8')
        f=fitz.open(str(out))
        f[0].get_pixmap(matrix=fitz.Matrix(1.75,1.75)).save(out.with_suffix('.png'))
def workflow(home):

    home=Path(home)
    folder=home/'anchor_results'/'locked'/'refined'
    def read(tag):
        with (folder/(tag+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
    geometry=read('geometry')
    optimum=read('optimum')
    assert len(geometry)==16 and len(optimum)==3
    d=Drawing(409)
    def box(name,x,y,w,h,fill,border=''):
        d.add('box',x=x,y=y,w=w,h=h,fill=fill,line=border,lw=.65,node=name)
    def arrow(name,source,target,x,a,b):
        d.add('connector',a=[x,a],b=[x,b],color=INK,lw=1.12,end=1,dash=False,
              node=name,from_node=source,to_node=target)
    def diamond(x,y,r,c):d.poly([(x-r,y),(x,y-r),(x+r,y),(x,y+r)],c,c,.55)
    def clamp(x,y,h,right=False):
        direction=1 if right else -1
        d.line(x,y-h/2,x,y+h/2,INK,1.2)
        n=max(4,round(h/7))
        for j in range(n+1):
            top=y-h/2+j*h/n
            d.line(x,top,x+direction*3,top+2.,GREY,.57)
    def small(x,y,w,s,col=INK,sz=9.85,bold=False):
        d.text(x-w/2,y-7,w,14,s,sz,col,bold)
    def marker(i,x,y,r):
        if i==0:d.dot(x,y,r,WHITE,BLUE,1.1)
        elif i==1:diamond(x,y,r+.12,VIOLET)
        else:d.box(x-r,y-r,2*r,2*r,GREEN)
    names=['Rotor','Route','Device']
    information=[(90,'(a)  Rotor loading',BLUE,'EDF6FA'),(270,'(b)  Guided cables',VIOLET,'F4F0F8'),
                 (450,'(c)  Passive terminal',ORANGE,'FFF4E9')]
    for i,(x,title,c,fill)in enumerate(information):
        n=names[i]
        d.group(n+' input')
        box(n+'In',x-85,4,170,100,fill)
        d.box(x-85,4,170,2,c)
        small(x,17,167,title,c,11.7,True)
        if i==0:
            d.rotor(50,56,27.2,0,True,True)
            d.line(55,56,82,56,NAVY,.95,1)
            small(127,36,86,'5 MW rotor',BLUE,10.65,True)
            small(127,52,86,'10 MW check')
            d.line(90,64,164,64,'ABC9DB',.7)
            small(127,76,87,'Tip loading',INK,10.1)
            small(127,91,86,'1 N norm',GREY,9.7)
        elif i==1:
            clamp(197,78,13)
            d.line(197,78,344,78,NAVY,1.08)
            series=[]
            for ident in range(2):
                pts=[(197+147*float(q['x_m'])/61.5,74-30.5*float(q['e_m']))for q in geometry if int(q['profile'])==ident]
                assert len(pts)==8 and all(a[0]<b[0]for a,b in zip(pts,pts[1:]))
                series.append(pts)
            for j in range(8):
                a,b=series[0][j]
                e,f=series[1][j]
                d.line(a,78,a,min(b,f),'AEB8C6',.63,dash=True)
            d.poly(series[0],'',BLUE,1.17)
            for a,b in zip(series[1][1:-2],series[1][2:-1]):d.line(*a,*b,VIOLET,1.22,dash=True)
            for k,z in enumerate(series):
                for a,b in z[2:-2]:marker(k,a,b,2.18)
            for j in (0,1,-2,-1):d.dot(*series[0][j],1.35,INK)
            for j,col in enumerate((BLUE,VIOLET)):
                v=211+j*70
                d.line(v,92,v+20,92,col,1.1,dash=j==1)
                marker(j,v+10,92,1.96)
                small(v+42,92,39,['Path P','Path Q'][j],col,9.75,True)
        else:
            clamp(517,61,53,True)
            d.line(429,40,429,82,INK,1.12)
            d.line(429,40,443,40,INK,.95)
            d.spring(443,40,53,INK,4.25)
            d.line(496,40,517,40,INK,.95)
            d.dashpot(429,61,88,INK,5.)
            d.inerter(429,82,88,INK,5.)
            d.line(377,61,429,61,BLUE,1.68)
            d.box(374,58,6,6,WHITE,BLUE,1.)
            d.dot(429,61,2.7,WHITE,ORANGE,1.15)
            small(397,43,49,'Cable',BLUE,10.35,True)
            d.line(377,76,377,65,BLUE,.72)
            d.line(377,76,386,76,BLUE,.72)
            small(403,76,33,'Port',BLUE,9.8)
        d.group(n+' method')
        box(n+'Method',x-85,118,170,91,WHITE,EDGE)
        small(x,130,159,['Cyclic inputs','Unit tension','Minimax search'][i],INK,10.8,True)
        if i==0:
            for j,(label,angle)in enumerate([('Collective',0),('Lower',120),('Upper',-120)]):
                yy=149+j*23
                d.text(16,yy-7,66,14,label,9.8,[INK,GREEN,ORANGE][j],True,'left')
                d.phases(121,yy,9.1,(0,angle,-angle))
        elif i==1:
            clamp(202,189,13)
            d.box(202,187,135,3.8,'E4EDF1',GREY,.55)
            d.poly([(204,165),(269.5,144),(335,165)],'',VIOLET,1.3)
            for xx in (204,335):d.line(xx,165,xx,187,MID,.76,dash=True)
            d.line(269.5,144,269.5,169,ORANGE,1.4,1)
            d.line(269.5,183,269.5,187,MID,.76,dash=True)
            for xx,sg in [(269.5,-1),(269.5,1)]:
                d.line(xx,144,xx+sg*35,155.22,VIOLET,1.18,1)
            for a,b in [(204,165),(269.5,144),(335,165)]:d.dot(a,b,2.25,WHITE,VIOLET,1.)
            small(270,176,94,'Guide reaction',ORANGE,9.45,True)
            small(270,199,132,'Virtual work',INK,9.85)
        else:
            d.line(383,189,460,189,GREY,.82,1)
            d.line(383,189,383,141,GREY,.82,1)
            small(429,145,71,'Damping',GREY,9.5)
            small(421,199,75,'Stiffness',GREY,9.5)
            for j,r in enumerate(optimum):
                xx=395+(float(r['k_kNm'])-567.3)*19.7
                yy=183-(float(r['d_kNsm'])-114.76)*87.5
                assert 388<xx<456 and 147<yy<186
                marker(j,xx,yy,2.87)
            for j,(label,col)in enumerate([('P',BLUE),('Q',VIOLET),('Shared',GREEN)]):
                yy=151+j*19.75
                marker(j,474,yy,2.55)
                d.text(482,yy-7,49,14,label,9.96,col,True,'left')
        d.group(n+' evidence')
        box(n+'Relation',x-85,223,170,40,fill)
        small(x,235,165,['Rotating beam and tower','Matched readings','Shared and separate tuning'][i],c,10.4,True)
        small(x,251,165,['Sidebands at three speeds','Mode and two flexibilities','Relative loss and peak cap'][i],INK,9.65)
    d.group('Solution checks')
    for left,n,width in [(5,'Rotor',170),(175,'Route',190),(365,'Device',170)]:
        box(n+'Check',left,277,width,43,NAVY,NAVY)
    for x,t,q in [(90,'Frequency bounds','5 to 9 rad/s'),(270,'Full beam solutions','Mesh and harmonic order'),
                  (450,'Periodic stability','Time integration')]:
        small(x,290,165,t,WHITE,10.55,True)
        small(x,306,170,q,'C6E0EB',9.7)
    for xx in (175,365):d.line(xx,285,xx,312,'7393A7',.65)
    d.group('Engineering decisions')
    box('Decide',5,334,530,71,'F0F7F5')
    small(270,345,405,'Separate peak searches over frequency and load',NAVY,10.55,True)
    for xx in (175,365):d.line(xx,355,xx,397,'A7CAC4',.65)

    clamp(31,376,12)
    d.line(31,376,75,376,MID,.8,dash=True)
    d.poly([(31,376),(40,376),(48,375),(57,373),(66,369),(75,363)],'',BLUE,1.28)
    d.line(75,376,75,364,BLUE,1.12,1)
    d.dot(75,363,1.95,WHITE,BLUE,.92)
    small(122,369,77,'Tip gain',BLUE,10.6,True)
    d.line(201,370,251,370,GREY,.84,dash=True)
    d.box(218,365,16,10,WHITE,VIOLET,1.)
    d.line(218,370,199,370,VIOLET,1.28,1)
    d.line(234,370,253,370,VIOLET,1.28,1)
    small(305,369,95,'Elastic force',VIOLET,10.6,True)
    d.line(387,360,387,378,GREY,.86)
    d.line(431,360,431,378,GREY,.86)
    d.line(409,369,389,369,GREEN,1.16,1)
    d.line(409,369,429,369,GREEN,1.16,1)
    small(478,369,77,'Travel',GREEN,10.6,True)
    for xx,txt in ((90,'Tuning tolerance'),(270,'Force allowance'),(450,'Stroke allowance')):
        small(xx,395,160,txt,NAVY,10.25,True)
    for i,n in enumerate(names):
        u=90+180*i
        arrow('A_'+n,n+'In',n+'Method',u,104,118)
        arrow('B_'+n,n+'Method',n+'Relation',u,209,223)
        arrow('C_'+n,n+'Relation',n+'Check',u,263,277)
    arrow('Decision','RouteCheck','Decide',270,320,334)
    return d

def mechanics():
    d=Drawing(317)
    d.group('Axes')
    d.line(265,6,265,311,EDGE,.6)
    d.line(6,159,534,159,EDGE,.6)
    d.group('Rotor kinematics')
    d.panel(4,2,'a')
    d.rotor(106,67,50,0,True,False)
    d.line(107.25,17,123,17,BLUE,1.25,1)
    d.line(99.25,67,83.5,67,BLUE,1.25,1)
    d.text(8,53,70,14,'Hub reaction',9.4,BLUE,False,'right')
    d.text(25,12,70,14,'Blade 1',9.4,BLUE,True,'right')
    d.text(157,91,61,14,'Blade 2',9.4,GREEN,True,'left')
    d.text(7,96,49,14,'Blade 3',9.4,ORANGE,True,'left')
    d.text(133,9,121,16,'Tangential tip force',9.3,BLUE,False,'left')
    d.line(118,66,184,66,NAVY,1.3,2)
    d.text(126,46,116,15,'Tower translation',9.5,INK,False,'left')
    d.line(110,125,148,125,GREY,.65)
    d.text(153,117,88,15,'Flexible tower',9.4,GREY,False,'left')
    d.group('Cable paths')
    d.panel(274,2,'b')
    for j,(y,color,title) in enumerate([(66,BLUE,'Constant offset'),(135,GREEN,'Tapered offset')]):
        x=306;e=510;offset=[16,28][j]
        d.line(x,y-32,x,y+10,INK,1.5)
        for k in range(6):d.line(x,y-31+k*7,x-5,y-27+k*7,GREY,.6)
        d.poly([(x,y-1.8),(e,y-.65),(e,y+.65),(x,y+1.8)],PALE,GREY,.8)
        d.line(x,y-offset,e,y-offset*(1-j),color,1.55)
        d.dot(x,y-offset,2.1,color);d.dot(e,y-offset*(1-j),2.1,color)
        d.line(e,y-1,e,y-offset+2,NAVY,.65,dash=True) if not j else None
        d.text(321,y-offset-20,167,16,title,10.3,color,True)
        d.line(318,y-(offset*(1-12*j/(e-x)))+2.5,318,y-3.8,color,.82,2)
        d.line(e,y+1,e,y+13,NAVY,1.05,1)
        d.text(477,y+7,27,14,'Tip',9.3,GREY,False,'right')
    d.text(271,61,29,14,'Root',9,GREY)
    d.text(365,69,88,13,'Beam axis',9,GREY)
    d.group('Parallel device')
    d.panel(4,164,'c')
    d.text(12,176,111,17,'Blade port motion',9.9,BLUE,True)
    d.line(41,198,75,198,BLUE,1.15,1)
    d.text(133,176,115,17,'Device motion',9.9,ORANGE,True)
    d.line(141,198,175,198,ORANGE,1.15,1)
    d.box(37,247,8,8,BGL,BLUE,1.0)
    d.line(45,251,135,251,BLUE,2.4)
    for a in [64,85,106]:
        d.dot(a,251,2.3,WHITE,BLUE,.7)
    d.text(38,225,98,16,'Elastic cable',9.7,BLUE)
    d.text(7,260,68,14,'Cable end',9.25,GREY)
    d.line(139,214,139,288,ORANGE,1.4)
    d.dot(139,251,3.8,WHITE,ORANGE,1.3)
    d.line(235,206,235,298,NAVY,1.5)
    for j in range(13):d.line(235,209+7*j,240,205+7*j,GREY,.65)
    d.spring(139,214,96,INK,4.2)
    d.dashpot(143,251,92,INK,5.2)
    d.inerter(139,288,96,INK,5)
    for y,txt in [(220,'Spring'),(257,'Damper'),(294,'Inerter')]:d.text(150,y,74,13,txt,9.1,NAVY)
    d.text(10,288,119,16,'Root support at right',9.25,GREY)
    d.group('Interblade phase')
    d.panel(274,164,'d')
    x0=428;rad=15.8
    for i,col in enumerate([BLUE,GREEN,ORANGE]):
        u=x0+(i-1)*rad*2.8
        d.text(u-23,174,46,17,'Blade '+str(i+1),9.3,col,True)
    for i,(lab,angles) in enumerate([('Collective',[0,0,0]),('Lower sideband',[0,120,-120]),('Upper sideband',[0,-120,120])]):
        y=209+i*40
        d.phases(x0,y,rad,angles)
        d.text(279,y-9,81,18,lab,9.55,NAVY,False,'left')
    return d

def lattice():
    d=Drawing(205)
    d.group('Carrier and tower frequencies')
    d.panel(5,4,'a')
    d.line(273,7,273,198,EDGE,.65)

    for j,label in enumerate(['−2','−1','0','+1','+2']):
        x=100+36*j
        d.text(x-14,26,28,14,label,9.5,GREY,True)
        d.line(x,43,x,166,'E2E8EA',.6,dash=True)
    d.text(74,6,197,17,'Harmonic order',10,INK,True)
    for j,(title,offset,col) in enumerate([('Collective',0,BLUE),('Lower',-1,GREEN),('Upper',1,ORANGE)]):
        y=61+47*j
        d.text(8,y-9,65,18,title,10,col,True,'left')
        if offset!=0:
            x=172+36*offset
            d.line(172,y,x+36*offset,y,col,1.2)
            d.box(x-4,y-4,8,8,WHITE,col,1.15)
            d.dot(172+72*offset,y,5,WHITE,col,1.35)
        d.dot(172,y,5,col,col,.7)
    d.dot(25,187,3.9,BLUE)
    d.text(34,179,48,16,'Carrier',9,INK,False,'left')
    d.box(94,183,8,8,WHITE,GREY,1)
    d.text(108,179,50,16,'Tower',9,INK,False,'left')
    d.dot(163,187,4,WHITE,GREY,1)
    d.text(172,179,90,16,'Blade sideband',9,INK,False,'left')
    d.group('Adjacent order and sector mixing')
    d.panel(278,4,'b')
    d.text(340,6,188,17,'Harmonic order',10,INK,True)
    for j,label in enumerate(['−2','−1','0','+1','+2']):
        x=365+37*j
        d.text(x-14,26,28,14,label,9.5,GREY,True)
    for i in range(5):
        x=365+37*i
        d.line(x,61,x,155,VIOLET,1.05,dash=True)
    for j,(lab,col) in enumerate([('Collective',BLUE),('Lower',GREEN),('Upper',ORANGE)]):
        y=61+j*47
        d.text(283,y-9,67,18,lab,10,col,True,'left')
        d.line(365,y,513,y,GREY,.95)
        for i in range(5):
            d.dot(365+37*i,y,4.6,col if i==2 else WHITE,col,1.1)
    d.line(290,187,313,187,GREY,1)
    d.text(317,179,64,16,'Gravity',9,INK,False,'left')
    d.line(385,187,407,187,VIOLET,1.15,dash=True)
    d.text(411,179,122,16,'Stiffness mismatch',9,INK,False,'left')
    return d


def guide_geometry(home):



    path=home/'guided_routes'/'primary'/'turn'/'geometry.csv'
    with path.open(encoding='utf-8-sig') as stream:rows=list(csv.DictReader(stream))
    layers=[[r for r in rows if int(r['profile'])==i] for i in (1,0)]
    for group in layers:
        assert len(group)==3 and abs(float(group[1]['eta'])-.9)<1.e-12
    d=Drawing(284)
    def base(x,y,left,right):
        d.line(x,y-13,x,y+14,INK,1.3)
        for j in range(4):d.line(x,y-11+6*j,x-5,y-6+6*j,GREY,.65)
        d.box(x,y-2.2,right-x,4.4,PALE,GREY,.7)
    d.group('Layout')
    d.line(270,6,270,278,EDGE,.65)
    d.line(5,134,535,134,EDGE,.65)
    for i,(tag,col,pattern) in enumerate([('Aligned guide',ORANGE,layers[0]),('Turning guide',VIOLET,layers[1])]):
        left=29+270*i;right=241+270*i;y=90
        d.group(tag)
        d.panel(4+i*270,2,'ab'[i])
        pts=[(left+212*float(p['eta']),y-52*float(p['e_m']))for p in pattern]
        guide=pts[1]
        base(left,y,left,right)
        for u,v in pts:
            if y-v>3:d.line(u,v,u,y-2.2,GREY,.9,dash=True)
        d.poly(pts,'',col,1.5)
        d.dot(*pts[0],2.5,col,col,.7)
        d.dot(*pts[1],3.3,WHITE,col,1.4)
        d.dot(*pts[2],2.5,col,col,.7)
        d.text(left-15,106,35,14,'Root',9.35,GREY)
        d.text(right-18,106,33,14,'Tip',9.35,GREY)
        d.text(left+30,71,95,15,'Beam axis',9.3,GREY)
        d.text(left+4,10,91,17,'Straight cable' if not i else 'Guided cable',10.2,col,True,'left')
        d.text(143+270*i,10,106,17,tag,10.2,col,True)
        d.line(196+i*270,31,guide[0]-1,guide[1]-6,GREY,.64)
        d.line(guide[0],y+3,guide[0],y+14,GREY,.66)
        d.text(158+270*i,106,65,15,'90% of span',9.35,GREY)
    d.group('Guide force vectors')
    d.panel(4,138,'c')
    x0=133;y0=185
    row=layers[1][1]
    fx,fy=float(row['fx']),float(row['fy'])
    scale=93.
    d.line(x0,y0+13,x0,251,MID,.88,dash=True)
    d.line(26,251,245,251,GREY,1.)
    d.text(100,256,66,15,'Beam axis',9.4,GREY)
    d.line(x0,y0,x0-scale,y0,INK,1.27,1)
    d.line(x0,y0,x0+scale*(fx+1),y0-scale*fy,INK,1.27,1)
    d.line(x0,y0,x0+scale*fx,y0-scale*fy,VIOLET,1.44,1)
    d.dot(x0,y0,2.55,WHITE,VIOLET,1.12)
    d.text(34,161,92,17,'Root tension',10,NAVY,True)
    d.text(153,165,90,17,'Tip tension',10,NAVY,True)
    d.line(x0-4,y0+13,95,213,VIOLET,.67)
    d.text(12,212,104,15,'Force on guide',9.7,VIOLET,True)
    d.line(149,191,149,248,GREY,.75,2)
    d.text(156,215,75,15,'Offset',9.35,GREY,False,'left')
    d.group('Static force and displacement')
    d.panel(274,138,'d')
    l=344;r=487;y=235
    base(l,y,l,r)
    g=l+.90*(r-l)
    d.line(l,188,l,y-2.2,GREY,.9,dash=True)
    d.line(g,188,g,y-2.2,GREY,.9,dash=True)
    d.poly([(307,188),(g,188),(r,y)],'',VIOLET,1.4)
    d.dot(g,188,3.2,WHITE,VIOLET,1.25)
    d.dot(r,y,2.5,VIOLET,VIOLET,.75)
    d.box(313,182,23,12,BGL,BLUE,.95)
    d.line(313,188,286,188,BLUE,1.3,1)
    d.text(282,160,76,16,'Load cell',10,BLUE,True)
    d.line(350,201,395,201,BLUE,1.03,2)
    d.text(348,204,76,15,'Cable motion',9.4,BLUE,False,'left')
    d.text(376,160,111,16,'Sliding cable',10,VIOLET,True)
    d.line(488,235,517,235,GREY,.68,dash=True)
    d.line(506,235,506,202,GREEN,1.28,1)
    d.text(404,254,127,16,'Tip displacement',10,GREEN,True)
    d.text(290,254,97,16,'Clamped root',9.45,GREY)
    return d

def hidden_geometry(home):



    d=Drawing(352)
    d.group('Layout')
    d.line(270,6,270,346,EDGE,.65)
    d.line(5,176,535,176,EDGE,.65)
    for i,h in enumerate([15,30,45,60]):
        path=home/'equal_observations'/'primary'/str(h)/'geometry.csv'
        with path.open(encoding='utf-8-sig') as stream:
            rows=[r for r in csv.DictReader(stream)if r['calibration']=='fe']
        layers=[[r for r in rows if int(r['profile'])==j]for j in (1,0)]
        assert len(layers[0])==len(layers[1])==4
        assert abs(float(layers[0][-1]['arm_left_m'])-h*.01)<1.e-10
        X=(i%2)*270;Y=(i//2)*176
        d.group('Projected tip '+str(h)+' cm')
        left=X+22;right=X+249;y=Y+122
        d.panel(X+4,Y+2,'abcd'[i])
        d.line(X+34,Y+11,X+51,Y+11,ORANGE,1.28,dash=True)
        d.text(X+54,Y+3,37,15,'Straight',9.35,ORANGE,True,'left')
        d.line(X+100,Y+11,X+117,Y+11,VIOLET,1.34)
        d.dot(X+108.5,Y+11,2.4,WHITE,VIOLET,1.)
        d.text(X+120,Y+3,40,15,'Guided',9.35,VIOLET,True,'left')
        d.text(X+158,Y+3,107,15,'Projected tip %.2f m'%(h/100.),9.35,INK,True)
        d.line(left,y,right,y,INK,.9)
        d.line(left,y-10,left,y+7,INK,1.1)
        for u in range(3):d.line(left,y-10+6*u,left-4,y-6+6*u,INK,.6)
        for j,pattern in enumerate(layers):
            points=[(left+(right-left)*float(v['eta']),y-55*float(v['e_m']))for v in pattern]
            if not j:
                d.line(*points[0],*points[-1],ORANGE,1.32,dash=True)
                for u,v in [points[0],points[-1]]:
                    d.line(u,v+2.4,u,y-1,GREY,.68,dash=True)
                    d.dot(u,v,2.07,ORANGE,ORANGE,.7)
            else:
                for u,v in points:
                    if v<y-4.:d.line(u,v+2.,u,y-.7,GREY,.81,dash=True)
                d.poly(points,'',VIOLET,1.39)
                for k,(u,v)in enumerate(points):
                    if k in [0,3]:d.dot(u,v,2.05,VIOLET,VIOLET,.7)
                    else:
                        d.dot(u,v,2.7,WHITE,VIOLET,1.22)
                        d.line(u,y+1,u,y+6,GREY,.67)
        d.text(X+19,Y+128,65,15,'Station (m)',9.4,GREY,False,'left')
        d.text(X+19,Y+145,111,16,'Transverse force (%)',9.4,GREY,False,'left')
        for j,r in enumerate(layers[1][1:-1]):
            u=points[j+1][0]
            tx=u+((-3. if j==0 else 3.)if i==1 else 0.)
            d.text(tx-17,Y+128,34,15,'%.2f'%float(r['x_m']),9.4,INK)
            label=('%+.2f'%(100*float(r['fy']))).replace('-','−')
            d.text(tx-17,Y+145,34,16,label,9.55,VIOLET,True)
    return d

def figures(home):
    data={2:mechanics(),3:lattice(),15:guide_geometry(home),19:hidden_geometry(home)}
    if (Path(home)/'anchor_results/locked/refined/optimum.csv').is_file():
        data[1]=workflow(home)
    if '--workflow-only'in sys.argv:return {1:data[1]}
    return data
def vector_counts(file):
    import zipfile
    from lxml import etree as xml
    ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main',
        'a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
    with zipfile.ZipFile(file) as z:
        s=xml.fromstring(z.read('ppt/slides/slide1.xml'))
        return {k:len(s.xpath(v,namespaces=ns))for k,v in dict(shapes='//p:sp',text='//p:sp[p:txBody//a:t]',groups='//p:grpSp',connectors='//p:cxnSp',images='//p:pic',arrows='//a:tailEnd[not(@type="none")]').items()}
def inspect_emf(path):
    a=path.read_bytes();i=0;types={}
    while i+8<=len(a):
        tag,size=struct.unpack_from('<II',a,i)
        if size<8 or i+size>len(a):raise ValueError('Invalid EMF record')
        types[tag]=types.get(tag,0)+1;i+=size
    assert i==len(a)
    return types
def draw_item(shapes,d):
    typ=d['kind'];shape=None
    if typ in ('line','connector'):
        coords=[S*v for v in d['a']+d['b']]
        if typ=='connector':shape=shapes.AddConnector(1,*coords)
        else:

            form=shapes.BuildFreeform(1,*coords[:2])
            form.AddNodes(0,1,*coords[2:])
            shape=form.ConvertToShape()
            shape.Fill.Visible=0;shape.Line.Visible=-1
        shape.Shadow.Visible=0
        shape.Line.ForeColor.RGB=rgb(d['color']);shape.Line.Weight=S*d['lw']
        if d['dash']:shape.Line.DashStyle=4
        if d['end']:
            shape.Line.EndArrowheadStyle=2
            shape.Line.EndArrowheadWidth=2;shape.Line.EndArrowheadLength=2
            if d['end']==2:
                shape.Line.BeginArrowheadStyle=2
                shape.Line.BeginArrowheadWidth=2;shape.Line.BeginArrowheadLength=2
        return shape
    if typ=='poly':
        xy=d['xy']
        fm=shapes.BuildFreeform(1,S*xy[0][0],S*xy[0][1])
        for x,y in xy[1:]+([xy[0]]if d['fill']else []):
            fm.AddNodes(0,1,S*x,S*y)
        shape=fm.ConvertToShape()
    elif typ=='text':
        shape=shapes.AddTextbox(1,S*d['x'],S*d['y'],S*d['w'],S*d['h'])
        shape.Shadow.Visible=0;shape.Line.Visible=0;shape.Fill.Visible=0
        tf=shape.TextFrame
        tf.AutoSize=0;tf.WordWrap=0
        tf.MarginTop=0;tf.MarginBottom=0;tf.MarginLeft=0;tf.MarginRight=0
        tf.VerticalAnchor=3
        tx=tf.TextRange
        tx.Text=d['text'].replace('\n','\r')
        tx.Font.Name=FONT;tx.Font.Size=S*d['size'];tx.Font.Bold=-int(d['bold']);tx.Font.Italic=-int(d['ital'])
        tx.Font.Color.RGB=rgb(d['color'])
        pf=tx.ParagraphFormat;pf.Alignment={'left':1,'center':2,'right':3}[d['align']]
        pf.SpaceBefore=0;pf.SpaceAfter=0;pf.LineRuleWithin=-1;pf.SpaceWithin=1
        return shape
    else:
        shape=shapes.AddShape(1 if typ=='box' else 9,S*d['x'],S*d['y'],S*d['w'],S*d['h'])
    if d['fill']:
        shape.Fill.Visible=-1;shape.Fill.Solid();shape.Fill.ForeColor.RGB=rgb(d['fill'])
    else:shape.Fill.Visible=0
    shape.Line.Visible=-1 if d['line'] else 0
    if d['line']:
        shape.Line.ForeColor.RGB=rgb(d['line']);shape.Line.Weight=S*d['lw']
    shape.Shadow.Visible=0
    return shape
def connect_office(com,authorized):

    import psutil,subprocess,pythoncom
    assert Path(authorized).is_file()
    def active():return [p.pid for p in psutil.process_iter(['name']) if (p.info.get('name')or'').lower()=='powerpnt.exe']
    old_pids=active()
    def native(pp):
        return 'powerpoint' in str(pp.Name).lower() and (Path(pp.Path)/'POWERPNT.EXE').is_file()
    def attach():
        try:
            pp=com.GetActiveObject('PowerPoint.Application')
            if native(pp):return pp
        except (pythoncom.com_error,AttributeError):pass
    pp=attach()
    if pp:return pp,old_pids
    directory=Path(os.environ.get('ProgramFiles','C:/Program Files'))/'Microsoft Office'/'root'
    candidates=sorted(q for q in directory.glob('Office*/POWERPNT.EXE') if q.is_file())
    if len(candidates)!=1:raise FileNotFoundError('A single desktop PowerPoint installation is required')
    show=subprocess.STARTUPINFO()
    show.dwFlags|=subprocess.STARTF_USESHOWWINDOW
    show.wShowWindow=0
    for attempt in range(3):
        service=subprocess.Popen([str(candidates[0]),'/AUTOMATION'],startupinfo=show)
        start=time.monotonic()
        last=-1
        while time.monotonic()-start<90.:
            elapsed=time.monotonic()-start
            app=attach()
            if app:return app,old_pids
            if service.poll() is not None and elapsed>2. and not active():
                print('Server exited on startup',service.returncode,flush=True)
                break
            tick=int(elapsed/3.)
            if last!=tick:
                last=tick
                if active():
                    try:

                        application=com.Dispatch('PowerPoint.Application')
                        if native(application):return application,old_pids
                    except (pythoncom.com_error,AttributeError):pass
                if tick and tick%4==0:print('Waiting for native PowerPoint',attempt+1,round(elapsed),len(active()),flush=True)
            time.sleep(.175)
        time.sleep(1.5*(attempt+1))
    raise RuntimeError('Desktop PowerPoint is not available in this session')

def open_hidden_copy(com,authorized,read_only):






    import pythoncom,zipfile
    path=Path(authorized)
    if norm(path)!=authorized or not path.is_file() or path.suffix.lower()!='.pptx':
        raise ValueError('Expected an isolated slide source')
    with zipfile.ZipFile(path)as f:
        if f.testzip() is not None or 'ppt/slides/slide1.xml' not in f.namelist():
            raise ValueError('Incomplete slide package')
    expected=sha(path)
    for attempt in range(4):
        if attempt:time.sleep(1.1*attempt)
        try:
            app,pids=connect_office(com,authorized)
            existing=[(norm(item.FullName),bool(item.ReadOnly),bool(item.Saved)) for item in app.Presentations]
            if any(q[0]==authorized for q in existing):
                raise RuntimeError('The work copy is already open')
            if sha(path)!=expected:raise RuntimeError('The work copy changed while opening')
            opened=app.Presentations.Open(authorized,-1 if read_only else 0,0,0)
            if norm(opened.FullName)!=authorized or bool(opened.ReadOnly)!=read_only:
                raise RuntimeError('Unexpected document or access mode')
            return app,pids,existing,opened
        except (pythoncom.com_error,AttributeError)as error:
            if attempt==3:raise
            print('Reconnecting before',('verification' if read_only else 'editing'),
                  'attempt',attempt+2,str(error)[:115],flush=True)
    raise RuntimeError('Cannot open the isolated presentation')

def build(home,num,diagram,jobfolder):
    import win32com.client as com
    import win32process,pythoncom
    from win32com.client import VARIANT
    prefix='Figure_'+str(num)
    AUTHORIZED_TARGET_PPTX: Final=norm(jobfolder/(prefix+'.pptx'))
    source=Path(AUTHORIZED_TARGET_PPTX)
    if source.exists():raise FileExistsError('A new isolated work file is required')
    initial=Presentation()
    initial.slide_width=Pt(W*S);initial.slide_height=Pt(diagram.h*S)
    initial.slides.add_slide(initial.slide_layouts[6])
    initial.core_properties.author='';initial.core_properties.last_modified_by=''
    initial.save(source)
    pp,initial_pids,existing,presentation=open_hidden_copy(com,AUTHORIZED_TARGET_PPTX,False)
    print('Microsoft PowerPoint',pp.Name,pp.Path,flush=True)
    def guard():
        assert norm(presentation.FullName)==AUTHORIZED_TARGET_PPTX and not presentation.ReadOnly
    guard()
    slide=presentation.Slides(1)
    groups={};metrics=[];nodes={};ledger={'connectors':[]}
    for idx,d in enumerate(diagram.items):
        if d['kind']=='connector':continue
        name=d.get('node',d['kind']+'_'+str(idx+1))
        a=draw_item(slide.Shapes,d);a.Name=name
        if 'node'in d:nodes[name]=a
        else:groups.setdefault(d['layer'],[]).append(name)
        if d['kind']=='text':
            t=a.TextFrame.TextRange
            metrics.append([name,d['text'].replace('\n',' / '),d['size'],t.BoundWidth/S,d['w'],t.BoundHeight/S,d['h']])
    for name,ids in groups.items():
        if len(ids)>1:
            x=slide.Shapes.Range(VARIANT(pythoncom.VT_ARRAY|pythoncom.VT_VARIANT,ids)).Group()
            x.Name=name

    for d in diagram.items:
        if d['kind']!='connector':continue
        a=draw_item(slide.Shapes,d);a.Name=d['node']
        sourceName=d['from_node'];targetName=d['to_node']
        cn=a.ConnectorFormat
        cn.BeginConnect(nodes[sourceName],3)
        cn.EndConnect(nodes[targetName],1)
        assert cn.BeginConnectedShape.Name==sourceName and cn.EndConnectedShape.Name==targetName
        assert abs(a.Width)<.2 and abs(a.Left/S-d['a'][0])<.1
        assert abs(a.Top/S-d['a'][1])<.1 and abs(a.Height/S-(d['b'][1]-d['a'][1]))<.1
        a.ZOrder(1)
        ledger['connectors'].append(dict(slide_index=1,connector_name=a.Name,expected_source=sourceName,
                      expected_target=targetName))
    guard()
    assert max(row[3]-row[4]for row in metrics)<1.5,sorted(metrics,key=lambda r:r[3]-r[4])[-3:]
    presentation.Save()
    guard()
    if not presentation.Saved:raise RuntimeError('Isolated presentation was not saved')
    presentation.Close()
    time.sleep(.7)
    pp,_,_,presentation=open_hidden_copy(com,AUTHORIZED_TARGET_PPTX,True)
    assert norm(presentation.FullName)==AUTHORIZED_TARGET_PPTX and presentation.ReadOnly
    slide=presentation.Slides(1)
    for entry in ledger['connectors']:
        a=slide.Shapes.Item(entry['connector_name'])
        cn=a.ConnectorFormat
        assert cn.BeginConnectedShape.Name==entry['expected_source']
        assert cn.EndConnectedShape.Name==entry['expected_target']
        assert a.Width<.2 and a.ZOrderPosition<cn.EndConnectedShape.ZOrderPosition
    ppt_pdf=jobfolder/(prefix+'_large.pdf')


    native_version=str(pp.Version)
    native_build=str(pp.Build)
    presentation.SaveCopyAs(str(ppt_pdf),32)
    emf=jobfolder/(prefix+'.emf')
    slide.Export(str(emf),'EMF')
    if norm(presentation.FullName)==AUTHORIZED_TARGET_PPTX and presentation.ReadOnly:presentation.Close()
    report=vector_counts(source)
    assert report['images']==0 and report['text']==len(metrics)
    if num==1:assert report['connectors']==len(ledger['connectors'])==10
    if not emf.is_file():raise ValueError('No native EMF')
    records=inspect_emf(emf)
    if sum(records.get(k,0)for k in [2,3,4,27,42,43,54,59,60,62,63,64,83,84,85,86,87,88,89,90,91])<=15:
        raise ValueError('Insufficient drawing records in EMF')
    report['bound_arrows']=len(ledger['connectors'])
    stem=outdir(home,num)/prefix
    shutil.copyfile(source,stem.with_suffix('.pptx'))
    doc=fitz.open(ppt_pdf)
    pdf=fitz.open()
    pg=pdf.new_page(width=190/25.4*72,height=190/25.4*72*diagram.h/W)
    pg.show_pdf_page(pg.rect,doc,0)
    pdf.set_metadata({'title':prefix.replace('_',' ')})
    pdf.save(stem.with_suffix('.pdf'),garbage=4,deflate=True)
    report.update(pdf_bitmaps=len(pg.get_images()),application_signature=hashlib.sha256((native_version+native_build).encode()).hexdigest(),previous_process_count=len(initial_pids),protected_presentations=len(existing),objects=len(diagram.items))
    if report['pdf_bitmaps']:raise ValueError('Nonvector PDF from PowerPoint')
    report['emf_records']=records
    shutil.copyfile(emf,stem.with_suffix('.emf'))
    if ledger['connectors']:
        (home/'logs'/(prefix+'_links.json')).write_text(json.dumps(ledger,indent=2)+'\n',encoding='utf8')
    with (home/'logs'/(prefix+'_objects.csv')).open('w',encoding='utf-8-sig',newline='') as st:
        wr=csv.writer(st);wr.writerow(['name','text','size','text_width','box_width','text_height','box_height']);wr.writerows(metrics)
    (home/'logs'/(prefix+'_ppt.json')).write_text(json.dumps(report,indent=2),encoding='utf8')
    print(prefix,report,flush=True)
    return report

def release_private(target):

    import pythoncom
    import win32com.client as com
    if not target.is_file() or target.resolve()!=target:
        return
    try:
        app=com.GetActiveObject('PowerPoint.Application')
        for item in app.Presentations:
            if os.path.normcase(item.FullName)!=os.path.normcase(str(target)):
                continue
            if item.Windows.Count or Path(item.FullName).resolve()!=target:
                raise RuntimeError('Unexpected access mode for the private work copy')
            if not item.Saved and not item.ReadOnly:
                partial=target.with_name('Interrupted.pptx')
                if partial.exists():raise FileExistsError(partial)
                item.SaveCopyAs(str(partial))
            if item.Windows.Count or Path(item.FullName).resolve()!=target:
                raise RuntimeError('Work copy moved')
            item.Close()
            print('Released hidden work copy',target.name,flush=True)
            break
    except (pythoncom.com_error,AttributeError) as err:
        print('Cannot inspect private work copy',type(err).__name__,flush=True)


def emit_checked(home,num,diagram):

    import gc,pythoncom
    for attempt in range(1,5):
        job=Path(tempfile.mkdtemp(prefix='blade_native_')).resolve()
        diagram.svg(job/f'skeleton{num}.svg')
        target=job/('Figure_'+str(num)+'.pptx')
        print('Native drawing',num,'attempt',attempt,flush=True)
        try:
            return build(home,num,diagram,job)
        except pythoncom.com_error as exc:
            print('PowerPoint interface',exc.hresult,str(exc)[:170],flush=True)
            release_private(target)
            if attempt==4:raise
        gc.collect()
        time.sleep(2.5*attempt)
    raise RuntimeError('Native drawing could not be exported')


def main(home):
    home=Path(home).resolve(strict=True)
    if home.is_relative_to(BASE) or BASE.is_relative_to(home):
        raise ValueError('Regenerate figures in a separate work area')
    (home/'logs').mkdir(parents=True,exist_ok=True)
    for j,fig in figures(home).items():
        emit_checked(home,j,fig)
if __name__=='__main__':
    if '--preview' in sys.argv:
        for j,f in figures(Path(sys.argv[2])).items():f.svg(Path(sys.argv[1])/f'skeleton{j}.svg')
    else:main(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
