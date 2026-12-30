"""Vector projection of the three-bladed rotor in Figs. 1 and 2."""
from native import *
CX,CY,RR,SX=206,310,277,.670
phi=-20.
def at(angle,radius=1.0):
    t=radians(angle)
    return CX+RR*SX*radius*cos(t),CY+RR*radius*sin(t)
def ellipse_arc(a,b,r=1.0):
    n=max(1,math.ceil(abs(b-a)/54))
    points=[at(a,r)]
    for i in range(n):
        aa=a+(b-a)*i/n
        ab=a+(b-a)*(i+1)/n
        d=4/3*math.tan(radians(ab-aa)/4)
        x,y=at(aa,r);xx,yy=at(ab,r)
        points.append((x-d*RR*SX*r*sin(radians(aa)),y+d*RR*r*cos(radians(aa)),xx+d*RR*SX*r*sin(radians(ab)),yy-d*RR*r*cos(radians(ab)),xx,yy))
    return points
def arc_arrow(sl,name,start,stop,r,col,lw):
    # The geometry is the native Office arc, clockwise in screen coordinates.
    sh=sl.shapes.add_shape(MSO_SHAPE.ARC,Pt(CX-r*RR*SX),Pt(CY-r*RR),Pt(2*r*RR*SX),Pt(2*r*RR))
    clean_shape(sh,name,None,col,lw,cap='flat',end='triangle')
    av=sh._element.find('.//'+qn('a:avLst'));av.clear()
    for j,s in enumerate((start,stop)):
        rad=math.atan2(math.sin(radians(s)),SX*math.cos(radians(s)))
        sub(av,'a:gd',name='adj'+str(j+1),fmla='val '+str(round(math.degrees(rad)%360*60000)))
    return sh
