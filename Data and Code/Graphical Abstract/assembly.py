"""Native solid surfaces in place of Office gradient bitmaps."""
from native import *
from rotor import at,ellipse_arc,arc_arrow,CX,CY,RR,SX,phi
def mix(a,b,t):
    return ''.join('%02X'%round(int(a[i:i+2],16)*(1-t)+int(b[i:i+2],16)*t) for i in (0,2,4))
def plane(sl):
    with block(sl,'Rotation plane','Clockwise rotation of three blades spaced at 120 degrees. Motion traces follow the tip circle.'):
        orb(sl,'Swept disc',CX,CY,SX*RR,RR,'F6FAFD','D3E4ED',1.0)
        for j in range(3):
            a=phi+120*j
            c=('C3E7F5','D7EAF5','D0E6F1')[j]
            # Overlapping azimuthal contours delineate a blade passage.
            for k in range(16):
                low=a-112+k*6.7
                end=a-1.5
                poly(sl,'Azimuth '+str(j+1)+' contour '+str(k+1),ellipse_arc(low,end,.994)+[(CX,CY)],mix('F6FAFD',c,((k+1)/16)**1.6))
            for k,v in enumerate([.995,.966,.9,.80]):
                cr=mix('F4F8FC',('659BB5','A9C5D4','A9C8D8','C6DCEA')[k],.9)
                vpath(sl,'Swept radius '+str(j+1)+' '+str(k+1),ellipse_arc(a-(92,46,66,52)[k],a-3,v),None,
                    cr,(1.85,1.0,1.15,1.0)[k])
            w=ellipse_arc(a-57,a-2,.956)
            z=ellipse_arc(a-2,a-57,.911)
            poly(sl,'Tip trail '+str(j+1),w+z,'CCEBF6' if not j else 'DFEFF6')
        arc_arrow(sl,'Clockwise rotation',-124,-60,1.04,BLUE,4.1)
        arc_arrow(sl,'Clockwise return',34,68,1.04,BLUE,4.1)
def facets(sl):
    x=CX+39
    bottom=CY+87.6*RR/63
    h1,h2=10.4,17.7
    with block(sl,'Tower shell and fixed base','The hub is carried by a tapered elastic tower.'):
        def tower_edge(r,f):return x+(r*2-1)*(h1+f*(h2-h1)), CY+f*(bottom-CY)
        # Facets give axial highlights without any bitmap or non-editable effects.
        tints=[(0,'547E98'),(.03,'85ADBF'),(.08,'B2CFDC'),(.14,'D1E3EB'),(.22,'E8F3F6'),(.30,'F6FBFD'),(.41,'E1EEF5'),(.50,'D2E6F1'),(.59,'BED7E5'),(.67,'A3C2D4'),(.74,'88ACBF'),(.805,'7398B0'),(.855,'5B829A'),(.90,'47697E'),(.96,'6B91A5')]
        for k,(s,c) in enumerate(tints):
            poly(sl,'Tower facet '+str(k+1),[tower_edge(s,0),tower_edge(1,0),tower_edge(1,1),tower_edge(s,1)],c)
        poly(sl,'Tower outline',[tower_edge(0,0),tower_edge(1,0),tower_edge(1,1),tower_edge(0,1)],None,'2A5168',1.25)
        for k,(dy,c) in enumerate([(0,'6591A8'),(-4,'537C93'),(-10,'365D78')]):
            poly(sl,'Tower head '+str(k+1),[(x-10.65,CY+14),(x+10.65,CY+14),(x+11.2,CY+59+dy),(x-11,CY+40+dy)],c)
        for j,f in enumerate((.32,.64,.96)):
            c=CY+f*(bottom-CY);w=h1+f*(h2-h1)
            vpath(sl,'Tower flange '+str(j+1),[(x-w,c),(x-w*.25,c+1.3,x+w*.25,c+1.3,x+w,c)],None,'52798E',.88)
            vpath(sl,'Flange highlight '+str(j+1),[(x-w+.8,c+1.1),(x-w*.25,c+2.4,x+w*.25,c+2.4,x+w-.8,c+1.1)],None,'EDF6F9',.74)
        line(sl,'Tower footing',(x-48,bottom),(x+48,bottom),NAVY,3,cap='flat')
        for i in range(10):
            xx=x-39+9*i
            line(sl,'Fixed support '+str(i+1),(xx,bottom+2),(xx-7,bottom+10),'55798D',1.45)
        t=CY-24
        poly(sl,'Nacelle fairing',[(CX+1,t+6),(CX+43,t),(CX+59,t+1,CX+64,t+3,CX+65,t+9),
          (CX+66,t+31),(CX+65,t+40,CX+62,t+44,CX+56,t+45),(CX+12,t+47),(CX+4,t+43)],
          '739BB0','244862',1.5)
        poly(sl,'Lower casing',[(CX+9,t+37),(CX+66,t+33),(CX+63,t+44,CX+62,t+44,CX+56,t+45),(CX+12,t+47)],'355976')
        poly(sl,'Upper casing',[(CX+2,t+6),(CX+43,t),(CX+59,t+1,CX+64,t+3,CX+65,t+9),(CX+4,t+17)],'D9EAF1')
        poly(sl,'Nacelle face',[(CX+49,t+1),(CX+62,t+3,CX+65,t+3,CX+65,t+11),(CX+66,t+31),(CX+64,t+43,CX+60,t+45,CX+49,t+44)],'547890')
        for i in range(4): line(sl,'Nacelle vent '+str(i+1),(CX+53,t+16+3.3*i),(CX+62,t+16+3.3*i),'214259',1.2)
def spinner(sl):
    with block(sl,'Hub and spinner','The three blade roots meet at the rotor hub.'):
        x,y=CX,CY
        orb(sl,'Main shaft',x+7,y,23.1,25.7,'426780',NAVY,1)
        orb(sl,'Hub ring',x,y,21.8,26.0,'183851',NAVY,1.6)
        orb(sl,'Spinner lip',x-2,y-1,19.2,23.3,'BCD6E2','D7EAF3',.9)
        for j,c in enumerate(['49718B','7097AC','91B7CD','C1D9E7','DFEFF6','F7FCFE']):
            orb(sl,'Spinner contour '+str(j+1),x-3.1-j*.6,y-1.2-1.37*j,18.6-j*1.7,22.4-j*2.46,c)
        orb(sl,'Hub cap',x-13,y-.9,8.4,12.5,'184762','E0F3F9',1.4)
        orb(sl,'Cap highlight',x-13.4,y-3.3,6.6,8.9,'276482')
        orb(sl,'Shaft cover',x-14.5,y-1.6,3.35,4.8,'B9E0F2')
        orb(sl,'Shaft centre',x-15.1,y-2.4,2.3,3.13,'F5FCFE')
def section(sl,data,j):
    a=phi+j*120.
    u1=cos(radians(a));v1=sin(radians(a))
    rscale=RR/63.
    def xy(r,w):return CX+rscale*SX*(u1*r-v1*w),CY+rscale*(v1*r+u1*w)
    def W(r,ch,z):return xy(r,ch*1.65*z)
    A='Blade '+str(j+1)
    own=j==0
    pairs=[(1.5,3.542)]+data['chord']+[(62.6,.93),(63.,.28)]
    with block(sl,A+(' in detail' if own else ''),'Three blades at 120 degrees. The illustrated planform follows the 5 MW blade chord.'):
        lead=[W(r,w,-.4) for r,w in pairs]
        edge=[W(r,w,.6) for r,w in pairs]
        surf=[-.40,-.32,-.17,-.045,.015,.245,.46,.535]
        col1=['3D9BBC','87D4EB','B5E4F3','DDF3FB','128CBD','0078A7','045983','104467']
        col2=['8EB1C8','C2DBE7','E0EFF6','F7FBFC','739BB2','527C99','395D75','203D56']
        for k,v in enumerate(surf):
            def mid(r,w,k):
                u=(v+.4)
                twist=(-.18*(1-min(1,r/18))+.14*(r/63))*(1-abs(u-.5)*2)
                return W(r,w,v+twist)
            side=[mid(r,w,k) for r,w in pairs]
            poly(sl,A+' facet '+str(k+1),side+edge[::-1],(col1 if own else col2)[k])
        poly(sl,A+' outline',lead+edge[::-1],None,'064C72' if own else '294C61',1.35)
        for k,(r,w,c) in enumerate([(5.85,3.879,'1D3F52'),(6.45,3.95,'D1E7EF'),(7.15,4.032,'24465B')]):
            line(sl,A+' root band '+str(k+1),W(r,w,-.378),W(r,w,.55),c,1.45)
def blades(sl,o):
    facets(sl)
    for j in [2,1,0]:section(sl,o,j)
    spinner(sl)
