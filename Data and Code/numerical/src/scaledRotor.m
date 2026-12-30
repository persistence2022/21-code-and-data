function [p,factors,speeds] = scaledRotor(tag)
c=studySettings();
q=bladeCase();
if tag==5
    p=q; factors=ones(1,4);speeds=c.reference.speeds_rad_s(:)';
    return
end
assert(tag==10)
base=fullfile(fileparts(fileparts(mfilename('fullpath'))),'input');
p=bladeCase("dtu10");
tw=readmatrix(fullfile(base,'tower10.csv'));
r=readmatrix(fullfile(base,'assembly10.csv'));
assert(numel(r)==10 && all(diff(tw(:,1))>0) && p.Zeta==r(5))
t=bladeProjection([tw,tw(:,3),zeros(size(tw,1),1)],r(6:10),1,r(4));
p.MT=t.M+sum(r(1:3))+3*p.Mass;
p.KT=t.K;
p.CT=2*r(4)*sqrt(p.KT*p.MT);
a=p.M/q.M;
b=p.K/q.K;
p.kc=q.kc*b;
area=p.kc*p.L/c.model.E_Pa;
p.mc=c.model.cable_density*area*p.L/6;
p.mi=q.mi*a;
p.A=p.M+2*p.b*p.mc;
p.D=p.K+p.b*p.kc;
factors=[a,b,sqrt(a*b),sqrt(b/a)];
speeds=c.nonprimary.rotor10_rpm(:)'*pi/30;
end
