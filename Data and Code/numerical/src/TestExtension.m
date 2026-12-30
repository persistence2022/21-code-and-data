function tests = TestExtension
tests=functiontests(localfunctions);
end
function testScaled(t)
q=bladeCase();[p,x,v]=scaledRotor(10);
verifyTrue(t,all([p.MT,p.KT,p.CT,p.Zeta]>0))
verifyEqual(t,p.kc/p.K,q.kc/q.K,'RelTol',1e-12)
verifyEqual(t,p.mi/p.M,q.mi/q.M,'RelTol',1e-12)
verifyEqual(t,x(2)/x(3),x(4),'RelTol',1e-12)
verifyEqual(t,v(end),9.6*pi/30,'AbsTol',1e-12)
verifyEqual(t,p.Zeta,.03,'AbsTol',1e-12)
end
function testFormula(t)
for s=[5 10]
    [p,x,v]=scaledRotor(s);
    p.G=0;
    w=(5:.05:9)'*x(4);
    g=towerFormula(p,v(end),1.2e5*x(2),1.3e5*x(3),w);
    h=sectorGain(p,v(end),1.2e5*x(2),1.3e5*x(3),w,6);
    verifyEqual(t,g,h(:,1:3),'RelTol',5e-12)
end
end
function testEnergy(t)
p=bladeCase();k=131100;d=120700;v=1.27;w=7.411;
g=deviceDemand(p,v,k,d,w,8);
q=p;q.H=0;q.G=0;
a=deviceDemand(q,v,k,d,w,8);
verifyEqual(t,a(13),.5*d*(a(4)*1e-6*w)^2,'RelTol',1e-12)
verifyEqual(t,a(10),q.mi*w^2*a(4)*1e-6,'RelTol',1e-12)
verifyTrue(t,all(g>0))
end
