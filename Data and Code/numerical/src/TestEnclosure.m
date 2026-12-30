function tests = TestEnclosure
tests=functiontests(localfunctions);
end
function testShrink(t)
p=bladeCase();
w=[6.18;6.5;7.451;7.9]; k=128000+0*w; d=130500+0*w;
s=[0 1 -1];
for j=1:3
    [lo,mid,hi]=responseEnclosure(p,1.27,s(j),8,[k,d,w,zeros(4,3)]);
    g=sectorGain(p,1.27,k,d,w,8);
    verifyEqual(t,mid,1e6*g(:,j),'RelTol',2e-13)
    verifyEqual(t,lo,hi,'AbsTol',1e-14)
end
end
function testCorners(t)
p=bladeCase();p.mi=1.07*p.mi;
v=[82000 129000 6.501;412000 132000 7.451;135000 92000 5.951];
h=[400 80 .001;300 90 .0008;285 55 .0009];r=[0 1 -1];
for j=1:3
    [lo,~,hi]=responseEnclosure(p,1.27,r(j),8,[v,h]);
    verifyTrue(t,all(isfinite(hi)))
    for i=0:7
        a=v+h.*(2*bitget(i,1:3)-1);
        g=sectorGain(p,1.27,a(:,1),a(:,2),a(:,3),8);
        verifyTrue(t,all(lo<=1e6*g(:,j) & hi>=1e6*g(:,j)))
    end
end
end
