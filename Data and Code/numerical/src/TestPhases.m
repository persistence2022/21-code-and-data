function tests=TestPhases
tests=functiontests(localfunctions);
end
function testEqual(t)
p=bladeCase();p.mi=1.07*p.mi;w=(5:.01:9)';
[g,q]=mixedGain(p,1.27,130000,130000,w,6,[0 0 0]);
[b,~]=phaseLevels(q,64);
verifyEqual(t,g(:,4),b(:,2),'RelTol',1e-10)
end
function testDirect(t)
p=bladeCase();p.mi=1.07*p.mi;
[g,q]=mixedGain(p,1.27,130000,130000,7.45,6,[.02 -.01 -.01]);
[b,u]=phaseLevels(q,64);
F=exp(2i*pi/3*(0:2)'*[0 1 -1])/sqrt(3);
v=F'*exp(1i*[0 u].')/sqrt(3);
verifyEqual(t,b(2),sqrt(real(v'*q*v)),'RelTol',1e-11)
verifyGreaterThanOrEqual(t,b(2),g(4)-1e-14)
verifyLessThanOrEqual(t,b(2),min([b(3),g(5)])+1e-14)
end
function testStiffnessJacobian(t)
q=bladeCase();w=6.67;om=1.27;
k=90000;d=130000;
[a,~]=mixedGain(q,om,k,d,w,6,[0 0 0]);
eps0=1e-6;
b=mixedGain(q,om,k,d,w,6,eps0*[1 -.5 -.5]);
c=mixedGain(q,om,k,d,w,6,-eps0*[1 -.5 -.5]);
verifyLessThan(t,max(abs((b(1:3)-c(1:3))./(2*eps0*a(1:3)))),1e-6)
end
