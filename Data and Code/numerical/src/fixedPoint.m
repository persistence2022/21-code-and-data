function f = fixedPoint(p,Omega)
a = p.A;
B = p.mi+2*p.mc;
s = p.D+p.S*Omega^2;
L = s/a;
e = p.kc+p.mc*L;
f.lambda = L;
f.threshold = (p.kc+p.b*p.mc*e/a)/L-2*p.mc;
f.spring = B*L-p.b*p.mc*e/a-p.kc;
w2 = L+[-1,1]*sqrt(p.b*e^2/(2*a*B-p.b*p.mc^2));
assert(all(w2>0))
f.nodes = sqrt(w2);
end
