function g=towerFormula(p,om,k,d,w)
w=w(:);
f=w+om*[-1 1];
R=0.75*p.H^2*f.^4./(p.KT-p.MT*f.^2+1i*p.CT*f);
Z=impedance(p,om,k,d,w);
side=impedance(p,om,k,d,w+2*om*[-1 1]);
h=R./(side-R);
q=1./(Z-R.*(1+h));
g=[abs(1./Z),abs(q).*sqrt(1+abs(h).^2)];
end
