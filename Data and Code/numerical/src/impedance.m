function Z = impedance(p,Omega,k,d,w)
z = w.^2;
b = p.b;
Z = p.D+p.S.*Omega.^2-p.A*z+1i*p.C*w;
if b>0 && ~all(isinf(k))
    Z = Z-b*(p.kc+p.mc*z).^2./(p.kc+k-(p.mi+2*p.mc)*z+1i*d.*w);
end
end
