function R = transferChecks(folder)
P = bladeCase();
m = 1.3563e3;
ks = 7.019232950961970e4;
c = 0.01*sqrt(m*ks);
s = 598.1864157526741;
p0 = P;
p0.A = m+2*P.b*P.mc;
p0.D = ks+P.b*P.kc;
p0.C = c;
p0.S = s;
p1 = P;
p1.A = 1412.63+2*P.b*P.mc;
p1.D = 67272.07+P.b*P.kc+1.27^2*s;
p1.C = 91.02;
p1.S = -1328.18;
dL = 120069.94719105183;
dH = 137760.0104448358;
k = 187999.5365584707;
R = [];
F = [];
for i=1:3
    pp = [p0,p1,P];
    p = pp(i);
    for Omega = [0.75,1,1.27]
        f = fixedPoint(p,Omega);
        L = p.D+p.S*Omega^2;
        B = p.mi+2*p.mc;
        E = p.kc+k;
        lam = [0 1 0];
        poly = 2*p.C*(conv([-B E],[-B E])-dL*dH*lam)-(dL+dH)*(p.b*conv([p.mc p.kc],[p.mc p.kc])-2*conv([-p.A L],[-B E]));
        sol = sort(roots(poly));
        assert(isreal(sol) && all(sol>0))
        w = (5:0.0001:9)';
        lo = abs(impedance(p,Omega,k,dL,w));
        hi = abs(impedance(p,Omega,k,dH,w));
        exact = hi.^2-lo.^2;
        z = w.^2;
        calc = p.b*(p.kc+p.mc*z).^2.*z*(dH-dL).*polyval(poly,z)./(((E-B*z).^2+z*dH^2).*((E-B*z).^2+z*dL^2));
        err = max(abs(calc-exact))/max(abs(exact));
        [a,l] = min(lo); [b,h] = min(hi);
        R(end+1,:) = [i,Omega,sqrt(f.lambda),f.threshold,f.spring,sqrt(sol)',w(l),w(h),1e6/a,1e6/b,err];
        freq = (5:0.005:9)';
        F = [F;i+zeros(size(freq)) Omega+zeros(size(freq)) freq 1e6./abs(impedance(p,Omega,k,dL,freq)) 1e6./abs(impedance(p,Omega,k,dH,freq))];
    end
end
writeResults(folder,"legacy_comparison",["case_id","Omega","locked","critical_inertance","spring_star","cross_low","cross_high","peak_frequency_low_d","peak_frequency_high_d","gain_low_d","gain_high_d","identity_error"],R);
writeResults(folder,"legacy_curves",["case_id","Omega","omega","gain_low_d","gain_high_d"],F);
end
