function [X,f,Y,s,T,R,m] = sectorInverse(p,Omega,k,d,w,N,r)
n = -N:N;
m = mod(n+r,3)==0;
f = w(:)+Omega*n;
Y = p.kc+k(:)-(p.mi+2*p.mc)*f.^2+1i*d(:).*f;
s = p.kc+p.mc*f.^2;
T = p.KT-p.MT*f.^2+1i*p.CT*f;
R = 0.75*p.H^2*f.^4./T;
z = impedance(p,Omega,k(:),d(:),f);
nh = numel(n);
L = eye(nh).*reshape(z.',1,nh,[])-p.G/2*(diag(ones(nh-1,1),1)+diag(ones(nh-1,1),-1));
for j = find(m)
    a = intersect(1:nh,[j-1,j+1]);
    L(a,a,:) = L(a,a,:)-reshape(R(:,j),1,1,[]);
end
X = pageinv(L);
end
