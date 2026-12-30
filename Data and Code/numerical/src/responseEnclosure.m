function [lo,mid,hi,b] = responseEnclosure(p,Omega,r,N,boxes)
k=boxes(:,1); d=boxes(:,2); w=boxes(:,3);
hk=boxes(:,4); hd=boxes(:,5); h=boxes(:,6);
[X,f,Y,s,T,R,m] = sectorInverse(p,Omega,k,d,w,N,r);
mid = 1e6*reshape(vecnorm(X(:,N+1,:),2,1),[],1);
del2 = h.*(2*abs(f)+h);
sy = hypot(hk,hd.*f)+(p.mi+2*p.mc)*del2+(d+hd).*h;
ds = p.mc*del2;
zy = abs(Y)-sy;
dz = p.A*del2+p.C*h+p.b*(ds.*(2*s+ds)+s.^2.*sy./abs(Y))./max(zy,eps);
cn = reshape(vecnorm(X,2,1),2*N+1,[]).';
b = vecnorm(cn.*dz,2,2);
bad = any(zy<=0,2);
if any(h>0)
    for j=find(m)
        a=intersect(1:2*N+1,[j-1,j+1]);
        dt = p.MT*del2(:,j)+p.CT*h;
        dr = 0.75*p.H^2*del2(:,j).*(2*f(:,j).^2+del2(:,j));
        tz = abs(T(:,j))-dt;
        bad=bad | tz<=0;
        er=(dr+abs(R(:,j)).*dt)./max(tz,eps);
        x=reshape(vecnorm(sum(X(:,a,:),2),2,1),[],1);
        b=b+sqrt(numel(a))*er.*x;
    end
end
b(bad)=Inf;
lo=mid./(1+b);
hi=mid./max(1-b,eps);
hi(b>=1)=Inf;
end
