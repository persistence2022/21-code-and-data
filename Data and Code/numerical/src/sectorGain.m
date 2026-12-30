function [g,U] = sectorGain(p,Omega,k,d,w,N)
w = w(:);
k = k(:);
d = d(:);
n = -N:N;
nf = numel(w);
nh = numel(n);
assert(nf==numel(k) || isscalar(k))
assert(nf==numel(d) || isscalar(d))
freq = w+Omega*n;
Z = impedance(p,Omega,k,d,freq);
T = p.KT-p.MT*freq.^2+1i*p.CT*freq;
H = 0.75*p.H^2*freq.^4./T;
U = complex(zeros(nf,nh,3));
sectors = [0,1,-1];
for j = 1:3
    diag0 = Z;
    diag1 = -p.G/2*ones(nf,nh);
    diag2 = complex(zeros(nf,nh));
    mask = mod(n+sectors(j),3)==0;
    R = H.*mask;
    diag0(:,2:end) = diag0(:,2:end)-R(:,1:end-1);
    diag0(:,1:end-1) = diag0(:,1:end-1)-R(:,2:end);
    diag2(:,1:end-2) = -R(:,2:end-1);
    u = complex(zeros(nf,nh));
    u(:,N+1) = 1;
    for t = 1:nh-1
        f1 = diag1(:,t)./diag0(:,t);
        u(:,t+1) = u(:,t+1)-f1.*u(:,t);
        diag0(:,t+1) = diag0(:,t+1)-f1.*diag1(:,t);
        if t<nh-1
            f2 = diag2(:,t)./diag0(:,t);
            u(:,t+2) = u(:,t+2)-f2.*u(:,t);
            diag0(:,t+2) = diag0(:,t+2)-f2.*diag2(:,t);
            diag1(:,t+1) = diag1(:,t+1)-f2.*diag1(:,t);
        end
    end
    u(:,nh) = u(:,nh)./diag0(:,nh);
    if nh>1
        u(:,nh-1) = (u(:,nh-1)-diag1(:,nh-1).*u(:,nh))./diag0(:,nh-1);
    end
    for t = nh-2:-1:1
        u(:,t) = (u(:,t)-diag1(:,t).*u(:,t+1)-diag2(:,t).*u(:,t+2))./diag0(:,t);
    end
    U(:,:,j) = u;
end
gg = reshape(vecnorm(U,2,2),nf,3);
g = [gg,max(gg,[],2),sqrt(mean(gg.^2,2)),vecnorm(mean(U,3),2,2),abs(1./Z(:,N+1))];
end
