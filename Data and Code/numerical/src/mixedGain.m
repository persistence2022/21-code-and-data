function [g,Q,V] = mixedGain(p,Omega,k,d,w,N,change)
w = w(:);
nf = numel(w);
n = -N:N;
ns = numel(n);
r = [0 1 -1];
F = exp(2i*pi/3*(0:2)'*r)/sqrt(3);
D = F'*diag(change)*F*p.K;
L = eye(3);
S = complex(zeros(3,3,nf));
fr = w+Omega*n;
Z = impedance(p,Omega,k(:),d(:),fr);
R = 0.75*p.H^2*fr.^4./(p.KT-p.MT*fr.^2+1i*p.CT*fr);
main = cell(1,ns);
a1 = cell(1,ns); b1 = cell(1,ns);
a2 = cell(1,ns); b2 = cell(1,ns);
V = repmat({S},1,ns);
V{N+1} = S+L;
for i = 1:ns
    main{i} = D+L.*reshape(Z(:,i),1,1,nf);
    a1{i} = -p.G/2*L;
    b1{i} = a1{i};
    if i>1
        j = mod(r+n(i)-1,3)==0;
        main{i}(j,j,:) = main{i}(j,j,:)-reshape(R(:,i-1),1,1,nf);
    end
    if i<ns
        j = mod(r+n(i)+1,3)==0;
        main{i}(j,j,:) = main{i}(j,j,:)-reshape(R(:,i+1),1,1,nf);
        a2{i} = S;
        a2{i}(j,j,:) = -reshape(R(:,i+1),1,1,nf);
        b2{i} = a2{i};
    end
end
for i = 1:ns
    A = pageinv(main{i});
    V{i} = pagemtimes(A,V{i});
    if i<ns
        a1{i} = pagemtimes(A,a1{i});
        main{i+1} = main{i+1}-pagemtimes(b1{i},a1{i});
        V{i+1} = V{i+1}-pagemtimes(b1{i},V{i});
    end
    if i<ns-1
        a2{i} = pagemtimes(A,a2{i});
        main{i+2} = main{i+2}-pagemtimes(b2{i},a2{i});
        V{i+2} = V{i+2}-pagemtimes(b2{i},V{i});
        a1{i+1} = a1{i+1}-pagemtimes(b1{i},a2{i});
        b1{i+1} = b1{i+1}-pagemtimes(b2{i},a1{i});
    end
end
Q = S;
for i = ns:-1:1
    if i<ns
        V{i} = V{i}-pagemtimes(a1{i},V{i+1});
    end
    if i<ns-1
        V{i} = V{i}-pagemtimes(a2{i},V{i+2});
    end
    Q = Q+pagemtimes(V{i},'ctranspose',V{i},'none');
end
q1 = real(reshape(Q(1,1,:),nf,1));
q2 = real(reshape(Q(2,2,:),nf,1));
q3 = real(reshape(Q(3,3,:),nf,1));
v12 = reshape(Q(1,2,:),nf,1);
v13 = reshape(Q(1,3,:),nf,1);
v23 = reshape(Q(2,3,:),nf,1);
m = (q1+q2+q3)/3;
x = q1-m; y = q2-m; z = q3-m;
s = sqrt((x.^2+y.^2+z.^2+2*(abs(v12).^2+abs(v13).^2+abs(v23).^2))/6);
det0 = x.*y.*z+2*real(v12.*v23.*conj(v13))-x.*abs(v23).^2-y.*abs(v13).^2-z.*abs(v12).^2;
arg = det0./max(2*s.^3,realmin);
lmax = m+2*s.*cos(acos(max(-1,min(1,arg)))/3);
P = [q1,q2,q3];
top = max(P,[],2);
rows = [abs(v12)+abs(v13) abs(v12)+abs(v23) abs(v13)+abs(v23)];
upper = max(P+rows,[],2);
g = sqrt(max(0,[P,top,lmax,upper]));
end
