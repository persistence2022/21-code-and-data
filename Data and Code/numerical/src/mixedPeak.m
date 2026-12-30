function [val,om] = mixedPeak(p,Omega,design,N,h,change,refine)
w = linspace(5,9,round(4/h)+1)';
n = numel(w);
m = size(design,1);
step = max(1,floor(4800/n));
full = zeros(n,m,3);
for j = 1:step:m
    ii = j:min(j+step-1,m);
    a = mixedGain(p,Omega,repelem(design(ii,1),n),repelem(design(ii,2),n),repmat(w,numel(ii),1),N,change);
    full(:,ii,:) = reshape(a(:,4:6),n,numel(ii),3);
end
table = reshape(full,n,[]);
[val,idx] = max(table,[],1);
om = reshape(w(idx),1,[]);
if refine
    [i,j] = find(table(2:end-1,:)>table(1:end-2,:) & table(2:end-1,:)>=table(3:end,:));
    a = mod(j-1,m)+1;
    k = design(a,1);
    d = design(a,2);
    left = w(i); right = w(i+2);
    mode = ceil(j/m)+3;
    a = (mode-1)*numel(j)+(1:numel(j))';
    for h1 = 1:22
        x = left+(right-left)/3;
        y = right-(right-left)/3;
        gx = mixedGain(p,Omega,k,d,x,N,change);
        gy = mixedGain(p,Omega,k,d,y,N,change);
        mask = gx(a)<gy(a);
        left(mask) = x(mask);
        right(~mask) = y(~mask);
    end
    t = (left+right)/2;
    g = mixedGain(p,Omega,k,d,t,N,change);
    gx = g(a);
    for l = 1:numel(j)
        if gx(l)>val(j(l))
            val(j(l)) = gx(l);
            om(j(l)) = t(l);
        end
    end
end
val = reshape(val,m,3)*1e6;
om = reshape(om,m,3);
end
