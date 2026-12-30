function [peak,at,idx] = peakScan(p,Omega,design,N,h,refine,band)
arguments
    p
    Omega (1,1) double
    design (:,2) double
    N (1,1) double
    h (1,1) double
    refine (1,1) logical
    band (1,2) double = [5 9]
end
w = linspace(band(1),band(2),round(diff(band)/h)+1)';
m = size(design,1);
n = numel(w);
allg = zeros(n,m,7);
blk = max(1,floor(9000/n));
for start = 1:blk:m
    ix = start:min(start+blk-1,m);
    g = sectorGain(p,Omega,repelem(design(ix,1),n),repelem(design(ix,2),n),repmat(w,numel(ix),1),N);
    allg(:,ix,:) = reshape(g,n,numel(ix),7);
end
flat = reshape(allg,n,[]);
[val,loc] = max(flat,[],1);
om = reshape(w(loc),1,[]);
if refine
    [i,j] = find(flat(2:end-1,:)>flat(1:end-2,:) & flat(2:end-1,:)>=flat(3:end,:));
    q = mod(j-1,m)+1;
    mode = ceil(j/m);
    k = design(q,1);
    d = design(q,2);
    left = w(i);
    right = w(i+2);
    for step = 1:26
        x = left+(right-left)/3;
        y = right-(right-left)/3;
        gx = sectorGain(p,Omega,k,d,x,N);
        gy = sectorGain(p,Omega,k,d,y,N);
        c = (mode-1)*numel(j)+(1:numel(j))';
        pos = gx(c)<gy(c);
        left(pos) = x(pos);
        right(~pos) = y(~pos);
    end
    freq = (left+right)/2;
    gnew = sectorGain(p,Omega,k,d,freq,N);
    val2 = gnew(c);
    for l = 1:numel(j)
        if val2(l)>val(j(l))
            val(j(l)) = val2(l);
            om(j(l)) = freq(l);
        end
    end
end
peak = 1e6*reshape(val,m,7);
at = reshape(om,m,7);
[~,idx] = max(peak(:,1:3),[],2);
end
