function [info,checks] = encloseDesign(p,N,X,tol,scope)
r=[0 1 -1];
modes=1:3;
if scope==1
    p.G=0; p.H=0;
    modes=1;
elseif scope==2
    p.G=0;
end
k=X(1,4);d=X(1,5);
anch=[];
for j=1:size(X,1)
    om=X(j,6);
    [peak,at]=peakScan(p,om,[k,d],N,.005,true);
    anch=[anch;[repmat(om,numel(modes),1),r(modes)',at(modes)',peak(modes)']];
end
anch=sortrows(anch,-4);
target=anch(1,4);
upper=target*(1+tol);
lower=target*(1-tol);
checks=[];
for j=1:size(anch,1)
    om=anch(j,1);s=anch(j,2);
    V=[(5+.005:.01:9)' .005*ones(400,1)];
    depth=0;called=0;leaves=0;total=0; maxU=0; maxM=0;
    while ~isempty(V)
        assert(depth<=32 && size(V,1)<2000000,'Frequency refinement failed')
        H=zeros(size(V,1),1);
        for b=1:1000:size(V,1)
            jx=b:min(b+999,size(V,1));
            z=zeros(numel(jx),1);
            [~,mid,hi]=responseEnclosure(p,om,s,N,[k+z d+z V(jx,1) z z V(jx,2)]);
            H(jx)=hi;
            maxM=max(maxM,max(mid));
        end
        assert(maxM<=upper,'A larger peak was missed by the search')
        done=H<=upper;
        if any(done)
            maxU=max(maxU,max(H(done)));
        end
        total=total+sum(2*V(done,2));
        leaves=leaves+nnz(done);
        called=called+size(V,1);
        A=V(~done,:);
        V=[A(:,1)-A(:,2)/2 A(:,2)/2; A(:,1)+A(:,2)/2 A(:,2)/2];
        depth=depth+1;
    end
    assert(abs(total-4)<1e-10)
    checks=[checks;anch(j,:) maxM maxU depth-1 called leaves total];
end
if scope==4
    info=[target max(checks(:,6)) sum(checks(:,8)) sum(checks(:,9))];
    return
end
V=[250000,145000,250000,65000];
depth=0;called=0;leaves=0;area=0;minL=Inf;lowMid=Inf;
while ~isempty(V)
    assert(depth<=60 && size(V,1)<1000000,'Design refinement failed')
    L=zeros(size(V,1),1);M=L;
    for j=1:size(anch,1)
        if j>2 && anch(j,4)<target*.94
            break
        end
        ix=find(L<lower);
        for b=1:1000:numel(ix)
            ii=ix(b:min(b+999,numel(ix)));
            z=zeros(numel(ii),1);
            [lo,mid]=responseEnclosure(p,anch(j,1),anch(j,2),N,[V(ii,1:2),z+anch(j,3),V(ii,3:4),z]);
            L(ii)=max(L(ii),lo);M(ii)=max(M(ii),mid);
            called=called+numel(ii);
        end
    end
    lowMid=min(lowMid,min(M));
    done=L>=lower;
    if any(done)
        minL=min(minL,min(L(done)));
    end
    area=area+sum(4*V(done,3).*V(done,4));
    leaves=leaves+nnz(done);
    V=V(~done,:);
    if isempty(V), break, end
    a=V(:,3)>=7*V(:,4);
    V(a,3)=V(a,3)/2;
    V(~a,4)=V(~a,4)/2;
    step=[a.*V(:,3) ~a.*V(:,4) zeros(size(V,1),2)];
    V=[V-step;V+step];
    depth=depth+1;
end
assert(abs(area/(500000*130000)-1)<1e-9)
info=[target minL max(checks(:,6)) (max(checks(:,6))/minL-1)*100 depth called leaves area lowMid sum(checks(:,8)) sum(checks(:,9))];
end
