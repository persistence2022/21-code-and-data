function demandAudit(folder)
R=readmatrix(fullfile(folder,'speed_sweep.csv'));
out=[];
for ratio=[.95,1,1.07,1.14]
    p=bladeCase();p.mi=ratio*p.mi;
    for method=1:3
        X=R(R(:,1)==ratio & R(:,2)==method & ismember(round(R(:,6)*100),[75 100 127]),:);
        k=X(1,4);d=X(1,5);
        for om=X(:,6)'
            for n=[6,8]
                step=.005*2^((6-n)/2);
                v=(5:step:9)';
                Q=deviceDemand(p,om,k,d,v,n);
                [z,j]=max(Q,[],1);freq=v(j);
                [a,b]=find(Q(2:end-1,:)>Q(1:end-2,:) & Q(2:end-1,:)>=Q(3:end,:));
                lo=v(a);hi=v(a+2);
                ix=(1:numel(a))'+(b-1)*numel(a);
                for h=1:27
                    x=lo+(hi-lo)/3;y=hi-(hi-lo)/3;
                    l=deviceDemand(p,om,k,d,x,n);u=deviceDemand(p,om,k,d,y,n);
                    idx=l(ix)<u(ix);
                    lo(idx)=x(idx);hi(~idx)=y(~idx);
                end
                w=(lo+hi)/2;
                q=deviceDemand(p,om,k,d,w,n);
                for h=1:numel(a)
                    if q(ix(h))>z(b(h))
                        z(b(h))=q(ix(h));
                        freq(b(h))=w(h);
                    end
                end
                for h=1:numel(z)
                    out=[out;ratio method k d om n floor((h-1)/3)+1 mod(h-1,3)+1 z(h) freq(h)];
                end
                if n==8
                    assert(abs(max(z(1:3))-X(X(:,6)==om,10))<1e-6)
                end
            end
        end
    end
end
writeResults(folder,"demand",["ratio","method","k","d","Omega","N","response","mode","peak","frequency"],out)
a=out(out(:,6)==6,9);b=out(out(:,6)==8,9);
assert(max(abs(a./b-1))<1e-6)
end
