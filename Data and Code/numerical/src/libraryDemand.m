function libraryDemand(folder,smoke)
if nargin<2,smoke=false;end
c=studySettings();T=readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv'));
ratios=c.reference.inertance_ratio(:)';speeds=c.reference.speeds_rad_s(:)';
if smoke,T=T([19 44 60],:);ratios=1.07;speeds=speeds(end);end
res=[];
for ratio=ratios
    p=bladeCase();p.mi=p.mi*ratio;
    for om=speeds
        for N=[6,8]
            step=.005*2^((6-N)/2);
            w=(5:step:9)';
            n=numel(w); m=size(T,1);
            all=zeros(n,m,5);
            for j=1:6:m
                ii=j:min(j+5,m);
                Y=env(p,om,repelem(T(ii,2),n),repelem(T(ii,3),n),repmat(w,numel(ii),1),N);
                all(:,ii,:)=reshape(Y,n,numel(ii),5);
            end
            f=reshape(all,n,[]);
            [v,id]=max(f,[],1); at=reshape(w(id),1,[]);
            [a,b]=find(f(2:end-1,:)>f(1:end-2,:) & f(2:end-1,:)>=f(3:end,:));
            ix=mod(b-1,m)+1;
            t=(1:numel(a))'+(ceil(b/m)-1)*numel(a);
            lo=w(a);hi=w(a+2);
            for it=1:23
                x=lo+(hi-lo)/3;y=hi-(hi-lo)/3;
                g=env(p,om,T(ix,2),T(ix,3),x,N);
                h=env(p,om,T(ix,2),T(ix,3),y,N);
                mask=g(t)<h(t);lo(mask)=x(mask);hi(~mask)=y(~mask);
            end
            u=(lo+hi)/2;
            g=env(p,om,T(ix,2),T(ix,3),u,N);
            for it=1:numel(a)
                if g(t(it))>v(b(it))
                    v(b(it))=g(t(it));at(b(it))=u(it);
                end
            end
            res=[res;repmat([ratio om N],m,1) T reshape(v,m,5) reshape(at,m,5)];
        end
    end
end
keys=["gain","coordinate","elastic","inertial","dissipation"];
writeResults(folder,"library_demand",["ratio","Omega","N","id","k","d" keys "omega_"+keys],res)
a=res(res(:,3)==6,7:11);b=res(res(:,3)==8,7:11);
assert(max(abs(a./b-1),[],'all')<c.checks.gain_relative_tolerance)
end
function g=env(p,om,k,d,w,N)
y=deviceDemand(p,om,k,d,w,N);
g=reshape(max(reshape(y,numel(w),3,5),[],2),numel(w),5);
end
