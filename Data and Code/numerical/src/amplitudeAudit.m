function amplitudeAudit(folder,smoke)
if nargin<2,smoke=false;end
c=studySettings();
T=readmatrix(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','candidates.csv'));
sel=[1 60;1.07 19;1.14 44;1.14 53];
patterns=[1 -.5 -.5;1 0 0];
eps0=c.nonprimary.hetero_selected(:)';
speeds=c.reference.speeds_rad_s(:)';
if smoke,sel=sel(2,:);eps0=.02;speeds=speeds(end);end
out=[];curves=[];direct=[];
for j=1:size(sel,1)
    p=bladeCase();p.mi=p.mi*sel(j,1);
    y=T(T(:,1)==sel(j,2),2:3); k=y(1);d=y(2);
    for h=1:2
        for e=eps0
            delta=e*patterns(h,:);
            for om=speeds
                for level=1:2
                    N=c.reference.mixed_orders(level);
                    m=c.nonprimary.equal_phase_nodes(level);
                    step=c.reference.mixed_steps(level);
                    w=(5:step:9)';
                    [a,Q]=mixedGain(p,om,k,d,w,N,delta);
                    [z,uv]=phaseLevels(Q,m);
                    assert(all(z(:,2)>=a(:,4)*(1-1e-8)) && all(z(:,2)<=a(:,5)*(1+1e-10)))
                    f=[a(:,4),z(:,2),a(:,5),min(a(:,5),z(:,3)),a(:,6)];
                    [peak,l]=max(f,[],1);
                    at=w(l);
                    idx=l(2);
                    ph=uv(idx,:);
                    [ii,jj]=find(f(2:end-1,1:3)>f(1:end-2,1:3) & f(2:end-1,1:3)>=f(3:end,1:3));
                    a0=w(ii);a1=w(ii+2);
                    ix=(1:numel(jj))'+(jj-1)*numel(jj);
                    for h2=1:19
                        x=a0+(a1-a0)/3;t=a1-(a1-a0)/3;
                        g1=point(p,om,k,d,x,N,delta,m);
                        g2=point(p,om,k,d,t,N,delta,m);
                        ok=g1(ix)<g2(ix);
                        a0(ok)=x(ok);a1(~ok)=t(~ok);
                    end
                    ww=(a0+a1)/2;
                    [g,u]=point(p,om,k,d,ww,N,delta,m);
                    for j1=1:numel(ix)
                        s=jj(j1);
                        if g(ix(j1))>peak(s)
                            peak(s)=g(ix(j1));at(s)=ww(j1);
                            if s==2,ph=u(j1,:);end
                        end
                    end
                    [a2,Q2]=mixedGain(p,om,k,d,at(2),N,delta);
                    F=exp(2i*pi/3*(0:2)'*[0 1 -1])/sqrt(3);
                    v=F'*exp(1i*[0 ph].')/sqrt(3);
                    diff0=abs(sqrt(real(v'*Q2*v))/peak(2)-1);
                    [level2,~]=phaseLevels(Q2,m);
                    head=[sel(j,:) h e om N m];
                    out=[out;head peak(1:3)*1e6 reshape(at(1:3),1,3) ph*180/pi max(z(:,3)./z(:,2)-1) level2(3)/peak(2)-1 diff0];
                    assert(diff0<1e-9 && level2(3)>=peak(2)*(1-1e-9))
                    if e==.02 && sel(j,1)==1.07 && level==2 && om==1.27
                        curves=[curves;repmat(head,numel(w),1), w a(:,1:4)*1e6 z(:,2)*1e6 a(:,5)*1e6 uv*180/pi];
                    end
                    if level==2
                        [~,f1]=mixedGain(p,om,k,d,at(3),N,delta);
                        [u3,h3]=eig(F*f1*F','vector');
                        [~,im]=max(real(h3));u3=u3(:,im);u3=u3.*exp(-1i*angle(u3(1)));
                        direct=[direct;head at(3) abs(u3)' angle(u3)'*180/pi];
                    end
                end
            end
        end
    end
    fprintf('Amplitude case %d finished\n',j)
end
names=["ratio","id","pattern","epsilon","Omega","N","nodes"];
writeResults(folder,"amplitude", [names,"diagonal","equal","operator","w_diagonal","w_equal","w_operator","phase2","phase3","max_point_bound","at_peak_bound","vector_error"],out)
writeResults(folder,"directions",[names,"omega","mag1","mag2","mag3","phi1","phi2","phi3"],direct)
if ~isempty(curves)
    writeResults(folder,"amplitude_curves",[names,"omega","collective","lower","upper","diagonal","equal","operator","phase2","phase3"],curves)
end
end
function [v,u]=point(p,om,k,d,w,N,delta,m)
[a,Q]=mixedGain(p,om,k,d,w,N,delta);
[z,u]=phaseLevels(Q,m);
v=[a(:,4) z(:,2) a(:,5)];
end
